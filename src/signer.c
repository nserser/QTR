/* Factorized rejection-corrected sampler. Research only; variable time.
 * Compile with binary64 RN, no fast-math, and no contraction. */
#define _POSIX_C_SOURCE 200809L
#include "verifier.c" /* shared public framing and verification primitives */
#include <openssl/rand.h>
#include <openssl/crypto.h>
#include <float.h>
#include <fenv.h>
#include <xmmintrin.h>
#include <time.h>
#define LEAVES 1024
#define COIN 30
#define NCOINS ((LEAVES+1)*COIN)
#define NNODES 2046
_Static_assert(DBL_MANT_DIG==53 && FLT_RADIX==2 && FLT_EVAL_METHOD==0,"IEEE binary64 required");
typedef struct { int32_t n,even,odd,off,leaf; double l1,err,s2,s2err,invlo,invhi,steplo,stephi; } node_t;
typedef struct { int32_t f[N],g[N],F[N],G[N]; uint8_t pk[896],initial[COIN]; node_t nodes[NNODES]; double shifts[2*N*9+N]; int32_t root1,root2,topoff; double topl1,toperr; } signkey_t;
typedef struct { uint64_t trials,leaves,local_reject,global_reject,public_reject,codec_reject,raw_reject,fallbacks,fallback_ns,aux_ns,lattice_ns,aux_calls,fallback_reason,fallback_leaf,fallback_depth; } stats_t;
typedef int (*fallback_t)(const int32_t*,const uint8_t*,int32_t*,int32_t*);
static uint64_t now_ns(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;}
/* Positive interval arithmetic; nextafter handles subnormals. */
static double lo(double x){if(x<=0)return 0;uint64_t u;memcpy(&u,&x,8);--u;memcpy(&x,&u,8);return x;}
static double hi(double x){if(!isfinite(x))return x;uint64_t u;memcpy(&u,&x,8);++u;memcpy(&x,&u,8);return x;}
static int fp_ok(void){return fegetround()==FE_TONEAREST && !(_mm_getcsr()&((1u<<15)|(1u<<6)|(3u<<13)));}
typedef struct {double l,h;} iv;
static iv imul(iv a,iv b){return (iv){lo(a.l*b.l),hi(a.h*b.h)};}
static iv iadd(iv a,iv b){return (iv){lo(a.l+b.l),hi(a.h+b.h)};}
/* x in [0,8]. Taylor through degree 18 at x/8, then square 3 times.
 * Absolute error < 2^-40, with generous roundoff allowance. */
static double ex(double x){double t=x*0.125,term=1,y=1;for(int j=1;j<=18;j++){term*=(-t)/j;y+=term;}y=y*y;y=y*y;y=y*y;return fmin(1,fmax(0,y));}
static iv exp_iv(double x,double e){double y=ex(x);return (iv){lo(fmax(0,y-e)),hi(y+e)};}
static void coinrange(const uint8_t *coin,double *l,double *h){uint64_t u=0;for(int i=0;i<7;i++)u=(u<<8)|coin[i];u>>=3;*l=ldexp((double)u,-53);*h=*l+0x1p-53;}
/* Return 1 accepted integer, 0 local reject, -1 exact fallback. */
enum { FB_NONE=0, FB_INPUT_RANGE=1, FB_FRACTION_EDGE=2, FB_LOWER_CUMULATIVE=3, FB_CUMULATIVE_BOUNDARY=4, FB_UNRESOLVED_TAIL=5 };
static int fallback(stats_t *s,const node_t *t,unsigned depth,unsigned reason){if(s&&!s->fallback_reason){s->fallback_reason=reason;s->fallback_leaf=(uint64_t)(t->leaf<0?0:t->leaf);s->fallback_depth=depth;}return -1;}
static int leaf(const node_t *t,double mu,double e,const uint8_t *coin,int32_t *out,stats_t *s,unsigned depth){
 if(!isfinite(mu)||!isfinite(e)||e<0||e>1e-4||fabs(mu)>0x1p29)return fallback(s,t,depth,FB_INPUT_RANGE);
 double base=floor(mu),f=mu-base; /* Sterbenz / exact integer subtraction in range */
 e=hi(e+0x1p-52);if(f<=e||1-f<=e)return fallback(s,t,depth,FB_FRACTION_EDGE);
 /* Accelerate the common small-width case. Skipped masses are bounded, not
  * removed from the finite law. The unresolved tail is handled by exact fallback. */
 int r=-t->n;
 double tail=0;
 #ifndef QTR_SIGNER_FULL_WINDOW
 if(t->s2+t->s2err<=0.79){r=8;tail=0x1p-54;}
 else if(t->s2+t->s2err<=1.20){r=12;tail=0x1p-54;}
 else {r=24;tail=(-t->n>24)?0x1p-54:0;}
 #endif

 int nearest=f>=.5;double z=nearest-f;
 double err=hi(hi(0x1p-40+hi(16*e))+hi(100*t->s2err)); /* encloses input+exp error */
 double den=2*t->s2;
 iv w[97],step={t->steplo,t->stephi};
 w[r+nearest]=exp_iv(z*z/den,err);
 iv right=exp_iv(fmax(0,(1+2*z)/den),err),left=exp_iv(fmax(0,(1-2*z)/den),err);
 for(int j=nearest+1;j<=r;j++){w[r+j]=imul(w[r+j-1],right);right=imul(right,step);}
 for(int j=nearest-1;j>=-r;j--){w[r+j]=imul(w[r+j+1],left);left=imul(left,step);}
 double cl,ch;coinrange(coin,&cl,&ch);iv sum={0,tail},inv={t->invlo,t->invhi},prev=imul(sum,inv);if(cl<prev.h)return fallback(s,t,depth,FB_LOWER_CUMULATIVE);
 for(int j=0;j<=2*r;j++){sum=iadd(sum,w[j]);iv c=imul(sum,inv);c.l=lo(fmax(0,c.l-0x1p-225)); /* finite lower weights and cut rounding */
  if(ch<=c.l && cl>=prev.h){*out=(int32_t)base+j-r;return 1;}
  if(cl<c.h)return fallback(s,t,depth,FB_CUMULATIVE_BOUNDARY); /* interval intersects a boundary: exact fallback */
  prev=c;
 }
 return cl>=hi(prev.h+hi(tail*inv.h))?0:fallback(s,t,depth,FB_UNRESOLVED_TAIL);
}
static double maxabs(const double *a,int n){double r=0;for(int i=0;i<n;i++)r=fmax(r,fabs(a[i]));return r;}
/* Approximate negacyclic multiplication and uniformly bounded error on shifted center.
 * Bound uses exact-prepared L1 upper bound and L1 coefficient error, inflated by 2. */
static double shifted(const double *a,double al1,double ae,const int32_t *o,const double *co,double oe,const double *ce,double ee,int n,double *out){
 double b[n];double om=0;for(int i=0;i<n;i++){b[i]=(double)o[i]-co[i];om=fmax(om,fabs((double)o[i]));}
 double bm=maxabs(b,n),cm=maxabs(co,n),em=maxabs(ce,n);
 for(int i=0;i<n;i++){double s=0;for(int j=0;j<=i;j++)s+=a[j]*b[i-j];for(int j=i+1;j<n;j++)s-=a[j]*b[n+i-j];out[i]=ce[i]-s;}
 double be=hi(hi(oe+hi(0x1p-52*hi(om+cm)))+0x1p-100);
 /* dot sum absolute error <= 2^-42 (L1approx)(max |b|), n<=512.
    subtraction error bounded by max center + max product. */
 double am=hi(al1+ae),mag=hi(am*bm);
 double err=hi(hi(hi(ee+hi(al1*be))+hi(ae*bm))+hi((n*0x1p-51)*mag));
 return hi(hi(err+hi(0x1p-52*hi(em+hi(mag*(1+n*0x1p-51)))))+0x1p-100);
}
static int walk(const signkey_t *k,int at,const double *c,double e,const uint8_t *coins,int32_t *out,stats_t *s,unsigned depth){
 const node_t *t=&k->nodes[at];if(t->n<0){s->leaves++;return leaf(t,c[0],e,coins+(1+t->leaf)*COIN,out,s,depth);}
 int m=t->n/2;if(m<1||m>N/2)return -2;double ce[m],co[m],next[m];int32_t odd[m],even[m];for(int j=0;j<m;j++){ce[j]=c[2*j];co[j]=c[2*j+1];}
 int r=walk(k,t->odd,co,e,coins,odd,s,depth+1);if(r!=1)return r;
 double e2=shifted(k->shifts+t->off,t->l1,t->err,odd,co,e,ce,e,m,next);
 r=walk(k,t->even,next,e2,coins,even,s,depth+1);if(r!=1)return r;
 for(int j=0;j<m;j++){out[2*j]=even[j];out[2*j+1]=odd[j];}return 1;
}
static void iconv(const int32_t *a,const int32_t *b,int64_t *z){for(int i=0;i<N;i++){int64_t s=0;for(int j=0;j<=i;j++)s+=(int64_t)a[j]*b[i-j];for(int j=i+1;j<N;j++)s-=(int64_t)a[j]*b[N+i-j];z[i]=s;}}
int qtr_sign_leaf(const node_t *t,double mu,double e,const uint8_t *coin,int32_t *out){stats_t s={0};return leaf(t,mu,e,coin,out,&s,0);}
int qtr_sign_proposal(const signkey_t *k,const int32_t *target,const uint8_t *coins,int32_t *s1,int32_t *s2,stats_t *s){
 if(!k||!target||!coins||!s1||!s2||!s||!fp_ok())return -2;
 if(memcmp(coins,k->initial,COIN)>=0){s->global_reject++;return 0;}
 int32_t cp[N],k1[N],k2[N];int64_t a[N],b[N];double t1[N],t2[N],next[N];
 for(int i=0;i<N;i++){if(target[i]<0||target[i]>=Q)return -2;cp[i]=center(target[i]);}
 iconv(k->F,cp,a);iconv(k->f,cp,b);for(int i=0;i<N;i++){t1[i]=(double)a[i]/Q;t2[i]=-(double)b[i]/Q;}
 double e1=hi(maxabs(t1,N)*0x1p-52+0x1p-100),e2=hi(maxabs(t2,N)*0x1p-52+0x1p-100);
 int r=walk(k,k->root2,t2,e2,coins,k2,s,0);if(r!=1){if(!r)s->local_reject++;return r;}
 double e=shifted(k->shifts+k->topoff,k->topl1,k->toperr,k2,t2,e2,t1,e1,N,next);
 r=walk(k,k->root1,next,e,coins,k1,s,0);if(r!=1){if(!r)s->local_reject++;return r;}
 /* all sampled coefficients are bounded by 2^29+49; trapdoor <=127.
  * int64 intermediates are safely within range. */
 iconv(k->g,k1,a);iconv(k->G,k2,b);for(int i=0;i<N;i++){int64_t x=cp[i]+a[i]+b[i];if(x<INT32_MIN||x>INT32_MAX)return -2;s1[i]=(int32_t)x;}
 iconv(k->f,k1,a);iconv(k->F,k2,b);for(int i=0;i<N;i++){int64_t x=-a[i]-b[i];if(x<INT32_MIN||x>INT32_MAX)return -2;s2[i]=(int32_t)x;}return 1;
}
static int encode_response_exact(const int32_t *s,uint8_t *wire){mpz_t l,p,d,k,tmp;mpz_inits(l,p,d,k,tmp,NULL);mpz_set_ui(p,1);mpz_set_ui(d,1);int ok=0;
 for(int i=0;i<N;i++){if(s[i]<-2047||s[i]>2047)goto end;int j=s[i]+2047;mpz_mul_ui(l,l,U);mpz_addmul_ui(l,p,cumulative[j]);mpz_mul_ui(p,p,cumulative[j+1]-cumulative[j]);mpz_mul_ui(d,d,U);}
 mpz_mul_2exp(k,l,4000);mpz_cdiv_q(k,k,d);mpz_add_ui(tmp,k,1);mpz_mul(tmp,tmp,d);mpz_add(l,l,p);mpz_mul_2exp(l,l,4000);if(mpz_cmp(tmp,l)>0||mpz_sizeinbase(k,2)>4000)goto end;
 memset(wire,0,B);size_t n=0;uint8_t buf[B];mpz_export(buf,&n,1,1,1,0,k);memcpy(wire+B-n,buf,n);ok=1;
 end:mpz_clears(l,p,d,k,tmp,NULL);return ok;}
static int encode_response(const int32_t *s,uint8_t *wire){int q=qtr_codec_stream_encode(s,wire);return q<0?encode_response_exact(s,wire):q;}
int qtr_sign_encode(const int32_t *s,uint8_t *wire){return s&&wire&&encode_response(s,wire);}
static void add_target(const suite_t *s,const uint8_t *payload,int32_t *a){mpz_t x;mpz_init(x);mpz_import(x,s->salt+200,1,1,1,0,payload);for(int i=0;i<N;i++){unsigned long d=mpz_fdiv_q_ui(x,x,s->radix);a[i]=modq(a[i]+d*Q/s->radix);}mpz_clear(x);}
/* 1 signature, 0 cap abort, -2 explicit resource/error. No hidden retries on ambiguity. */
int qtr_sign_message(const signkey_t *k,unsigned id,const uint8_t *ap,const uint8_t *sk,const uint8_t *m,size_t mlen,unsigned cap,uint8_t *sig,uint8_t *rawaux,stats_t *stats,fallback_t fallback){
 const suite_t *s=suite(id);if(!k||!s||!ap||!sk||(!m&&mlen)||!sig||!rawaux||!stats||!fallback||cap>3000||!fp_ok())return -2;
 memset(stats,0,sizeof *stats);size_t sl=strlen(s->name),over=16+sl+896+83;if(mlen>UINT32_MAX-over-8)return -2;size_t len=over+mlen;uint8_t *M=malloc(len);if(!M)return -2;uint8_t *f=field(M,s->name,sl);f=field(f,k->pk,896);f=field(f,ap,83);field(f,m,mlen);
 EVP_MD_CTX *ctx=EVP_MD_CTX_new();int rc=-2;uint8_t payload[256],raw[886],coins[NCOINS];int32_t a[N],s1[N],s2[N];if(!ctx)goto end;
 uint64_t start=now_ns();stats->aux_calls=1;if(!qtr_aux_sign(sk,M,len,rawaux))goto end;stats->aux_ns=now_ns()-start;memcpy(payload+s->salt,rawaux,200);start=now_ns();sig[0]=id;
 for(unsigned j=0;j<cap;j++){stats->trials++;if(RAND_priv_bytes(payload,s->salt)!=1||RAND_priv_bytes(coins,NCOINS)!=1)goto end;
  if(!hash(ctx,"QTR-E01-H1",M,len,payload,s->salt,rawaux,200,1,sig+1,s->tag)||!hash(ctx,"QTR-E01-H2",M,len,sig+1,s->tag,NULL,0,0,raw,886))goto end;
  if(!qtr_verify_mask(raw,a)){stats->raw_reject++;continue;}add_target(s,payload,a);
  int r=qtr_sign_proposal(k,a,coins,s1,s2,stats);if(r==-1){stats->fallbacks++;uint64_t t=now_ns();r=fallback(a,coins,s1,s2);stats->fallback_ns+=now_ns()-t;if(r==0)stats->local_reject++;}if(r<0)goto end;if(!r)continue;
  uint64_t norm=0;int good=1;for(int i=0;i<N;i++){if(s1[i]<-(int)s->radius||s1[i]>(int)s->radius||s2[i]<-2047||s2[i]>2047){good=0;break;}norm+=(int64_t)s1[i]*s1[i]+(int64_t)s2[i]*s2[i];}
  if(!good||norm>9000000){stats->public_reject++;continue;}if(!encode_response(s2,sig+1+s->tag)){stats->codec_reject++;continue;}rc=1;break;
 }
 if(rc!=1)rc=0;stats->lattice_ns=now_ns()-start;
 end:OPENSSL_cleanse(coins,sizeof coins);EVP_MD_CTX_free(ctx);free(M);return rc;
}
