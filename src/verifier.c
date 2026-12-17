/* Exact public verification, one native pipeline. Research-only; variable time. */
#include "verifier.h"
#include "sqi_adapter.h"
#include <gmp.h>
#include <openssl/evp.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include "codec_table.h"
#define N 512
#define Q 12289
#define B 500
#define W 4095
#define U cumulative[W]
_Static_assert(sizeof(unsigned long)==8,"64-bit GMP ABI required");
typedef struct { uint8_t pk[896],ap[83]; uint32_t h[N]; } prepared_t;
typedef struct { unsigned radix, salt, tag, radius; const char *name; } suite_t;
static const suite_t suite13={13,31,34,472,"QTR-E01-v1-r13-SQIsign-p324-3"},suite16={16,56,56,383,"QTR-E01-v1-r16-SQIsign-p324-3"};
static const suite_t *suite(unsigned id){return id==51?&suite13:id==52?&suite16:NULL;}
static uint32_t modq(int32_t x){int32_t r=x%Q;return r<0?r+Q:r;}
static int32_t center(int32_t x){return (int32_t)modq(x+Q/2)-Q/2;}
/* Precomputed stage twiddles, twist factors, bit reversal. Generated offline. */
#include "ntt_table.h"
static void ntt(uint32_t *a,const uint16_t *tw){for(unsigned i=0;i<N;i++){unsigned j=rev[i];if(i<j){uint32_t t=a[i];a[i]=a[j];a[j]=t;}}for(unsigned len=2;len<=N;len*=2){unsigned half=len/2;for(unsigned i=0;i<N;i+=len)for(unsigned j=0;j<half;j++){uint32_t x=a[i+j],y=a[i+j+half]*tw[half-1+j]%Q;uint32_t s=x+y,t=x+Q-y;a[i+j]=s>=Q?s-Q:s;a[i+j+half]=t>=Q?t-Q:t;}}}
static void product(const prepared_t *p,const int32_t *s,int32_t *out){uint32_t a[N];for(unsigned i=0;i<N;i++)a[i]=modq(s[i])*twist[i]%Q;ntt(a,fw);for(unsigned i=0;i<N;i++)a[i]=a[i]*p->h[i]%Q;ntt(a,bw);for(unsigned i=0;i<N;i++)out[i]=a[i]*untwist_scaled[i]%Q;}
void *qtr_verify_prepare(const uint8_t *pk,size_t pklen,const uint8_t *ap,size_t aplen){if(!pk||!ap||pklen!=896||aplen!=83)return NULL;prepared_t *p=malloc(sizeof *p);if(!p)return NULL;memcpy(p->pk,pk,896);memcpy(p->ap,ap,83);unsigned bits=0;uint32_t acc=0;size_t at=0;for(unsigned i=0;i<N;i++){while(bits<14){acc=(acc<<8)|pk[at++];bits+=8;}bits-=14;uint32_t x=(acc>>bits)&16383;if(x>=Q){free(p);return NULL;}p->h[i]=x*twist[i]%Q;}ntt(p->h,fw);return p;}
void qtr_verify_free(void *p){free(p);}
/* Candidate from approximate ratio, *always* checked by exact GMP inequalities.
 * Failed estimate falls back to exact floor division. No error tolerance. */
static unsigned sym(unsigned long x){unsigned lo=0,hi=W;while(hi-lo>1){unsigned m=(lo+hi)/2;if(cumulative[m]<=x)lo=m;else hi=m;}return lo;}
static int decode_impl(const uint8_t *wire,int32_t *s,int speculative){mpz_t a,d,r,next,D,tmp;mpz_inits(a,d,r,next,D,tmp,NULL);mpz_import(a,B,1,1,1,0,wire);mpz_mul_2exp(a,a,1);mpz_add_ui(a,a,1);mpz_set_ui(d,1);mpz_mul_2exp(d,d,4001);int ok=1;
 for(unsigned i=0;i<N;i++){mpz_mul_ui(a,a,U);unsigned j=0;int good=0;if(speculative){long ea,ed;double aa=mpz_get_d_2exp(&ea,a),dd=mpz_get_d_2exp(&ed,d);double x=ldexp(aa/dd,(int)(ea-ed));if(x>=0&&x<(double)U){j=sym((unsigned long)x);mpz_mul_ui(next,d,cumulative[j+1]-cumulative[j]);mpz_set(r,a);mpz_submul_ui(r,d,cumulative[j]);good=mpz_sgn(r)>=0&&mpz_cmp(r,next)<0;}}
 if(!good){mpz_fdiv_q(tmp,a,d);if(!mpz_fits_ulong_p(tmp)||mpz_get_ui(tmp)>=U){ok=0;break;}j=sym(mpz_get_ui(tmp));mpz_mul_ui(next,d,cumulative[j+1]-cumulative[j]);mpz_set(r,a);mpz_submul_ui(r,d,cumulative[j]);if(mpz_sgn(r)<0||mpz_cmp(r,next)>=0){ok=0;break;}}
 s[i]=(int)j-2047;mpz_swap(a,r);mpz_swap(d,next);}
 if(ok){mpz_ui_pow_ui(D,U,N);mpz_mul_ui(tmp,D,3);ok=mpz_cmp(a,D)>=0&&mpz_cmp(a,tmp)<0;mpz_sub(tmp,d,D);ok=ok&&mpz_cmp(a,tmp)<=0;}
 mpz_clears(a,d,r,next,D,tmp,NULL);return ok;}
/* Second block route: exact small-state recurrence, recover its affine map
 * from the initial and final states, then certify on the full residual. */
static int decode_block2(const uint8_t *wire,int32_t *s,unsigned block,unsigned precision){
 mpz_t a,d,aa,dd,a0,d0,r,next,D,tmp,L,P,Ub;mpz_inits(a,d,aa,dd,a0,d0,r,next,D,tmp,L,P,Ub,NULL);mpz_import(a,B,1,1,1,0,wire);mpz_mul_2exp(a,a,1);mpz_add_ui(a,a,1);mpz_set_ui(d,1);mpz_mul_2exp(d,d,4001);int ok=1;
 for(unsigned i=0;i<N;){unsigned b=N-i<block?N-i:block;mp_bitcnt_t db=mpz_sizeinbase(d,2),shift=db>precision?db-precision:0;mpz_fdiv_q_2exp(a0,a,shift);mpz_fdiv_q_2exp(d0,d,shift);mpz_set(aa,a0);mpz_set(dd,d0);unsigned n=0;
  for(;n<b;n++){long ea,ed;double av=mpz_get_d_2exp(&ea,aa),dv=mpz_get_d_2exp(&ed,dd);double x=ldexp(av/dv*(double)U,(int)(ea-ed));if(!(x>=0&&x<(double)U))break;unsigned j=sym((unsigned long)x);s[i+n]=(int)j-2047;mpz_mul_ui(aa,aa,U);mpz_submul_ui(aa,dd,cumulative[j]);mpz_mul_ui(dd,dd,cumulative[j+1]-cumulative[j]);if(mpz_sgn(aa)<0||mpz_cmp(aa,dd)>=0)break;}
  int good=0;if(n==b){mpz_ui_pow_ui(Ub,U,b);mpz_mul(L,a0,Ub);mpz_sub(L,L,aa);mpz_divexact(L,L,d0);mpz_divexact(P,dd,d0);mpz_mul(r,a,Ub);mpz_submul(r,d,L);mpz_mul(next,d,P);good=mpz_sgn(r)>=0&&mpz_cmp(r,next)<0;}
  if(good){mpz_swap(a,r);mpz_swap(d,next);i+=b;continue;}
  for(unsigned z=0;z<b;z++){mpz_mul_ui(a,a,U);mpz_fdiv_q(tmp,a,d);if(!mpz_fits_ulong_p(tmp)||mpz_get_ui(tmp)>=U){ok=0;break;}unsigned j=sym(mpz_get_ui(tmp));mpz_submul_ui(a,d,cumulative[j]);mpz_mul_ui(d,d,cumulative[j+1]-cumulative[j]);s[i++]=(int)j-2047;}if(!ok)break;
 }
 if(ok){mpz_ui_pow_ui(D,U,N);mpz_mul_ui(tmp,D,3);ok=mpz_cmp(a,D)>=0&&mpz_cmp(a,tmp)<0;mpz_sub(tmp,d,D);ok=ok&&mpz_cmp(a,tmp)<=0;}
 mpz_clears(a,d,aa,dd,a0,d0,r,next,D,tmp,L,P,Ub,NULL);return ok;
}
int qtr_verify_decode(const uint8_t *wire,int32_t *s){return wire&&s&&decode_block2(wire,s,64,576);}
int qtr_verify_decode_exact(const uint8_t *wire,int32_t *s){return wire&&s&&decode_impl(wire,s,0);}
int qtr_verify_mask(const uint8_t *raw,int32_t *out){if(!raw||!out)return 0;mpz_t x,K,T;mpz_inits(x,K,T,NULL);mpz_import(x,886,1,1,1,0,raw);mpz_ui_pow_ui(K,Q,N);mpz_set_ui(T,1);mpz_mul_2exp(T,T,7088);mpz_fdiv_q(T,T,K);mpz_mul(T,T,K);int ok=mpz_cmp(x,T)<0;if(ok){mpz_mod(x,x,K);const unsigned long q4=(unsigned long)Q*Q*Q*Q;for(unsigned i=0;i<N;i+=4){unsigned long r=mpz_fdiv_q_ui(x,x,q4);for(unsigned j=0;j<4;j++){out[i+j]=r%Q;r/=Q;}}}mpz_clears(x,K,T,NULL);return ok;}
static int recover_target(unsigned id,const int32_t *y,uint8_t *payload,int32_t *s1,uint64_t *norm){const suite_t *p=suite(id);if(!p||!y||!payload)return 0;unsigned ds[N];for(unsigned i=0;i<N;i++){if(y[i]<0||y[i]>=Q)return 0;unsigned j=p->radix*(unsigned)y[i]/Q,k=(j+1)%p->radix;int a=center((int)(j*Q/p->radix)-y[i]),b=center((int)(k*Q/p->radix)-y[i]);int v=a>=-(int)p->radius&&a<=(int)p->radius,w=b>=-(int)p->radius&&b<=(int)p->radius;if(v==w)return 0;ds[i]=v?j:k;int r=v?a:b;if(s1)s1[i]=r;if(norm)*norm+=(int64_t)r*r;}
 if(p->radix==16){for(unsigned i=0;i<256;i++)payload[255-i]=(uint8_t)(ds[2*i]|ds[2*i+1]<<4);return 1;}
 mpz_t x;mpz_init(x);/* 13^17 < 2^64, group digits to reduce multiprecision operations. */
 for(int i=N;i>0;){unsigned long v=0,pow=1;int n=i>=17?17:i;for(int j=0;j<n;j++){v=v*13+ds[--i];pow*=13;}mpz_mul_ui(x,x,pow);mpz_add_ui(x,x,v);}int ok=mpz_sizeinbase(x,2)<=8*(p->salt+200);if(ok){size_t bytes=0;uint8_t tmp[231];mpz_export(tmp,&bytes,1,1,1,0,x);memset(payload,0,231);memcpy(payload+231-bytes,tmp,bytes);}mpz_clear(x);return ok;}
int qtr_verify_target(unsigned id,const int32_t *y,uint8_t *payload,int32_t *s1){return recover_target(id,y,payload,s1,NULL);}
int qtr_verify_product(const void *p,const int32_t *s,int32_t *out){if(!p||!s||!out)return 0;product(p,s,out);return 1;}
static void put32(uint8_t *p,size_t n){p[0]=n>>24;p[1]=n>>16;p[2]=n>>8;p[3]=n;}
static uint8_t *field(uint8_t *p,const void *x,size_t n){put32(p,n);if(n)memcpy(p+4,x,n);return p+4+n;}
static int update(EVP_MD_CTX *c,const void *p,size_t n){return !n||EVP_DigestUpdate(c,p,n)==1;}
static int hashfield(EVP_MD_CTX *c,const void *p,size_t n){uint8_t len[4];put32(len,n);return update(c,len,4)&&update(c,p,n);}
static int hash(EVP_MD_CTX *c,const char *label,const uint8_t *M,size_t mlen,const uint8_t *a,size_t alen,const uint8_t *b,size_t blen,int first,uint8_t *out,size_t olen){uint8_t len[4]={0};if(EVP_DigestInit_ex(c,EVP_shake256(),NULL)!=1||!hashfield(c,label,strlen(label)))return 0;put32(len,mlen+8);if(!update(c,len,4)||!hashfield(c,M,mlen))return 0;memset(len,0,4);if(!update(c,len,4)||!hashfield(c,a,alen)||(first&&!hashfield(c,b,blen)))return 0;return EVP_DigestFinalXOF(c,out,olen)==1;}
static int run(const prepared_t *p,unsigned id,const uint8_t *m,size_t mlen,const uint8_t *sig,size_t siglen,uint8_t *recovered,int verify_aux){const suite_t *s=suite(id);if(!p||!s||(!m&&mlen)||!sig||siglen!=1+s->tag+B||sig[0]!=id)return 0;size_t sl=strlen(s->name),over=16+sl+896+83;if(mlen>UINT32_MAX-over-8)return 0;size_t len=over+mlen;uint8_t *M=malloc(len);if(!M)return 0;uint8_t *f=field(M,s->name,sl);f=field(f,p->pk,896);f=field(f,p->ap,83);field(f,m,mlen);EVP_MD_CTX *ctx=EVP_MD_CTX_new();int ok=0;int32_t s2[N],a[N],y[N];uint8_t raw[886],payload[256],tag[56];if(!ctx||!qtr_verify_decode(sig+1+s->tag,s2))goto end;
 if(!hash(ctx,"QTR-E01-H2",M,len,sig+1,s->tag,NULL,0,0,raw,886)||!qtr_verify_mask(raw,a))goto end;product(p,s2,y);uint64_t norm=0;for(unsigned i=0;i<N;i++){y[i]=modq(y[i]-a[i]);norm+=(int64_t)s2[i]*s2[i];}if(norm>9000000||!recover_target(id,y,payload,NULL,&norm)||norm>9000000)goto end;
 if(!hash(ctx,"QTR-E01-H1",M,len,payload,s->salt,payload+s->salt,200,1,tag,s->tag)||memcmp(tag,sig+1,s->tag))goto end;
 if(verify_aux&&!qtr_aux_verify(p->ap,M,len,payload+s->salt))goto end;
 if(recovered)memcpy(recovered,payload+s->salt,200);ok=1;
 end:EVP_MD_CTX_free(ctx);free(M);return ok;}
int qtr_verify_signature(const void *p,unsigned id,const uint8_t *m,size_t mlen,const uint8_t *sig,size_t sl){return run(p,id,m,mlen,sig,sl,NULL,1);}
int qtr_verify_recover_public(const void *p,unsigned id,const uint8_t *m,size_t mlen,const uint8_t *sig,size_t sl,uint8_t *r){return r&&run(p,id,m,mlen,sig,sl,r,0);}
int qtr_verify_signature_cold(unsigned id,const uint8_t *pk,size_t pl,const uint8_t *ap,size_t al,const uint8_t *m,size_t ml,const uint8_t *sig,size_t sl){void *p=qtr_verify_prepare(pk,pl,ap,al);if(!p)return 0;int ok=qtr_verify_signature(p,id,m,ml,sig,sl);qtr_verify_free(p);return ok;}
