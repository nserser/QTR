/* Exact native research kernels. No secret-dependent operations in this file. */
#include <stdint.h>
#include <stddef.h>
#include <string.h>
#include <gmp.h>
#define N 512
#define Q 12289
#define W 4095
#define B 500
static uint32_t powmod(uint32_t a,unsigned e){uint32_t r=1;while(e){if(e&1)r=r*a%Q;a=a*a%Q;e>>=1;}return r;}
static void ntt(uint32_t *a,int inverse){
    const uint32_t psi=powmod(11,12),omega=psi*psi%Q;
    for(unsigned i=1,j=0;i<N;i++){unsigned b=N>>1;for(;j&b;b>>=1)j^=b;j^=b;if(i<j){uint32_t t=a[i];a[i]=a[j];a[j]=t;}}
    for(unsigned len=2;len<=N;len*=2){uint32_t wlen=powmod(omega,N/len);if(inverse)wlen=powmod(wlen,Q-2);
        for(unsigned i=0;i<N;i+=len){uint32_t w=1;for(unsigned j=0;j<len/2;j++){uint32_t u=a[i+j],v=a[i+j+len/2]*w%Q;a[i+j]=(u+v)%Q;a[i+j+len/2]=(u+Q-v)%Q;w=w*wlen%Q;}}}
    if(inverse){uint32_t inv=powmod(N,Q-2);for(unsigned i=0;i<N;i++)a[i]=a[i]*inv%Q;}
}
static uint32_t modq(int32_t x){int32_t r=x%Q;return (uint32_t)(r<0?r+Q:r);}
int qtr_ref_prepare(const int32_t *h,uint32_t *out){uint32_t psi=powmod(11,12),w=1;for(unsigned i=0;i<N;i++){if(h[i]<0||h[i]>=Q)return 0;out[i]=h[i]*w%Q;w=w*psi%Q;}ntt(out,0);return 1;}
int qtr_ref_multiply(const uint32_t *h,const int32_t *s,int32_t *out){uint32_t a[N],psi=powmod(11,12),w=1;for(unsigned i=0;i<N;i++){a[i]=modq(s[i])*w%Q;w=w*psi%Q;}ntt(a,0);for(unsigned i=0;i<N;i++)a[i]=a[i]*h[i]%Q;ntt(a,1);w=1;psi=powmod(psi,Q-2);for(unsigned i=0;i<N;i++){out[i]=a[i]*w%Q;w=w*psi%Q;}return 1;}
static int32_t centered(int32_t x){return (int32_t)modq(x+Q/2)-Q/2;}
/* Return both recovered payload and centered residual. Independent exhaustive symbol search. */
int qtr_ref_recover(unsigned radix,int radius,const int32_t *y,uint8_t *payload,size_t plen,int32_t *s1){
    if((radix!=13&&radix!=16)||plen!=(radix==13?231:256))return 0;
    mpz_t r;mpz_init(r);int ok=1;
    for(int i=N-1;i>=0;i--){int found=0,d=0,res=0;if(y[i]<0||y[i]>=Q){ok=0;break;}for(unsigned j=0;j<radix;j++){int t=centered((int)(j*Q/radix)-y[i]);if(t>=-radius&&t<=radius){found++;d=j;res=t;}}if(found!=1){ok=0;break;}mpz_mul_ui(r,r,radix);mpz_add_ui(r,r,d);s1[i]=res;}
    if(ok&&mpz_sizeinbase(r,2)>8*plen)ok=0;
    if(ok){size_t bytes=0;uint8_t tmp[256]={0};mpz_export(tmp,&bytes,1,1,1,0,r);memset(payload,0,plen);memcpy(payload+plen-bytes,tmp,bytes);}mpz_clear(r);return ok;
}
/* The table is supplied as checked uint64 cumulative weights. GMP uses 64-bit limbs here. */
_Static_assert(sizeof(unsigned long)>=8,"requires 64-bit unsigned long");
int qtr_ref_decode(const uint8_t *wire,const uint64_t *c,int32_t *s){
    mpz_t k,a,d,l,p,D,A,tmp,cmp,oldp;mpz_inits(k,a,d,l,p,D,A,tmp,cmp,oldp,NULL);
    mpz_import(k,B,1,1,1,0,wire);mpz_mul_ui(a,k,2);mpz_add_ui(a,a,1);mpz_set_ui(A,1);mpz_mul_2exp(A,A,4000);mpz_mul_ui(d,A,2);mpz_set_ui(p,1);mpz_set_ui(D,1);
    unsigned long U=c[W];int ok=1;
    for(unsigned i=0;i<N;i++){
        mpz_mul_ui(a,a,U);mpz_fdiv_q(tmp,a,d);if(!mpz_fits_ulong_p(tmp)){ok=0;break;}unsigned long x=mpz_get_ui(tmp);if(x>=U){ok=0;break;}
        unsigned lo=0,hi=W;while(hi-lo>1){unsigned m=(lo+hi)/2;if(c[m]<=x)lo=m;else hi=m;}
        unsigned long w=c[lo+1]-c[lo];s[i]=(int)lo-2047;
        mpz_submul_ui(a,d,c[lo]);mpz_mul_ui(d,d,w);
        mpz_mul_ui(l,l,U);mpz_addmul_ui(l,p,c[lo]);mpz_mul_ui(p,p,w);mpz_mul_ui(D,D,U);
    }
    if(ok){/* first contained cell: (k-1)D < A l <= kD and (k+1)D <= A(l+p) */
        mpz_mul(tmp,A,l);mpz_mul(cmp,k,D);if(mpz_cmp(tmp,cmp)>0)ok=0;
        mpz_sub(cmp,cmp,D);if(mpz_cmp(tmp,cmp)<=0)ok=0;
        mpz_add(cmp,cmp,D);mpz_add(cmp,cmp,D);mpz_add(tmp,l,p);mpz_mul(tmp,tmp,A);if(mpz_cmp(cmp,tmp)>0)ok=0;
    }
    mpz_clears(k,a,d,l,p,D,A,tmp,cmp,oldp,NULL);return ok;
}
