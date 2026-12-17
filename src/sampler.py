"""Exact rational ring geometry and bounded dyadic reference sampler.
Research implementation: no leakage guarantees, no arbitrary resource-failure claim.
"""
from flint import fmpq_poly as P, fmpq, arb, ctx, fmpz_mod_poly_ctx
from functools import lru_cache
from time import perf_counter_ns
from math import prod
import secrets
from qtr import N,Q,K,MAX,encode,encode_target,H1,H2,split,frame,pk_encode,center
A=1<<384; CUT=1<<240
@lru_cache(None)
def modulus(n):return P([1]+[0]*(n-1)+[1])
def mul(a,b,n):return (a*b)%modulus(n)
def negx(a,n):return P([(-1 if i&1 else 1)*a[i] for i in range(n)])
def bar(a,n):return P([a[0]]+[-a[n-i] for i in range(1,n)])
def splitp(a,n):return P([a[i] for i in range(0,n,2)]),P([a[i] for i in range(1,n,2)])
def merge(a,b,n):return P([v for i in range(n//2) for v in (a[i],b[i])])
def inv(a,n):
    if n==1:return P([1/a[0]])
    an=negx(a,n);v=mul(a,an,n);e,o=splitp(v,n)
    if o:raise ArithmeticError('field norm not even')
    r=mul(an,merge(inv(e,n//2),P(),n),n)
    if mul(a,r,n)!=P([1]):raise ArithmeticError('inverse')
    return r
class Tree:
    def __init__(self,D,n):
        self.n=n
        if n==1:
            self.s2=1/D[0]
            if not fmpq(4,25)<=self.s2<=4:raise ValueError('leaf qualification')
            self.widths=[self.s2];return
        if bar(D,n)!=D:raise ArithmeticError('Gram not Hermitian')
        a,b=splitp(D,n);m=n//2
        self.shift=mul(inv(a,m),mul(P([0,1]),b,m),m)
        H=a-mul(b,self.shift,m)
        self.even=Tree(a,m);self.odd=Tree(H,m)
        self.widths=self.even.widths+self.odd.widths
    def sample(self,c,masses,stats):
        if self.n==1:
            v,L=scalar(c[0],self.s2);masses.append(L);stats['scalar_draws']+=1;return P([v])
        ce,co=splitp(c,self.n);o=self.odd.sample(co,masses,stats)
        e=self.even.sample(ce-mul(self.shift,o-co,self.n//2),masses,stats)
        return merge(e,o,self.n)
@lru_cache(maxsize=16384)
def scalar_table(frac,s2):
    r=24 if s2<=fmpq(121,100) else 48
    old=ctx.prec;ctx.prec=448
    try:
        lo=[];hi=[]
        for k in range(-r,r+1):
            t=arb(-((k-frac)**2)/(2*s2)).exp()*A
            l=t.lower().floor().unique_fmpz();u=t.upper().ceil().unique_fmpz()
            if l is None or u is None:raise ArithmeticError('endpoint not integer')
            l=max(0,int(l));u=min(A,int(u))
            if not 0<=u-l<=1<<24:raise ArithmeticError('exp enclosure contract')
            lo.append(l);hi.append(u)
        L,U=sum(lo),sum(hi)
        if 100*L<=45*A:raise ArithmeticError('normalizer bound')
        c=[];s=0
        for x in lo[:-1]:s+=x;c.append(CUT*s//U)
        return r,c,L
    finally:ctx.prec=old

def scalar(mu,s2):
    from bisect import bisect_right
    k=int(mu.floor());r,c,L=scalar_table(mu-k,s2)
    return k-r+bisect_right(c,secrets.randbits(240)),L
@lru_cache(None)
def ambient_upper():
    old=ctx.prec;ctx.prec=448
    try:
        z=(2*arb.pi()*105*53)**N*(1+arb(2)**(-399))*A
        u=z.upper().ceil().unique_fmpz()
        # Large integer endpoint can have >448 bits; exact dyadic upper endpoint itself is integral.
        if u is None:raise ArithmeticError('ambient upper')
        return int(u)
    finally:ctx.prec=old
class Prepared:
    def __init__(self,f,g,F,G):
        self.f,self.g,self.F,self.G=map(P,(f,g,F,G));n=N
        if mul(self.f,self.G,n)-mul(self.g,self.F,n)!=P([Q]):raise ValueError('NTRU equation')
        C=fmpz_mod_poly_ctx(Q); mod=C([1]+[0]*(n-1)+[1]); ff=C(list(map(int,f)));gg=C(list(map(int,g)))
        gcd,ffinv,_=ff.xgcd(mod)
        if gcd!=C([1]):raise ValueError('f not invertible')
        h=(ffinv*gg)%mod;self.h=[int(h[i]) for i in range(n)];self.pk=pk_encode(self.h)
        D=mul(bar(self.g,n),self.g,n)/105**2+mul(bar(self.f,n),self.f,n)/53**2
        L=mul(bar(self.g,n),self.G,n)/105**2+mul(bar(self.f,n),self.F,n)/53**2
        Di=inv(D,n);self.shift=mul(Di,L,n);S=Di*fmpq(Q**2,105**2*53**2)
        D2=mul(bar(self.G,n),self.G,n)/105**2+mul(bar(self.F,n),self.F,n)/53**2
        if D2-mul(bar(L,n),self.shift,n)!=S:raise ArithmeticError('Schur determinant')
        self.first=Tree(D,n);self.second=Tree(S,n);ws=self.first.widths+self.second.widths
        old=ctx.prec;ctx.prec=192
        try:
            c=arb(1)
            for s in ws:
                x=(-2*arb.pi()**2*arb(s)).exp();c*= (1+x)/(1-x)
            if not c.upper()<=arb(fmpq(101,20)):raise ValueError('envelope qualification')
            self.envelope=str(c);self.width_range=[float(min(ws)),float(max(ws))]
        finally:ctx.prec=old
        self.Z=ambient_upper()
    def proposal(self,c,stats):
        n=N;cp=P([center(x) for x in c]); masses=[]
        t1=mul(self.F,cp,n)/Q;t2=-mul(self.f,cp,n)/Q
        k2=self.second.sample(t2,masses,stats);k1=self.first.sample(t1-mul(self.shift,k2-t2,n),masses,stats)
        if len(masses)!=2*N:raise ArithmeticError('leaf count')
        cut=(CUT*K*20*prod(masses))//(101*self.Z*A**(2*N-1))
        if secrets.randbits(240)>=min(CUT,cut):stats['correction_reject']+=1;return None
        s1=cp+mul(self.g,k1,n)+mul(self.G,k2,n);s2=-mul(self.f,k1,n)-mul(self.F,k2,n)
        if any(x.denominator!=1 for x in [s1[i] for i in range(n)]+[s2[i] for i in range(n)]):raise ArithmeticError('integrality')
        return [int(s1[i]) for i in range(n)],[int(s2[i]) for i in range(n)]
    def sign(self,p,aux,ap,ask,m,cap=3000):
        stats=dict(trials=0,scalar_draws=0,correction_reject=0,public_reject=0,codec_reject=0,raw_reject=0,aux_calls=1)
        start=perf_counter_ns();M=frame(p.name,self.pk,ap,m);raw=aux.sign(ask,M);stats['aux_ns']=perf_counter_ns()-start
        u,v=split(raw,p);X=frame(M,v);start=perf_counter_ns()
        for _ in range(cap):
            stats['trials']+=1;rho=secrets.token_bytes(p.salt);t=H1(p,X,rho,u)
            try:a=H2(X,t)
            except ValueError:stats['raw_reject']+=1;continue
            c=[(x+y)%Q for x,y in zip(a,encode_target(p,rho,u))];z=self.proposal(c,stats)
            if z is None:continue
            s1,s2=z
            if max(map(abs,s1))>p.radius or max(map(abs,s1+s2))>MAX or sum(x*x for x in s1+s2)>9000000:stats['public_reject']+=1;continue
            try:b=encode(s2)
            except ValueError:stats['codec_reject']+=1;continue
            stats['lattice_ns']=perf_counter_ns()-start
            return bytes([p.header])+t+b+v,raw,stats
        stats['lattice_ns']=perf_counter_ns()-start
        return None,raw,stats
