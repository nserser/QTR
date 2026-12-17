"""QTR research specification. These suite identifiers are not legacy wire formats."""
from dataclasses import dataclass
from bisect import bisect_right
from hashlib import shake_256
from functools import lru_cache
from time import perf_counter_ns
from flint import arb, fmpq, ctx
import secrets
N=512; Q=12289; SIG2=53; B=500; SCALE=1<<4000; MAX=2047
K=Q**N; T=K*((1<<7088)//K)
@dataclass(frozen=True)
class Profile:
    header:int; radix:int; salt:int; tag:int; radius:int; aux:int; name:bytes; pk_len:int=65
    @property
    def suffix(self):return max(0,self.aux-200)
    @property
    def length(self):return 1+self.tag+B+self.suffix
SQI13=Profile(0x33,13,31,34,472,200,b'QTR-E01-v1-r13-SQIsign-p324-3',83)
SQI16=Profile(0x34,16,56,56,383,200,b'QTR-E01-v1-r16-SQIsign-p324-3',83)
PROFILES={p.header:p for p in (SQI13,SQI16)}
def frame(*xs):return b''.join(len(x).to_bytes(4,'big')+x for x in xs)
def H1(p,X,rho,u):return shake_256(frame(b'QTR-E01-H1',X,rho,u)).digest(p.tag)
def decode_mask(w):
    if not 0<=w<T:raise ValueError('raw range')
    return digits(w%K,Q,N)
def H2(X,t):
    return decode_mask(int.from_bytes(shake_256(frame(b'QTR-E01-H2',X,t)).digest(886),'big'))
def digits(x,b,n):
    v=[]
    for _ in range(n):x,d=divmod(x,b);v.append(d)
    if x:raise ValueError('rank overflow')
    return v
def rank(ds,b):
    x=0
    for d in reversed(ds):x=x*b+d
    return x
def center(x):return (x+Q//2)%Q-Q//2
def pk_encode(h):
    if len(h)!=N or any(not 0<=a<Q for a in h):raise ValueError('key')
    z=0
    for a in h:z=(z<<14)|a
    return z.to_bytes(896,'big')
def pk_decode(x):
    if len(x)!=896:raise ValueError('key length')
    h=digits(int.from_bytes(x,'big'),1<<14,N)[::-1]
    if max(h)>=Q:raise ValueError('key coefficient')
    return h
def mul(a,b):
    z=[0]*N
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if i+j<N:z[i+j]+=x*y
            else:z[i+j-N]-=x*y
    return [x%Q for x in z]
def split(sig,p):
    if len(sig)!=p.aux:raise ValueError('component length')
    return sig[:200].ljust(200,b'\0'),sig[200:]
def join(u,v,p):
    if len(u)!=200 or len(v)!=p.suffix or (p.aux<200 and any(u[p.aux:])):raise ValueError('component padding')
    return (u+v)[:p.aux]
def encode_target(p,rho,u):
    if len(rho)!=p.salt or len(u)!=200:raise ValueError('payload')
    return [d*Q//p.radix for d in digits(int.from_bytes(rho+u,'big'),p.radix,N)]
def recover(p,y):
    ds=[];s1=[]
    for x in y:
        j=(p.radix*x)//Q
        good=[(i,center(i*Q//p.radix-x)) for i in (j,(j+1)%p.radix) if abs(center(i*Q//p.radix-x))<=p.radius]
        if len(good)!=1:raise ValueError('target gap')
        d,r=good[0];ds.append(d);s1.append(r)
    try:out=rank(ds,p.radix).to_bytes(p.salt+200,'big')
    except OverflowError as exc:raise ValueError('unused rank') from exc
    return out[:p.salt],out[p.salt:],s1
@lru_cache(maxsize=1)
def weights():
    old=ctx.prec;ctx.prec=420
    try:
        w=[]
        for x in range(-MAX,MAX+1):
            v=arb(fmpq(-x*x,2*SIG2**2)).exp()*(1<<48)
            if x==0:a=1<<48
            else:
                lo=v.lower().ceil().unique_fmpz();hi=v.upper().ceil().unique_fmpz()
                if lo is None or lo!=hi:raise ArithmeticError('uncertain codec weight')
                a=int(lo)
            w.append(a)
        c=[0]
        for a in w:c.append(c[-1]+a)
        return w,c,c[-1]
    finally:ctx.prec=old
def encode(s):
    if len(s)!=N or any(abs(x)>MAX for x in s):raise ValueError('codec alphabet')
    w,c,U=weights(); l,p,d=0,1,1
    for x in s:
        j=x+MAX;l,p,d=l*U+p*c[j],p*w[j],d*U
    k=(SCALE*l+d-1)//d
    if (k+1)*d>SCALE*(l+p):raise ValueError('codec capacity')
    return k.to_bytes(B,'big')
def decode(blob):
    if len(blob)!=B:raise ValueError('codec length')
    w,c,U=weights(); k=int.from_bytes(blob,'big'); a=2*k+1; d=2*SCALE; s=[]
    for _ in range(N):
        j=bisect_right(c,a*U//d)-1
        if not 0<=j<len(w):raise ValueError('codec midpoint')
        s.append(j-MAX);a,d=a*U-c[j]*d,d*w[j]
    if encode(s)!=blob:raise ValueError('noncanonical codec')
    return s
def verify(p,pk,ap,m,sig,aux_verify,multiply=mul,decode_response=decode,stages=None):
    """Strict wrapper; auxiliary backend owns component-specific validation."""
    def mark(name,t):
        if stages is not None:stages[name]=perf_counter_ns()-t
    try:
        t0=perf_counter_ns()
        if len(ap)!=p.pk_len or len(sig)!=p.length or sig[0]!=p.header: return False
        h=pk_decode(pk);t=sig[1:1+p.tag];v=sig[1+p.tag+B:];M=frame(p.name,pk,ap,m);X=frame(M,v);mark('parse_context',t0)
        t0=perf_counter_ns();s2=decode_response(sig[1+p.tag:1+p.tag+B]);mark('codec',t0)
        t0=perf_counter_ns();a=H2(X,t);mark('h2_mask',t0)
        t0=perf_counter_ns();y=[(x-z)%Q for x,z in zip(multiply(h,s2),a)];mark('multiply',t0)
        t0=perf_counter_ns();rho,u,s1=recover(p,y);mark('recover',t0)
        t0=perf_counter_ns()
        if H1(p,X,rho,u)!=t or max(map(abs,s1))>p.radius or max(map(abs,s1+s2))>MAX or sum(x*x for x in s1+s2)>9000000:return False
        raw=join(u,v,p);mark('tag_norm_join',t0)
        t0=perf_counter_ns();ok=aux_verify(ap,M,raw);mark('auxiliary',t0);return bool(ok)
    except (ValueError,OverflowError):return False
