"""One native signer, prepared by the existing exact geometry. Exact fallback
uses the same 240-bit coins and same factorized finite probability contract.
Research-only, no secret-dependent timing claim. Never retry a failed fallback.
"""
import ctypes as C, math, sys, time
from pathlib import Path
from bisect import bisect_right
from math import prod
from flint import fmpq, arb, ctx, fmpq_poly as P
from sampler import Prepared, A, CUT, mul, splitp, merge
from qtr import N,Q,K,center
COIN=30; LEAVES=2*N; NCOINS=(LEAVES+1)*COIN
I32=C.c_int32; ARR=I32*N
class Node(C.Structure):
    _fields_=[(x,I32) for x in ('n','even','odd','off','leaf')]+[(x,C.c_double) for x in ('l1','err','s2','s2err','invlo','invhi','steplo','stephi')]
class Key(C.Structure):
    _fields_=[(x,ARR) for x in ('f','g','F','G')]+[('pk',C.c_uint8*896),('initial',C.c_uint8*COIN),('nodes',Node*(4*N-2)),('shifts',C.c_double*(2*N*9+N)),('root1',I32),('root2',I32),('topoff',I32),('topl1',C.c_double),('toperr',C.c_double)]
class Stats(C.Structure):
    _fields_=[(x,C.c_uint64) for x in ('trials','leaves','local_reject','global_reject','public_reject','codec_reject','raw_reject','fallbacks','fallback_ns','aux_ns','lattice_ns','aux_calls','fallback_reason','fallback_leaf','fallback_depth')]
    def asdict(self):return {x:getattr(self,x) for x,_ in self._fields_}
FALLBACK=C.CFUNCTYPE(C.c_int,C.POINTER(I32),C.POINTER(C.c_uint8),C.POINTER(I32),C.POINTER(I32))
def rat(v):return fmpq(*v.as_integer_ratio())
def upper(q):
    x=float(q)
    if not math.isfinite(x):raise ArithmeticError('float bound')
    while rat(x)<q:x=math.nextafter(x,math.inf)
    return x
def lower(q):return -upper(-q)
def ball_bounds(x):
    # Arb endpoints are exact dyadic rationals, outward-round again to binary64.
    return lower(x.lower().fmpq()),upper(x.upper().fmpq())
def intval(x):
    u=x.upper().ceil().unique_fmpz()
    if u is None:raise ArithmeticError('upper integer')
    return int(u)
def subtable(mu,s2,Uj):
    k=int(mu.floor());frac=mu-k;r=24 if s2<=fmpq(121,100) else 48
    old=ctx.prec;ctx.prec=448
    try:
        cuts=[];s=0
        for j in range(-r,r+1):
            v=arb(-((j-frac)**2)/(2*s2)).exp()*A
            l=v.lower().floor().unique_fmpz();h=v.upper().ceil().unique_fmpz()
            if l is None or h is None or not 0<=min(A,int(h))-max(0,int(l))<=1<<24:raise ArithmeticError('mass enclosure')
            s+=max(0,int(l));cuts.append(CUT*s//Uj)
        if cuts[-1]>CUT:raise ArithmeticError('upper envelope')
        return k-r,cuts
    finally:ctx.prec=old
class FastPrepared:
    def __init__(self,ref,lib=None):
        self.ref=ref;self.key=Key();self.offset=0;self.nodecount=0;self.leaves=[];self.last_error=None
        self.lib=lib or C.CDLL(str(Path(__file__).resolve().parents[1]/'build/libqtrsign.so'))
        self.lib.qtr_sign_message.argtypes=[C.POINTER(Key),C.c_uint,C.c_void_p,C.c_void_p,C.c_void_p,C.c_size_t,C.c_uint,C.c_void_p,C.c_void_p,C.POINTER(Stats),FALLBACK];self.lib.qtr_sign_message.restype=C.c_int
        self.lib.qtr_sign_proposal.argtypes=[C.POINTER(Key),C.POINTER(I32),C.c_void_p,C.POINTER(I32),C.POINTER(I32),C.POINTER(Stats)];self.lib.qtr_sign_proposal.restype=C.c_int
        self.lib.qtr_sign_leaf.argtypes=[C.POINTER(Node),C.c_double,C.c_double,C.c_void_p,C.POINTER(I32)];self.lib.qtr_sign_leaf.restype=C.c_int
        self.lib.qtr_sign_encode.argtypes=[C.POINTER(I32),C.c_void_p];self.lib.qtr_sign_encode.restype=C.c_int
        for name in ('f','g','F','G'):
            vals=[int(getattr(ref,name)[i]) for i in range(N)]
            if max(map(abs,vals))>127:raise ValueError('native trapdoor bound')
            getattr(self.key,name)[:]=vals
        self.key.pk[:]=ref.pk
        old=ctx.prec;ctx.prec=448
        try:
            # Reference ambient upper bound relative to continuous normalizer.
            continuous=(2*arb.pi()*105*53)**N
            gap=(arb(ref.Z)/A/continuous)-1
            if not gap.upper()<arb(2)**(-397):raise ArithmeticError('ambient upper gap')
            self.key.root2=self.add(ref.second);self.key.root1=self.add(ref.first)
            self.key.topoff,self.key.topl1,self.key.toperr=self.shift(ref.shift,N)
            assert self.nodecount==4*N-2 and len(self.leaves)==LEAVES
            # Global initial coin: use exact integer upper normalizer, not rounded doubles.
            g=CUT*K*20*prod(x[2] for x in self.leaves)//(101*ref.Z*A**(LEAVES-1))
            if not 0<g<CUT:raise ArithmeticError('factorized global envelope contract')
            self.initial=g;self.key.initial[:]=g.to_bytes(COIN,'big')
        finally:ctx.prec=old
        self.callback=FALLBACK(self._callback)
    def shift(self,p,n):
        q=[p[i] for i in range(n)];v=[float(x) for x in q];e=sum((abs(x-rat(y)) for x,y in zip(q,v)),fmpq(0));l1=sum(map(abs,q),fmpq(0));off=self.offset;self.offset+=n
        self.key.shifts[off:self.offset]=v
        return off,upper(l1),upper(e)
    def add(self,t):
        i=self.nodecount;self.nodecount+=1;d=self.key.nodes[i]
        if t.n==1:
            s=t.s2;d.n=-24 if s<=fmpq(121,100) else -48;d.leaf=len(self.leaves)
            d.s2=float(s);d.s2err=upper(abs(s-rat(d.s2)))
            x=(-2*arb.pi()**2*arb(s)).exp();scale=(2*arb.pi()*arb(s)).sqrt();full=scale*(1+x)/(1-x)
            # Replace the j=2 geometric term x^2 by the true theta term x^4.
            # Strict slack exceeds dyadic rounding even at s^2=4.
            Uj=intval(A*(full-2*scale*(x**2-x**4)))
            if not (arb(Uj)/A < full.lower()):raise ArithmeticError('rounded upper exceeds qualified envelope')
            inv=fmpq(A,Uj);d.invlo=lower(inv);d.invhi=upper(inv)
            d.steplo,d.stephi=ball_bounds((-1/arb(s)).exp())
            self.leaves.append((i,s,Uj));t.qtr_sign_leaf_index=d.leaf
        else:
            d.n=t.n;d.off,d.l1,d.err=self.shift(t.shift,t.n//2);d.odd=self.add(t.odd);d.even=self.add(t.even)
        return i
    def exact_walk(self,t,c,coins,counters=None):
        if t.n==1:
            i=t.qtr_sign_leaf_index;_,s,Uj=self.leaves[i];base,cuts=subtable(c[0],s,Uj);j=bisect_right(cuts,int.from_bytes(coins[(1+i)*COIN:(2+i)*COIN],'big'))
            if counters is not None:counters[0]+=1
            return P([base+j]) if j<len(cuts) else None
        ce,co=splitp(c,t.n);o=self.exact_walk(t.odd,co,coins,counters)
        if o is None:return None
        e=self.exact_walk(t.even,ce-mul(t.shift,o-co,t.n//2),coins,counters)
        if e is None:return None
        return merge(e,o,t.n)
    def exact_proposal(self,target,coins,counters=None):
        if int.from_bytes(coins[:COIN],'big')>=self.initial:return None
        p=self.ref;cp=P([center(x) for x in target]);t1=mul(p.F,cp,N)/Q;t2=-mul(p.f,cp,N)/Q
        k2=self.exact_walk(p.second,t2,coins,counters)
        if k2 is None:return None
        k1=self.exact_walk(p.first,t1-mul(p.shift,k2-t2,N),coins,counters)
        if k1 is None:return None
        s1=cp+mul(p.g,k1,N)+mul(p.G,k2,N);s2=-mul(p.f,k1,N)-mul(p.F,k2,N)
        return tuple([int(z[i]) for i in range(N)] for z in (s1,s2))
    def _callback(self,target,coins,s1,s2):
        try:
            z=self.exact_proposal(list(target[:N]),C.string_at(coins,NCOINS))
            if z is None:return 0
            if any(not -(1<<31)<=x<(1<<31) for a in z for x in a):raise ArithmeticError('fallback output range')
            # ctypes pointers accept indexed writes, but not Python slice assignment.
            for i in range(N):s1[i]=z[0][i];s2[i]=z[1][i]
            return 1
        except BaseException as e:
            self.last_error=e;return -2
    def native_proposal(self,target,coins):
        a,b=ARR(),ARR();s=Stats();r=self.lib.qtr_sign_proposal(C.byref(self.key),ARR(*target),coins,a,b,C.byref(s));return r,(list(a),list(b)),s.asdict()
    def sign(self,p,ap,sk,m,cap=3000):
        if p.header not in (51,52) or len(ap)!=83 or len(sk)!=270 or not 0<=cap<=3000:raise ValueError('suite or key or cap')
        sig=C.create_string_buffer(p.length);raw=C.create_string_buffer(200);s=Stats();self.last_error=None
        rc=self.lib.qtr_sign_message(C.byref(self.key),p.header,ap,sk,m,len(m),cap,sig,raw,C.byref(s),self.callback)
        if rc<0:raise RuntimeError('explicit native/fallback error') from self.last_error
        return (sig.raw if rc==1 else None),raw.raw,s.asdict()
