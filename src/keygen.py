"""QTR lattice key generation: integer-weight f,g sampling and an explicit bounded solver policy.
The key-generation distribution is specific to this QTR research construction.
"""
from flint import fmpz_poly as Z, fmpq_poly as P, fmpq, arb, ctx, fmpz_mod_poly_ctx
from functools import lru_cache
from bisect import bisect_right
from collections import Counter
from math import gcd
from time import perf_counter_ns
import numpy as np
import secrets
from sampler import Prepared,bar,mul,inv
from qtr import N,Q
@lru_cache(None)
def mod(n):return Z([1]+[0]*(n-1)+[1])
def zmul(a,b,n):return (a*b)%mod(n)
def neg(a,n):return Z([a[i]*(-1 if i&1 else 1) for i in range(n)])
def norm(a,n):
    z=zmul(a,neg(a,n),n)
    if any(z[i] for i in range(1,n,2)):raise ArithmeticError('odd norm term')
    return Z([z[i] for i in range(0,n,2)])
def lift(a,n):return Z([v for i in range(n//2) for v in (a[i],0)])
def xgcd(a,b):
    x,y,u,v=1,0,0,1
    while b:k,a,b=a//b,b,a%b;x,u=u,x-k*u;y,v=v,y-k*v
    if a<0:return -a,-x,-y
    return a,x,y
@lru_cache(None)
def twist(n):return np.exp(1j*np.pi*np.arange(n)/n)
def fft(a,n,scale):
    # Scale integer coefficients BEFORE converting to float. For small inputs no shift.
    return np.fft.fft(np.array([float(int(a[i])>>scale) if scale else float(a[i]) for i in range(n)])*twist(n))
def bits(a,b,n):return max(max(abs(int(x)).bit_length() for x in (a[i] for i in range(n))),max(abs(int(x)).bit_length() for x in (b[i] for i in range(n))))
def solve(f,g,n):
    if n==1:
        d,a,b=xgcd(int(f[0]),int(g[0]))
        if d!=1:raise ValueError('resultant gcd')
        return Z([-Q*b]),Z([Q*a])
    F,G=solve(norm(f,n),norm(g,n),n//2)
    F=zmul(lift(F,n),neg(g,n),n);G=zmul(lift(G,n),neg(f,n),n)
    # Bounded deterministic floating Babai with exact residuals. Fail closed if ill-conditioned.
    # Conservative common shift ensures FFT intermediates stay finite.
    sf=max(0,bits(f,g,n)-45);ff=fft(f,n,sf);gg=fft(g,n,sf);den=abs(ff)**2+abs(gg)**2
    if not np.all(np.isfinite(den)) or np.min(den)==0:raise ValueError('solver conditioning')
    for _ in range(4096):
        shift=max(0,bits(F,G,n)-bits(f,g,n)-24);sF=sf+shift
        FF=fft(F,n,sF);GG=fft(G,n,sF)
        z=np.fft.ifft((FF*np.conj(ff)+GG*np.conj(gg))/den)*np.conj(twist(n))
        if not np.all(np.isfinite(z)):raise ValueError('solver conditioning')
        k=Z([int(round(x.real))<<shift for x in z])
        if not k:
            if shift:raise ValueError('solver stalled')
            break
        F-=zmul(k,f,n);G-=zmul(k,g,n)
    else:raise ValueError('solver cap')
    if zmul(f,G,n)-zmul(g,F,n)!=Z([Q]):raise ArithmeticError('NTRU residual')
    return F,G
@lru_cache(None)
def candidate_cdf():
    old=ctx.prec;ctx.prec=420
    try:
        s=fmpq(117**2*Q,100**2*2*N);c=[];z=0
        for x in range(-64,65):
            a=arb(-fmpq(x*x,2)/s).exp()*2**256
            if x==0:w=2**256
            else:
                l=a.lower().ceil().unique_fmpz();r=a.upper().ceil().unique_fmpz()
                if l is None or l!=r:raise ArithmeticError('candidate weight')
                w=int(l)
            z+=w;c.append(z)
        return c
    finally:ctx.prec=old
def candidate():
    c=candidate_cdf();return [bisect_right(c,secrets.randbelow(c[-1]))-64 for _ in range(N)]
def generate(cap=4096,on_attempt=None):
    """Draw from the documented candidate/rejection law.

    ``on_attempt`` receives only public accounting data after each complete
    candidate decision.  It must not receive the candidate coefficients or
    trapdoor.  Logging does not consume randomness or alter acceptance.
    """
    stats=Counter();limit=fmpq(117**2*Q,100**2);C=fmpz_mod_poly_ctx(Q);m=C([1]+[0]*(N-1)+[1]);
    def record(attempt,reason,started):
        if on_attempt is not None:
            on_attempt(dict(attempt=attempt,outcome=reason,elapsed_ns=perf_counter_ns()-started,counts=dict(stats)))
    for attempt in range(1,cap+1):
        started=perf_counter_ns();stats['raw']+=1;f,g=candidate(),candidate()
        if not (sum(f)&1 and sum(g)&1):stats['parity']+=1;record(attempt,'reject_parity',started);continue
        if sum(x*x for x in f+g)>limit:stats['energy']+=1;record(attempt,'reject_energy',started);continue
        # This screening is part of the NEW explicitly specified candidate rejection policy.
        ff=fft(Z(f),N,0);gg=fft(Z(g),N,0);den=abs(ff)**2+abs(gg)**2
        if np.min(den)<=0 or (Q**2/den).mean()>float(limit):stats['float_screen']+=1;record(attempt,'reject_float_screen',started);continue
        # Exact reciprocal Gram bound on survivors.
        D=mul(bar(P(f),N),P(f),N)+mul(bar(P(g),N),P(g),N)
        if Q**2*inv(D,N)[0]>limit:stats['exact_dual']+=1;record(attempt,'reject_exact_dual',started);continue
        if C(f).gcd(m)!=C([1]):stats['invertibility']+=1;record(attempt,'reject_invertibility',started);continue
        try:F,G=solve(Z(f),Z(g),N)
        except ValueError as exc:
            reason='reject_solver_'+str(exc).replace(' ','_');stats[reason]+=1;record(attempt,reason,started);continue
        F,G=[int(F[i]) for i in range(N)],[int(G[i]) for i in range(N)]
        if max(map(abs,F+G))>127:stats['coefficient']+=1;record(attempt,'reject_coefficient',started);continue
        try:p=Prepared(f,g,F,G)
        except ValueError as exc:
            reason='reject_prepared_'+str(exc).replace(' ','_');stats[reason]+=1;record(attempt,reason,started);continue
        stats['accepted']+=1;record(attempt,'accepted',started);return p,dict(stats),(f,g,F,G)
    return None,dict(stats),None
