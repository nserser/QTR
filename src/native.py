"""Independent public recovery path: native NTT, codec and exhaustive radix decoder.
Uses same frozen profiles and certified codec weight table; no calls to reference verify.
"""
import ctypes as C
from pathlib import Path
from hashlib import shake_256
from time import perf_counter_ns
from qtr import weights, Q, N, K, T, B
I=C.c_int32*N; U=C.c_uint32*N
class Native:
    def __init__(self):
        self.lib=C.CDLL(str(Path(__file__).resolve().parents[1]/'build/libqtrref.so'))
        self.lib.qtr_ref_prepare.argtypes=[C.POINTER(C.c_int32),C.POINTER(C.c_uint32)]
        self.lib.qtr_ref_multiply.argtypes=[C.POINTER(C.c_uint32),C.POINTER(C.c_int32),C.POINTER(C.c_int32)]
        self.lib.qtr_ref_decode.argtypes=[C.c_void_p,C.POINTER(C.c_uint64),C.POINTER(C.c_int32)]
        self.lib.qtr_ref_recover.argtypes=[C.c_uint,C.c_int,C.POINTER(C.c_int32),C.c_void_p,C.c_size_t,C.POINTER(C.c_int32)]
        c=weights()[1];self.table=(C.c_uint64*len(c))(*c)
    def prepare(self,h):
        a=U();assert self.lib.qtr_ref_prepare(I(*h),a);return a
    def multiply(self,h,s,prepared=False):
        a=h if prepared else self.prepare(h);z=I();assert self.lib.qtr_ref_multiply(a,I(*s),z);return list(z)
    def decode(self,b):
        z=I()
        if len(b)!=500 or not self.lib.qtr_ref_decode(b,self.table,z):raise ValueError('native codec')
        return list(z)
    def recover(self,p,y):
        n=p.salt+200;buf=C.create_string_buffer(n);s=I()
        if not self.lib.qtr_ref_recover(p.radix,p.radius,I(*y),buf,n,s):raise ValueError('native recovery')
        return buf.raw[:p.salt],buf.raw[p.salt:],list(s)
    def verify(self,p,pk,ap,msg,sig,aux,stages=None):
        def mark(k,t):
            if stages is not None:stages[k]=perf_counter_ns()-t
        def f(*a):return b''.join(len(x).to_bytes(4,'big')+x for x in a)
        try:
            t0=perf_counter_ns()
            if len(pk)!=896 or len(ap)!=p.pk_len or len(sig)!=p.length or sig[0]!=p.header:return False
            z=int.from_bytes(pk,'big');h=[(z>>(14*(N-1-i)))&16383 for i in range(N)]
            if max(h)>=Q:return False
            t=sig[1:1+p.tag];v=sig[1+p.tag+500:];M=f(p.name,pk,ap,msg);X=f(M,v);mark('parse_context',t0)
            t0=perf_counter_ns();s2=self.decode(sig[1+p.tag:1+p.tag+500]);mark('codec',t0)
            t0=perf_counter_ns();w=int.from_bytes(shake_256(f(b'QTR-E01-H2',X,t)).digest(886),'big')
            if w>=T:return False
            w%=K;a=[]
            for _ in range(N):w,r=divmod(w,Q);a.append(r)
            mark('h2_mask',t0);t0=perf_counter_ns();prod=self.multiply(h,s2);y=[(x-z)%Q for x,z in zip(prod,a)];mark('multiply',t0)
            t0=perf_counter_ns();rho,u,s1=self.recover(p,y);mark('recover',t0);t0=perf_counter_ns()
            if shake_256(f(b'QTR-E01-H1',X,rho,u)).digest(p.tag)!=t:return False
            if max(map(abs,s1))>p.radius or max(map(abs,s1+s2))>2047 or sum(x*x for x in s1+s2)>9000000:return False
            if len(v)!=p.suffix or (p.aux<200 and any(u[p.aux:])):return False
            raw=(u+v)[:p.aux];mark('tag_norm_join',t0);t0=perf_counter_ns();ok=aux(ap,M,raw);mark('auxiliary',t0);return ok
        except (ValueError,OverflowError):return False
