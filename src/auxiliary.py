import ctypes as C
from pathlib import Path
class SQIsign:
    """Official NIST Round-3 Broadwell build, shared by QTR and baselines."""
    pk_len=83; sk_len=270; sig_len=200
    def __init__(self,path=None):
        self.lib=C.CDLL(str(path or Path(__file__).resolve().parents[1]/'build/libqtraux.so'))
        for name,args in [('keygen',[C.c_void_p,C.c_void_p]),('sign',[C.c_void_p,C.c_void_p,C.c_size_t,C.c_void_p]),('verify',[C.c_void_p,C.c_void_p,C.c_size_t,C.c_void_p])]:
            f=getattr(self.lib,'qtr_aux_'+name);f.argtypes=args;f.restype=C.c_int
    def keygen(self):
        pk=C.create_string_buffer(self.pk_len);sk=C.create_string_buffer(self.sk_len)
        if not self.lib.qtr_aux_keygen(pk,sk):raise RuntimeError('SQIsign keygen')
        return pk.raw,sk.raw
    def sign(self,sk,m):
        if len(sk)!=self.sk_len:raise ValueError('component key')
        sig=C.create_string_buffer(self.sig_len)
        if not self.lib.qtr_aux_sign(sk,m,len(m),sig):raise RuntimeError('SQIsign sign')
        return sig.raw
    def verify(self,pk,m,sig):
        if len(pk)!=self.pk_len or len(sig)!=self.sig_len:return False
        return bool(self.lib.qtr_aux_verify(pk,m,len(m),sig))
