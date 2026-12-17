/* Research adapter: original upstream detached SQIsign API. */
#include <api.h>
#include <verification.h>
#include <string.h>
#include <stdint.h>
#include <stddef.h>
#define EXPORT __attribute__((visibility("default")))
_Static_assert(CRYPTO_BYTES==200 && CRYPTO_PUBLICKEYBYTES==83 && CRYPTO_SECRETKEYBYTES==270,"wrong SQIsign parameters");
EXPORT int qtr_aux_keygen(uint8_t *pk,uint8_t *sk) { return crypto_sign_keypair(pk,sk)==0; }
EXPORT int qtr_aux_sign(const uint8_t *sk,const uint8_t *m,size_t n,uint8_t *sig) { unsigned long long sl=0; return crypto_sign_signature(sig,&sl,m,n,sk)==0 && sl==CRYPTO_BYTES; }
EXPORT int qtr_aux_verify(const uint8_t *pk,const uint8_t *m,size_t n,const uint8_t *sig) { public_key_t parsed_pk = {0}; signature_t parsed_sig = {0};
    uint8_t cpk[CRYPTO_PUBLICKEYBYTES], csig[CRYPTO_BYTES];
    public_key_from_bytes(&parsed_pk,pk); public_key_to_bytes(cpk,&parsed_pk);
    signature_from_bytes(&parsed_sig,sig); signature_to_bytes(csig,&parsed_sig);
    if (memcmp(cpk,pk,sizeof cpk) || memcmp(csig,sig,sizeof csig)) return 0;
    return crypto_sign_verify(sig,CRYPTO_BYTES,m,n,pk)==0; }
