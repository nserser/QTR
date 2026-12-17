#ifndef QTR_VERIFIER_H
#define QTR_VERIFIER_H
#include <stddef.h>
#include <stdint.h>
/* Public keys, signatures, and framing follow the SQIsign suite contract.
 * Prepared objects are immutable; free using qtr_verify_free. */
void *qtr_verify_prepare(const uint8_t *pk,size_t pklen,const uint8_t *ap,size_t aplen);
void qtr_verify_free(void *prepared);
int qtr_verify_signature(const void *prepared,unsigned suite,const uint8_t *m,size_t mlen,const uint8_t *sig,size_t siglen);
/* Diagnostic only: performs every QTR public check, not auxiliary verification. */
int qtr_verify_recover_public(const void *prepared,unsigned suite,const uint8_t *m,size_t mlen,const uint8_t *sig,size_t siglen,uint8_t *recovered);
int qtr_verify_signature_cold(unsigned suite,const uint8_t *pk,size_t pklen,const uint8_t *ap,size_t aplen,const uint8_t *m,size_t mlen,const uint8_t *sig,size_t siglen);
/* Kernel diagnostics: caller supplies 500 wire bytes, 512 output coefficients. */
int qtr_verify_decode(const uint8_t *wire,int32_t *s);
int qtr_verify_decode_exact(const uint8_t *wire,int32_t *s);
/* 886 raw bytes; 512 output coefficients. */
int qtr_verify_mask(const uint8_t *raw,int32_t *out);
/* 512 residues; payload 231 (suite 51) or 256 (suite 52) bytes. */
int qtr_verify_target(unsigned suite,const int32_t *y,uint8_t *payload,int32_t *s1);
int qtr_verify_product(const void *prepared,const int32_t *s,int32_t *out);
#endif
