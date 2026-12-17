#ifndef QTR_SQI_ADAPTER_H
#define QTR_SQI_ADAPTER_H
#include <stddef.h>
#include <stdint.h>
/* All functions return 1 on success/acceptance, 0 otherwise.
 * Callers must supply exactly sized key/signature buffers. */
#define QTR_SQI_PK_BYTES 83
#define QTR_SQI_SK_BYTES 270
#define QTR_SQI_SIG_BYTES 200
int qtr_aux_keygen(uint8_t *pk,uint8_t *sk);
int qtr_aux_sign(const uint8_t *sk,const uint8_t *m,size_t n,uint8_t *sig);
int qtr_aux_verify(const uint8_t *pk,const uint8_t *m,size_t n,const uint8_t *sig);
#endif
