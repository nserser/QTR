/* Exact-checked streaming codec acceleration.
 * Candidate arithmetic may be approximate; accepted blocks are always
 * validated against the full-precision affine interval. */
#ifndef QTR_CODEC_OPTIMIZED_H
#define QTR_CODEC_OPTIMIZED_H
#include "codec_info.h"

#define QTR_CODEC_CP 4032u
#define QTR_CODEC_CL (QTR_CODEC_CP/64u)

static unsigned qtr_codec_norm(const mp_limb_t *a, unsigned n) {
    while (n && !a[n-1]) --n;
    return n;
}

static unsigned qtr_codec_add_small(mp_limb_t *a, unsigned n, uint64_t v) {
    if (!n) { a[0] = v; return v != 0; }
    a[n] = mpn_add_1(a, a, n, v);
    return n + (a[n] != 0);
}

static unsigned qtr_codec_shift(mp_limb_t *a, unsigned n, unsigned limbs) {
    if (!n || !limbs) return n;
    memmove(a + limbs, a, n * sizeof(*a));
    memset(a, 0, limbs * sizeof(*a));
    return n + limbs;
}

static unsigned qtr_codec_div_u(mp_limb_t *out, mp_limb_t *z, unsigned n) {
    if (!n) return 0;
    mpn_divrem_1(out, 0, z, n, U);
    return qtr_codec_norm(out, n);
}

static unsigned qtr_codec_scale(mp_limb_t *out, const mp_limb_t *a,
                                unsigned n, uint64_t factor) {
    mp_limb_t z[QTR_CODEC_CL + 3];
    if (!n || !factor) return 0;
    z[n] = mpn_mul_1(z, a, n, factor);
    return qtr_codec_div_u(out, z, n + (z[n] != 0));
}

static unsigned qtr_codec_reverse(mp_limb_t *a, unsigned n, unsigned drop,
                                  uint64_t c, uint64_t f) {
    mp_limb_t z[QTR_CODEC_CL + 3];
    if (!c) return qtr_codec_scale(a, a, n, f);
    unsigned zn = 0;
    if (n) {
        z[n] = mpn_mul_1(z, a, n, f);
        zn = n + (z[n] != 0);
    }
    if (zn <= drop) {
        memset(z + zn, 0, (drop + 1 - zn) * sizeof(*z));
        zn = drop + 1;
    }
    z[drop] += c;
    return qtr_codec_div_u(a, z, zn);
}

/* Return 1 if the canonical 500-byte response is proven to exist, 0 if it
 * cannot exist, and -1 when the exact encoder must decide an ambiguous edge. */
static int qtr_codec_stream_encode(const int32_t *s, uint8_t *wire) {
    unsigned prefix[N+1], precision[N+1];
    prefix[0] = 0; precision[0] = QTR_CODEC_CL;
    for (unsigned i = 0; i < N; ++i) {
        if (s[i] < -2047 || s[i] > 2047) return 0;
        prefix[i+1] = prefix[i] + xinfo[s[i] + 2047];
        if (prefix[i+1] > 4000u * 256u) return 0;
        unsigned info = prefix[i+1] / 256;
        precision[i+1] = (QTR_CODEC_CP - info + 63) / 64;
        if (precision[i+1] < 1) precision[i+1] = 1;
    }

    mp_limb_t l[QTR_CODEC_CL+3] = {0}, w[QTR_CODEC_CL+3] = {0};
    unsigned ln = 0, wn = precision[N] + 1;
    w[precision[N]] = 1;
    for (unsigned i = N; i--;) {
        unsigned drop = precision[i] - precision[i+1];
        ln = qtr_codec_shift(l, ln, drop);
        wn = qtr_codec_shift(w, wn, drop);
        unsigned j = (unsigned)(s[i] + 2047);
        uint64_t c = cumulative[j], f = cumulative[j+1] - c;
        ln = qtr_codec_reverse(l, ln, precision[i], c, f);
        wn = qtr_codec_reverse(w, wn, precision[i], 0, f);
    }

    const __uint128_t cell = (__uint128_t)1 << (QTR_CODEC_CP - 4000);
    __uint128_t low = (ln ? l[0] : 0) |
                      ((__uint128_t)(ln > 1 ? l[1] : 0) << 64);
    __uint128_t rem = low & (cell - 1);
    if (!rem || rem + N > cell) return -1;
    __uint128_t need = 2 * cell - rem;
    if (wn <= 2) {
        __uint128_t width = (wn ? w[0] : 0) |
                           ((__uint128_t)(wn > 1 ? w[1] : 0) << 64);
        if (width < need) {
            if (need - width > 2 * N) return 0;
            return -1;
        }
    }

    mp_limb_t k[QTR_CODEC_CL+3] = {0};
    unsigned offset = (QTR_CODEC_CP - 4000) / 64;
    unsigned kn = ln > offset ? ln - offset : 0;
    if (kn) { mpn_rshift(k, l + offset, kn, 32); kn = qtr_codec_norm(k, kn); }
    kn = qtr_codec_add_small(k, kn, 1);
    if (kn > 63 || (kn == 63 && (k[62] >> 32))) return 0;
    for (unsigned i = 0; i < B; ++i) {
        unsigned bit = 8 * (B - 1 - i);
        wire[i] = (uint8_t)(k[bit/64] >> (bit%64));
    }
    return 1;
}

/* Fast direct-limb block candidate. Its output is speculative until the
 * caller proves exact membership in the corresponding affine interval. */
#define QTR_CODEC_DIRECT_LIMBS 24
static int qtr_codec_direct_candidate(const mpz_t a, const mpz_t d,
                                      int32_t *symbols, unsigned count,
                                      unsigned bits, unsigned guard) {
    mp_limb_t xb[2][QTR_CODEC_DIRECT_LIMBS+1] = {{0}};
    mp_limb_t yb[2][QTR_CODEC_DIRECT_LIMBS+1] = {{0}};
    unsigned an = mpz_size(a), dn = mpz_size(d), n = (count*bits+guard+63)/64;
    if (n < 2) n = 2;
    if (n > QTR_CODEC_DIRECT_LIMBS || !dn || an > dn) return 0;
    mp_limb_t *x = xb[0], *y = yb[0];
    const mp_limb_t *aa = mpz_limbs_read(a), *dd = mpz_limbs_read(d);
    if (dn >= n) {
        unsigned drop = dn - n;
        memcpy(y, dd + drop, n * sizeof(*y));
        if (an > drop) memcpy(x, aa + drop, (an-drop) * sizeof(*x));
    } else {
        unsigned pad = n - dn;
        memcpy(y + pad, dd, dn * sizeof(*y));
        if (an) memcpy(x + pad, aa, an * sizeof(*x));
    }

    unsigned at = 0;
    for (unsigned i = 0; i < count; ++i) {
        double av = (double)x[n-1] + 0x1p-64 * (double)x[n-2];
        double dv = (double)y[n-1] + 0x1p-64 * (double)y[n-2];
        double q = av / dv * (double)U;
        if (!(q >= 0.0 && q < (double)U)) return 0;
        unsigned j = sym((unsigned long)q);
        symbols[i] = (int32_t)j - 2047;

        at ^= 1;
        mp_limb_t *xx = xb[at], *yy = yb[at];
        xx[n] = mpn_mul_1(xx, x, n, U);
        mp_limb_t borrow = mpn_submul_1(xx, y, n, cumulative[j]);
        if (xx[n] < borrow) return 0;
        xx[n] -= borrow;
        yy[n] = mpn_mul_1(yy, y, n, cumulative[j+1]-cumulative[j]);
        if (mpn_cmp(xx, yy, n+1) >= 0) return 0;

        unsigned drop = yy[n] != 0;
        unsigned want = ((count-i-1)*bits+guard+63)/64;
        if (want < 2) want = 2;
        if (want < n) { drop += n-want; n = want; }
        x = xx + drop; y = yy + drop;
    }
    return 1;
}

static int qtr_codec_exact_symbol(mpz_t a, mpz_t d, int32_t *symbol) {
    mpz_mul_ui(a, a, U);
    mpz_t q;
    mpz_init(q);
    mpz_fdiv_q(q, a, d);
    if (!mpz_fits_ulong_p(q) || mpz_get_ui(q) >= U) { mpz_clear(q); return 0; }
    unsigned j = sym(mpz_get_ui(q));
    mpz_submul_ui(a, d, cumulative[j]);
    mpz_mul_ui(d, d, cumulative[j+1]-cumulative[j]);
    *symbol = (int32_t)j - 2047;
    mpz_clear(q);
    return 1;
}

static int qtr_codec_decode_block(mpz_t a, mpz_t d, int32_t *out,
                                  unsigned count, unsigned bits, unsigned guard) {
    int32_t candidate[128];
    if (count <= 128 && qtr_codec_direct_candidate(a, d, candidate, count, bits, guard)) {
        mpz_t l, p, ub, r, next;
        mpz_inits(l, p, ub, r, next, NULL);
        mpz_set_ui(l, 0); mpz_set_ui(p, 1); mpz_ui_pow_ui(ub, U, count);
        for (unsigned i = 0; i < count; ++i) {
            unsigned j = (unsigned)(candidate[i] + 2047);
            mpz_mul_ui(l, l, U);
            mpz_addmul_ui(l, p, cumulative[j]);
            mpz_mul_ui(p, p, cumulative[j+1]-cumulative[j]);
        }
        mpz_mul(r, a, ub); mpz_submul(r, d, l);
        mpz_mul(next, d, p);
        int exact_member = mpz_sgn(r) >= 0 && mpz_cmp(r, next) < 0;
        if (exact_member) {
            mpz_set(a, r); mpz_set(d, next);
            memcpy(out, candidate, count*sizeof(*out));
            mpz_clears(l, p, ub, r, next, NULL);
            return 1;
        }
        mpz_clears(l, p, ub, r, next, NULL);
    }
    if (count > 1) {
        unsigned half = count / 2;
        return qtr_codec_decode_block(a, d, out, half, bits, guard) &&
               qtr_codec_decode_block(a, d, out+half, count-half, bits, guard);
    }
    return qtr_codec_exact_symbol(a, d, out);
}

static int qtr_codec_stream_decode(const uint8_t *wire, int32_t *s) {
    mpz_t a, d, D, tmp;
    mpz_inits(a, d, D, tmp, NULL);
    mpz_import(a, B, 1, 1, 1, 0, wire);
    mpz_mul_2exp(a, a, 1); mpz_add_ui(a, a, 1);
    mpz_set_ui(d, 1); mpz_mul_2exp(d, d, 4001);
    int ok = 1;
    for (unsigned i = 0; i < N; i += 128)
        if (!qtr_codec_decode_block(a, d, s+i, 128, 10, 128)) { ok = 0; break; }
    if (ok) {
        mpz_ui_pow_ui(D, U, N); mpz_mul_ui(tmp, D, 3);
        ok = mpz_cmp(a, D) >= 0 && mpz_cmp(a, tmp) < 0;
        mpz_sub(tmp, d, D); ok = ok && mpz_cmp(a, tmp) <= 0;
    }
    mpz_clears(a, d, D, tmp, NULL);
    return ok;
}

#endif
