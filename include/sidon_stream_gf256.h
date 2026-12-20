/*
 * sidon_stream_gf256.h — v1.2.0
 * ============================================================================
 * Zero-Feedback Sparse Convolutional Streaming Codec over GF(256) (poly 0x11D)
 * Flat static memory layout (zero malloc / free), strict C11 (-Wall -Wextra -Werror).
 *
 * Copyright (c) 2026 CoSocial SpA (https://cosocial.cl)
 * SPDX-License-Identifier: AGPL-3.0-or-later OR LicenseRef-CoSocial-Commercial
 *
 * Dual-Licensed:
 *   - Open Source: GNU Affero General Public License v3.0 or later (AGPL-3.0-or-later).
 *   - Commercial:  Proprietary commercial license available for closed-source products.
 *                  See COMMERCIAL_LICENSE.md for licensing inquiries.
 *
 * Changes v1.1.1 -> v1.2.0:
 *   1. Out-of-order UDP safety fix:
 *        - sidon_dec_extract_singletons() now normalizes non-unit singleton
 *          coefficients via sidon_gf_inv() before storing recovered payloads.
 *        - Eliminating a row's pivot variable in sidon_dec_feed_source() or
 *          singleton cascade now re-inserts the reduced row via strict RREF
 *          insertion (sidon_dec_insert_row), preserving unique pivots and
 *          bit-exactness under arbitrary packet reordering (tested at 55-75% OOO).
 *   2. Optional compile-time overrides for SIDON_WIN_CAP (default 32u) and
 *      SIDON_MAX_BASIS (default 16u) for high-jitter UDP wrappers, while keeping
 *      default static footprint identical to v1.1.1 (0 bytes growth).
 *
 * Changes v1.1.0 -> v1.1.1:
 *   1. Added stochastic-optimal R=3/4 profile sidon_profile_r34_d24_stoch():
 *        lags {0, 3, 4, 5, 10, 17}, coeffs {1, 2, 3, 5, 7, 11}, D_ch = 24.
 *   2. Added native R=4/5 profile sidon_profile_r45_d24():
 *        lags {0, 1, 2, 3, 7, 9, 12, 18}, coeffs {1, 2, 3, 5, 7, 11, 13, 17}, D_ch = 24.
 */

#ifndef SIDON_STREAM_GF256_H
#define SIDON_STREAM_GF256_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

#define SIDON_STREAM_VERSION_MAJOR 1u
#define SIDON_STREAM_VERSION_MINOR 2u
#define SIDON_STREAM_VERSION_PATCH 0u

#ifndef SIDON_MAX_PAYLOAD_BYTES
#define SIDON_MAX_PAYLOAD_BYTES 256u
#endif

#ifndef SIDON_WIN_CAP
#define SIDON_WIN_CAP    32u
#endif

#define SIDON_WIN_MASK   (SIDON_WIN_CAP - 1u)

#ifndef SIDON_MAX_BASIS
#define SIDON_MAX_BASIS  16u
#endif

#define SIDON_MAX_TAPS   8u

#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 201112L)
_Static_assert((SIDON_WIN_CAP & (SIDON_WIN_CAP - 1u)) == 0u,
               "SIDON_WIN_CAP must be a power of 2");
_Static_assert(SIDON_WIN_CAP >= 32u,
               "SIDON_WIN_CAP must be >= 32 for L_max <= 18");
_Static_assert(SIDON_MAX_BASIS >= 16u,
               "SIDON_MAX_BASIS must be >= 16 to cover proven bound W*+1 <= 16");
_Static_assert(SIDON_MAX_TAPS >= 8u,
               "SIDON_MAX_TAPS must be >= 8 for R=4/5 8-tap profile");
#endif

typedef enum {
    SIDON_FRAMING_PIGGYBACK = 0u, /* 1 vector packet/slot carrying (u_f, p_f) */
    SIDON_FRAMING_1PKT_SLOT = 1u  /* K source slots + 1 parity slot per frame */
} sidon_framing_t;

/* GF(256) lookup tables for primitive polynomial x^8 + x^4 + x^3 + x^2 + 1 (0x11D) */
static const uint8_t SIDON_GF_EXP[512] = {
    0x01u, 0x02u, 0x04u, 0x08u, 0x10u, 0x20u, 0x40u, 0x80u, 0x1Du, 0x3Au, 0x74u, 0xE8u, 0xCDu, 0x87u, 0x13u, 0x26u,
    0x4Cu, 0x98u, 0x2Du, 0x5Au, 0xB4u, 0x75u, 0xEAu, 0xC9u, 0x8Fu, 0x03u, 0x06u, 0x0Cu, 0x18u, 0x30u, 0x60u, 0xC0u,
    0x9Du, 0x27u, 0x4Eu, 0x9Cu, 0x25u, 0x4Au, 0x94u, 0x35u, 0x6Au, 0xD4u, 0xB5u, 0x77u, 0xEEu, 0xC1u, 0x9Fu, 0x23u,
    0x46u, 0x8Cu, 0x05u, 0x0Au, 0x14u, 0x28u, 0x50u, 0xA0u, 0x5Du, 0xBAu, 0x69u, 0xD2u, 0xB9u, 0x6Fu, 0xDEu, 0xA1u,
    0x5Fu, 0xBEu, 0x61u, 0xC2u, 0x99u, 0x2Fu, 0x5Eu, 0xBCu, 0x65u, 0xCAu, 0x89u, 0x0Fu, 0x1Eu, 0x3Cu, 0x78u, 0xF0u,
    0xFDu, 0xE7u, 0xD3u, 0xBBu, 0x6Bu, 0xD6u, 0xB1u, 0x7Fu, 0xFEu, 0xE1u, 0xDFu, 0xA3u, 0x5Bu, 0xB6u, 0x71u, 0xE2u,
    0xD9u, 0xAFu, 0x43u, 0x86u, 0x11u, 0x22u, 0x44u, 0x88u, 0x0Du, 0x1Au, 0x34u, 0x68u, 0xD0u, 0xBDu, 0x67u, 0xCEu,
    0x81u, 0x1Fu, 0x3Eu, 0x7Cu, 0xF8u, 0xEDu, 0xC7u, 0x93u, 0x3Bu, 0x76u, 0xECu, 0xC5u, 0x97u, 0x33u, 0x66u, 0xCCu,
    0x85u, 0x17u, 0x2Eu, 0x5Cu, 0xB8u, 0x6Du, 0xDAu, 0xA9u, 0x4Fu, 0x9Eu, 0x21u, 0x42u, 0x84u, 0x15u, 0x2Au, 0x54u,
    0xA8u, 0x4Du, 0x9Au, 0x29u, 0x52u, 0xA4u, 0x55u, 0xAAu, 0x49u, 0x92u, 0x39u, 0x72u, 0xE4u, 0xD5u, 0xB7u, 0x73u,
    0xE6u, 0xD1u, 0xBFu, 0x63u, 0xC6u, 0x91u, 0x3Fu, 0x7Eu, 0xFCu, 0xE5u, 0xD7u, 0xB3u, 0x7Bu, 0xF6u, 0xF1u, 0xFFu,
    0xE3u, 0xDBu, 0xABu, 0x4Bu, 0x96u, 0x31u, 0x62u, 0xC4u, 0x95u, 0x37u, 0x6Eu, 0xDCu, 0xA5u, 0x57u, 0xAEu, 0x41u,
    0x82u, 0x19u, 0x32u, 0x64u, 0xC8u, 0x8Du, 0x07u, 0x0Eu, 0x1Cu, 0x38u, 0x70u, 0xE0u, 0xDDu, 0xA7u, 0x53u, 0xA6u,
    0x51u, 0xA2u, 0x59u, 0xB2u, 0x79u, 0xF2u, 0xF9u, 0xEFu, 0xC3u, 0x9Bu, 0x2Bu, 0x56u, 0xACu, 0x45u, 0x8Au, 0x09u,
    0x12u, 0x24u, 0x48u, 0x90u, 0x3Du, 0x7Au, 0xF4u, 0xF5u, 0xF7u, 0xF3u, 0xFBu, 0xEBu, 0xCBu, 0x8Bu, 0x0Bu, 0x16u,
    0x2Cu, 0x58u, 0xB0u, 0x7Du, 0xFAu, 0xE9u, 0xCFu, 0x83u, 0x1Bu, 0x36u, 0x6Cu, 0xD8u, 0xADu, 0x47u, 0x8Eu, 0x01u,
    0x02u, 0x04u, 0x08u, 0x10u, 0x20u, 0x40u, 0x80u, 0x1Du, 0x3Au, 0x74u, 0xE8u, 0xCDu, 0x87u, 0x13u, 0x26u, 0x4Cu,
    0x98u, 0x2Du, 0x5Au, 0xB4u, 0x75u, 0xEAu, 0xC9u, 0x8Fu, 0x03u, 0x06u, 0x0Cu, 0x18u, 0x30u, 0x60u, 0xC0u, 0x9Du,
    0x27u, 0x4Eu, 0x9Cu, 0x25u, 0x4Au, 0x94u, 0x35u, 0x6Au, 0xD4u, 0xB5u, 0x77u, 0xEEu, 0xC1u, 0x9Fu, 0x23u, 0x46u,
    0x8Cu, 0x05u, 0x0Au, 0x14u, 0x28u, 0x50u, 0xA0u, 0x5Du, 0xBAu, 0x69u, 0xD2u, 0xB9u, 0x6Fu, 0xDEu, 0xA1u, 0x5Fu,
    0xBEu, 0x61u, 0xC2u, 0x99u, 0x2Fu, 0x5Eu, 0xBCu, 0x65u, 0xCAu, 0x89u, 0x0Fu, 0x1Eu, 0x3Cu, 0x78u, 0xF0u, 0xFDu,
    0xE7u, 0xD3u, 0xBBu, 0x6Bu, 0xD6u, 0xB1u, 0x7Fu, 0xFEu, 0xE1u, 0xDFu, 0xA3u, 0x5Bu, 0xB6u, 0x71u, 0xE2u, 0xD9u,
    0xAFu, 0x43u, 0x86u, 0x11u, 0x22u, 0x44u, 0x88u, 0x0Du, 0x1Au, 0x34u, 0x68u, 0xD0u, 0xBDu, 0x67u, 0xCEu, 0x81u,
    0x1Fu, 0x3Eu, 0x7Cu, 0xF8u, 0xEDu, 0xC7u, 0x93u, 0x3Bu, 0x76u, 0xECu, 0xC5u, 0x97u, 0x33u, 0x66u, 0xCCu, 0x85u,
    0x17u, 0x2Eu, 0x5Cu, 0xB8u, 0x6Du, 0xDAu, 0xA9u, 0x4Fu, 0x9Eu, 0x21u, 0x42u, 0x84u, 0x15u, 0x2Au, 0x54u, 0xA8u,
    0x4Du, 0x9Au, 0x29u, 0x52u, 0xA4u, 0x55u, 0xAAu, 0x49u, 0x92u, 0x39u, 0x72u, 0xE4u, 0xD5u, 0xB7u, 0x73u, 0xE6u,
    0xD1u, 0xBFu, 0x63u, 0xC6u, 0x91u, 0x3Fu, 0x7Eu, 0xFCu, 0xE5u, 0xD7u, 0xB3u, 0x7Bu, 0xF6u, 0xF1u, 0xFFu, 0xE3u,
    0xDBu, 0xABu, 0x4Bu, 0x96u, 0x31u, 0x62u, 0xC4u, 0x95u, 0x37u, 0x6Eu, 0xDCu, 0xA5u, 0x57u, 0xAEu, 0x41u, 0x82u,
    0x19u, 0x32u, 0x64u, 0xC8u, 0x8Du, 0x07u, 0x0Eu, 0x1Cu, 0x38u, 0x70u, 0xE0u, 0xDDu, 0xA7u, 0x53u, 0xA6u, 0x51u,
    0xA2u, 0x59u, 0xB2u, 0x79u, 0xF2u, 0xF9u, 0xEFu, 0xC3u, 0x9Bu, 0x2Bu, 0x56u, 0xACu, 0x45u, 0x8Au, 0x09u, 0x12u,
    0x24u, 0x48u, 0x90u, 0x3Du, 0x7Au, 0xF4u, 0xF5u, 0xF7u, 0xF3u, 0xFBu, 0xEBu, 0xCBu, 0x8Bu, 0x0Bu, 0x16u, 0x2Cu,
    0x58u, 0xB0u, 0x7Du, 0xFAu, 0xE9u, 0xCFu, 0x83u, 0x1Bu, 0x36u, 0x6Cu, 0xD8u, 0xADu, 0x47u, 0x8Eu, 0x01u, 0x02u
};

static const uint8_t SIDON_GF_LOG[256] = {
    0x00u, 0x00u, 0x01u, 0x19u, 0x02u, 0x32u, 0x1Au, 0xC6u, 0x03u, 0xDFu, 0x33u, 0xEEu, 0x1Bu, 0x68u, 0xC7u, 0x4Bu,
    0x04u, 0x64u, 0xE0u, 0x0Eu, 0x34u, 0x8Du, 0xEFu, 0x81u, 0x1Cu, 0xC1u, 0x69u, 0xF8u, 0xC8u, 0x08u, 0x4Cu, 0x71u,
    0x05u, 0x8Au, 0x65u, 0x2Fu, 0xE1u, 0x24u, 0x0Fu, 0x21u, 0x35u, 0x93u, 0x8Eu, 0xDAu, 0xF0u, 0x12u, 0x82u, 0x45u,
    0x1Du, 0xB5u, 0xC2u, 0x7Du, 0x6Au, 0x27u, 0xF9u, 0xB9u, 0xC9u, 0x9Au, 0x09u, 0x78u, 0x4Du, 0xE4u, 0x72u, 0xA6u,
    0x06u, 0xBFu, 0x8Bu, 0x62u, 0x66u, 0xDDu, 0x30u, 0xFDu, 0xE2u, 0x98u, 0x25u, 0xB3u, 0x10u, 0x91u, 0x22u, 0x88u,
    0x36u, 0xD0u, 0x94u, 0xCEu, 0x8Fu, 0x96u, 0xDBu, 0xBDu, 0xF1u, 0xD2u, 0x13u, 0x5Cu, 0x83u, 0x38u, 0x46u, 0x40u,
    0x1Eu, 0x42u, 0xB6u, 0xA3u, 0xC3u, 0x48u, 0x7Eu, 0x6Eu, 0x6Bu, 0x3Au, 0x28u, 0x54u, 0xFAu, 0x85u, 0xBAu, 0x3Du,
    0xCAu, 0x5Eu, 0x9Bu, 0x9Fu, 0x0Au, 0x15u, 0x79u, 0x2Bu, 0x4Eu, 0xD4u, 0xE5u, 0xACu, 0x73u, 0xF3u, 0xA7u, 0x57u,
    0x07u, 0x70u, 0xC0u, 0xF7u, 0x8Cu, 0x80u, 0x63u, 0x0Du, 0x67u, 0x4Au, 0xDEu, 0xEDu, 0x31u, 0xC5u, 0xFEu, 0x18u,
    0xE3u, 0xA5u, 0x99u, 0x77u, 0x26u, 0xB8u, 0xB4u, 0x7Cu, 0x11u, 0x44u, 0x92u, 0xD9u, 0x23u, 0x20u, 0x89u, 0x2Eu,
    0x37u, 0x3Fu, 0xD1u, 0x5Bu, 0x95u, 0xBCu, 0xCFu, 0xCDu, 0x90u, 0x87u, 0x97u, 0xB2u, 0xDCu, 0xFCu, 0xBEu, 0x61u,
    0xF2u, 0x56u, 0xD3u, 0xABu, 0x14u, 0x2Au, 0x5Du, 0x9Eu, 0x84u, 0x3Cu, 0x39u, 0x53u, 0x47u, 0x6Du, 0x41u, 0xA2u,
    0x1Fu, 0x2Du, 0x43u, 0xD8u, 0xB7u, 0x7Bu, 0xA4u, 0x76u, 0xC4u, 0x17u, 0x49u, 0xECu, 0x7Fu, 0x0Cu, 0x6Fu, 0xF6u,
    0x6Cu, 0xA1u, 0x3Bu, 0x52u, 0x29u, 0x9Du, 0x55u, 0xAAu, 0xFBu, 0x60u, 0x86u, 0xB1u, 0xBBu, 0xCCu, 0x3Eu, 0x5Au,
    0xCBu, 0x59u, 0x5Fu, 0xB0u, 0x9Cu, 0xA9u, 0xA0u, 0x51u, 0x0Bu, 0xF5u, 0x16u, 0xEBu, 0x7Au, 0x75u, 0x2Cu, 0xD7u,
    0x4Fu, 0xAEu, 0xD5u, 0xE9u, 0xE6u, 0xE7u, 0xADu, 0xE8u, 0x74u, 0xD6u, 0xF4u, 0xEAu, 0xA8u, 0x50u, 0x58u, 0xAFu
};

static inline uint8_t sidon_gf_mul(uint8_t a, uint8_t b) {
    if (a == 0u || b == 0u) return 0u;
    return SIDON_GF_EXP[(unsigned)SIDON_GF_LOG[a] + (unsigned)SIDON_GF_LOG[b]];
}

static inline uint8_t sidon_gf_inv(uint8_t a) {
    if (a == 0u) return 0u;
    return SIDON_GF_EXP[255u - (unsigned)SIDON_GF_LOG[a]];
}

static inline void sidon_gf_addmul_buf(uint8_t *dst, const uint8_t *src, uint8_t c, size_t len) {
    if (c == 0u || len == 0u) return;
    if (c == 1u) {
        for (size_t i = 0u; i < len; ++i) dst[i] ^= src[i];
        return;
    }
    const unsigned lc = (unsigned)SIDON_GF_LOG[c];
    for (size_t i = 0u; i < len; ++i) {
        const uint8_t s = src[i];
        if (s != 0u) dst[i] ^= SIDON_GF_EXP[(unsigned)SIDON_GF_LOG[s] + lc];
    }
}

static inline void sidon_gf_scale_buf(uint8_t *dst, uint8_t c, size_t len) {
    if (c == 1u || len == 0u) return;
    if (c == 0u) { memset(dst, 0, len); return; }
    const unsigned lc = (unsigned)SIDON_GF_LOG[c];
    for (size_t i = 0u; i < len; ++i) {
        const uint8_t d = dst[i];
        if (d != 0u) dst[i] = SIDON_GF_EXP[(unsigned)SIDON_GF_LOG[d] + lc];
    }
}

typedef struct {
    uint8_t lag;
    uint8_t coeff;
} sidon_tap_t;

typedef struct {
    uint8_t src_per_frame;       /* K source packets per frame (1, 3, or 4) */
    uint8_t n_taps;              /* Number of parity taps (<= SIDON_MAX_TAPS) */
    uint8_t w_dec;               /* Proven zero-loss pruning window W* = L_max - K + 1 */
    uint8_t framing_mode;        /* sidon_framing_t: 0=piggyback, 1=1-pkt-per-slot */
    uint8_t deadline_src_frames; /* Deadline in source-frame units */
    uint8_t deadline_ch_slots;   /* Exact 1-pkt-per-slot channel deadline */
    sidon_tap_t taps[SIDON_MAX_TAPS];
} sidon_profile_t;

/* Compute exact minimum zero-loss pruning window W* = max(0, L_max - K + 1) */
static inline uint8_t sidon_profile_min_w_dec(const sidon_profile_t *p) {
    if (!p || p->n_taps == 0u || p->src_per_frame == 0u) return 0u;
    uint8_t l_max = 0u;
    for (uint8_t i = 0u; i < p->n_taps; ++i) {
        if (p->taps[i].lag > l_max) l_max = p->taps[i].lag;
    }
    const unsigned k = (unsigned)p->src_per_frame;
    if ((unsigned)l_max + 1u <= k) return 0u;
    return (uint8_t)((unsigned)l_max + 1u - k);
}

/* Proven upper bound on simultaneous active RREF rows: W* + 1 (always <= SIDON_MAX_BASIS) */
static inline uint8_t sidon_profile_basis_upper_bound(const sidon_profile_t *p) {
    return (uint8_t)(sidon_profile_min_w_dec(p) + 1u);
}

/* Exact max 1-packet-per-slot channel delay for any tap in profile */
static inline uint8_t sidon_profile_max_1pkt_delay(const sidon_profile_t *p) {
    if (!p || p->n_taps == 0u || p->src_per_frame == 0u) return 0u;
    const unsigned k = (unsigned)p->src_per_frame;
    const unsigned f_ref = 100u;
    const unsigned par_ch = (k + 1u) * f_ref + k;
    const unsigned last_si = k * f_ref + (k - 1u);
    unsigned max_d = 0u;
    for (uint8_t i = 0u; i < p->n_taps; ++i) {
        const unsigned si = last_si - (unsigned)p->taps[i].lag;
        const unsigned src_ch = (k + 1u) * (si / k) + (si % k);
        const unsigned d = par_ch - src_ch;
        if (d > max_d) max_d = d;
    }
    return (uint8_t)max_d;
}

/* Profile 1: R=1/2 Sidon {1,3,8}
 * - Piggybacked vector framing: D = 8 frames; separated 1-pkt/slot: max delay = 17.
 * - Proven zero-loss pruning: w_dec = 8; basis bound W* + 1 = 9 <= 16.
 */
static inline sidon_profile_t sidon_profile_r12_d8(void) {
    sidon_profile_t p;
    memset(&p, 0, sizeof(p));
    p.src_per_frame       = 1u;
    p.n_taps              = 3u;
    p.w_dec               = 8u;
    p.framing_mode        = (uint8_t)SIDON_FRAMING_PIGGYBACK;
    p.deadline_src_frames = 8u;
    p.deadline_ch_slots   = 17u;
    p.taps[0] = (sidon_tap_t){1u, 1u};
    p.taps[1] = (sidon_tap_t){3u, 2u};
    p.taps[2] = (sidon_tap_t){8u, 3u};
    return p;
}

/* Profile 2: R=1/2 strict 1-pkt/slot D_ch=8 ({0,1,2}, channel delays {1,3,5} <= 8)
 * - Proven zero-loss pruning: w_dec = 2; basis bound W* + 1 = 3 <= 16.
 */
static inline sidon_profile_t sidon_profile_r12_d8_1pkt(void) {
    sidon_profile_t p;
    memset(&p, 0, sizeof(p));
    p.src_per_frame       = 1u;
    p.n_taps              = 3u;
    p.w_dec               = 2u;
    p.framing_mode        = (uint8_t)SIDON_FRAMING_1PKT_SLOT;
    p.deadline_src_frames = 4u;
    p.deadline_ch_slots   = 8u;
    p.taps[0] = (sidon_tap_t){0u, 1u};
    p.taps[1] = (sidon_tap_t){1u, 2u};
    p.taps[2] = (sidon_tap_t){2u, 3u};
    return p;
}

/* Profile 3: R=3/4 deterministic-burst B_max=6 {0,4,8,10,12,17}, 1-pkt/slot D_ch=24
 * - Channel delays {1,6,11,14,17,23} <= 24 (triple invariant g >= 3).
 * - Proven zero-loss pruning: w_dec = 15; basis bound W* + 1 = 16 <= 16.
 */
static inline sidon_profile_t sidon_profile_r34_d24(void) {
    sidon_profile_t p;
    memset(&p, 0, sizeof(p));
    p.src_per_frame       = 3u;
    p.n_taps              = 6u;
    p.w_dec               = 15u;
    p.framing_mode        = (uint8_t)SIDON_FRAMING_1PKT_SLOT;
    p.deadline_src_frames = 6u;
    p.deadline_ch_slots   = 24u;
    p.taps[0] = (sidon_tap_t){0u,  1u};
    p.taps[1] = (sidon_tap_t){4u,  2u};
    p.taps[2] = (sidon_tap_t){8u,  3u};
    p.taps[3] = (sidon_tap_t){10u, 5u};
    p.taps[4] = (sidon_tap_t){12u, 7u};
    p.taps[5] = (sidon_tap_t){17u, 11u};
    return p;
}

/* Profile 4: R=3/4 stochastic-optimal {0,3,4,5,10,17}, 1-pkt/slot D_ch=24
 * - Early cluster {0,3,4,5} + staggered anchors {10,17}; degree 2 mod 3, jumps {1,2,4}.
 * - Channel delays {1,5,6,7,14,23} <= 24.
 * - Proven zero-loss pruning: w_dec = 15; basis bound W* + 1 = 16 <= 16.
 */
static inline sidon_profile_t sidon_profile_r34_d24_stoch(void) {
    sidon_profile_t p;
    memset(&p, 0, sizeof(p));
    p.src_per_frame       = 3u;
    p.n_taps              = 6u;
    p.w_dec               = 15u;
    p.framing_mode        = (uint8_t)SIDON_FRAMING_1PKT_SLOT;
    p.deadline_src_frames = 6u;
    p.deadline_ch_slots   = 24u;
    p.taps[0] = (sidon_tap_t){0u,  1u};
    p.taps[1] = (sidon_tap_t){3u,  2u};
    p.taps[2] = (sidon_tap_t){4u,  3u};
    p.taps[3] = (sidon_tap_t){5u,  5u};
    p.taps[4] = (sidon_tap_t){10u, 7u};
    p.taps[5] = (sidon_tap_t){17u, 11u};
    return p;
}

/* Profile 5: R=4/5 native {0,1,2,3,7,9,12,18}, 1-pkt/slot D_ch=24
 * - Full early frame {0,1,2,3} + staggered anchors {7,9,12,18}; degree 2 mod 4, jumps {1,2,3,4}.
 * - Channel delays {1,2,3,4,9,12,16,23} <= 24.
 * - Proven zero-loss pruning: w_dec = 18 - 4 + 1 = 15; basis bound W* + 1 = 16 <= 16.
 */
static inline sidon_profile_t sidon_profile_r45_d24(void) {
    sidon_profile_t p;
    memset(&p, 0, sizeof(p));
    p.src_per_frame       = 4u;
    p.n_taps              = 8u;
    p.w_dec               = 15u;
    p.framing_mode        = (uint8_t)SIDON_FRAMING_1PKT_SLOT;
    p.deadline_src_frames = 5u;
    p.deadline_ch_slots   = 24u;
    p.taps[0] = (sidon_tap_t){0u,  1u};
    p.taps[1] = (sidon_tap_t){1u,  2u};
    p.taps[2] = (sidon_tap_t){2u,  3u};
    p.taps[3] = (sidon_tap_t){3u,  5u};
    p.taps[4] = (sidon_tap_t){7u,  7u};
    p.taps[5] = (sidon_tap_t){9u,  11u};
    p.taps[6] = (sidon_tap_t){12u, 13u};
    p.taps[7] = (sidon_tap_t){18u, 17u};
    return p;
}

/* Validate profile parameters against static capacity limits (returns 0 on success) */
static inline int sidon_profile_validate(const sidon_profile_t *p) {
    if (!p || p->src_per_frame == 0u || p->n_taps == 0u || p->n_taps > SIDON_MAX_TAPS) return -1;
    uint8_t l_max = 0u;
    for (uint8_t i = 0u; i < p->n_taps; ++i) {
        if (p->taps[i].coeff == 0u) return -2;
        if (p->taps[i].lag > l_max) l_max = p->taps[i].lag;
    }
    if ((unsigned)l_max >= SIDON_WIN_CAP) return -3;
    if ((unsigned)p->w_dec + 1u > SIDON_MAX_BASIS) return -4;
    if ((unsigned)p->w_dec < (unsigned)sidon_profile_min_w_dec(p)) return -5;
    return 0;
}

/* ============================================================================
 * Encoder (flat ring buffer, zero heap allocation)
 * ============================================================================ */
typedef struct {
    sidon_profile_t profile;
    size_t          payload_len;
    uint8_t         valid[SIDON_WIN_CAP];
    uint64_t        seq[SIDON_WIN_CAP];
    uint8_t         buf[SIDON_WIN_CAP][SIDON_MAX_PAYLOAD_BYTES];
} sidon_enc_t;

static inline int sidon_enc_init(sidon_enc_t *enc, sidon_profile_t profile, size_t payload_len) {
    if (!enc || payload_len == 0u || payload_len > SIDON_MAX_PAYLOAD_BYTES) return -1;
    if (sidon_profile_validate(&profile) != 0) return -2;
    memset(enc, 0, sizeof(*enc));
    enc->profile     = profile;
    enc->payload_len = payload_len;
    return 0;
}

static inline int sidon_enc_push_source(sidon_enc_t *enc, uint64_t src_seq, const uint8_t *payload) {
    if (!enc || !payload) return -1;
    const size_t slot = (size_t)(src_seq & SIDON_WIN_MASK);
    enc->valid[slot]  = 1u;
    enc->seq[slot]    = src_seq;
    memcpy(enc->buf[slot], payload, enc->payload_len);
    return 0;
}

static inline int sidon_enc_make_parity(const sidon_enc_t *enc, uint64_t frame_idx, uint8_t *out_parity) {
    if (!enc || !out_parity) return -1;
    memset(out_parity, 0, enc->payload_len);
    const uint64_t k = (uint64_t)enc->profile.src_per_frame;
    const uint64_t last_si = frame_idx * k + (k - 1u);
    for (uint8_t i = 0u; i < enc->profile.n_taps; ++i) {
        const uint64_t lag = (uint64_t)enc->profile.taps[i].lag;
        if (last_si < lag) continue;
        const uint64_t si   = last_si - lag;
        const size_t   slot = (size_t)(si & SIDON_WIN_MASK);
        if (!enc->valid[slot] || enc->seq[slot] != si) return -2;
        sidon_gf_addmul_buf(out_parity, enc->buf[slot], enc->profile.taps[i].coeff, enc->payload_len);
    }
    return 0;
}

/* ============================================================================
 * Online Sparse RREF Decoder (flat static memory, zero heap allocation)
 * ============================================================================ */
typedef struct {
    uint8_t  active;
    uint8_t  nnz;
    uint64_t pivot;
    uint64_t cols[SIDON_WIN_CAP];
    uint8_t  coef[SIDON_WIN_CAP];
    uint8_t  rhs[SIDON_MAX_PAYLOAD_BYTES];
} sidon_row_t;

typedef struct {
    sidon_profile_t profile;
    size_t          payload_len;
    uint8_t         known_valid[SIDON_WIN_CAP];
    uint64_t        known_seq[SIDON_WIN_CAP];
    uint64_t        known_tick[SIDON_WIN_CAP];
    uint8_t         known_data[SIDON_WIN_CAP][SIDON_MAX_PAYLOAD_BYTES];
    sidon_row_t     basis[SIDON_MAX_BASIS];
    uint8_t         active_basis_count;
    uint8_t         max_basis_seen;
    uint64_t        total_evictions;
} sidon_dec_t;

static inline int sidon_dec_init(sidon_dec_t *dec, sidon_profile_t profile, size_t payload_len) {
    if (!dec || payload_len == 0u || payload_len > SIDON_MAX_PAYLOAD_BYTES) return -1;
    if (sidon_profile_validate(&profile) != 0) return -2;
    memset(dec, 0, sizeof(*dec));
    dec->profile     = profile;
    dec->payload_len = payload_len;
    return 0;
}

static inline int sidon_dec_has_source(const sidon_dec_t *dec, uint64_t src_seq) {
    const size_t slot = (size_t)(src_seq & SIDON_WIN_MASK);
    return (dec->known_valid[slot] != 0u && dec->known_seq[slot] == src_seq) ? 1 : 0;
}

static inline int sidon_dec_get_source(const sidon_dec_t *dec, uint64_t src_seq, uint8_t *out_payload, uint64_t *out_tick) {
    if (!sidon_dec_has_source(dec, src_seq)) return -1;
    const size_t slot = (size_t)(src_seq & SIDON_WIN_MASK);
    if (out_payload) memcpy(out_payload, dec->known_data[slot], dec->payload_len);
    if (out_tick) *out_tick = dec->known_tick[slot];
    return 0;
}

static inline void sidon_row_axpy(sidon_row_t *dst, const sidon_row_t *src, uint8_t factor, size_t payload_len) {
    if (factor == 0u || src->nnz == 0u) return;
    uint64_t n_cols[SIDON_WIN_CAP];
    uint8_t  n_coef[SIDON_WIN_CAP];
    uint8_t  i = 0u, j = 0u, k = 0u;
    while (i < dst->nnz && j < src->nnz) {
        if (dst->cols[i] < src->cols[j]) {
            if (k < SIDON_WIN_CAP) { n_cols[k] = dst->cols[i]; n_coef[k] = dst->coef[i]; ++k; }
            ++i;
        } else if (dst->cols[i] > src->cols[j]) {
            if (k < SIDON_WIN_CAP) {
                n_cols[k] = src->cols[j];
                n_coef[k] = sidon_gf_mul(factor, src->coef[j]);
                if (n_coef[k] != 0u) ++k;
            }
            ++j;
        } else {
            const uint8_t nv = (uint8_t)(dst->coef[i] ^ sidon_gf_mul(factor, src->coef[j]));
            if (nv != 0u && k < SIDON_WIN_CAP) { n_cols[k] = dst->cols[i]; n_coef[k] = nv; ++k; }
            ++i; ++j;
        }
    }
    while (i < dst->nnz && k < SIDON_WIN_CAP) { n_cols[k] = dst->cols[i]; n_coef[k] = dst->coef[i]; ++k; ++i; }
    while (j < src->nnz && k < SIDON_WIN_CAP) {
        const uint8_t nv = sidon_gf_mul(factor, src->coef[j]);
        if (nv != 0u) { n_cols[k] = src->cols[j]; n_coef[k] = nv; ++k; }
        ++j;
    }
    dst->nnz = k;
    if (k > 0u) {
        memcpy(dst->cols, n_cols, (size_t)k * sizeof(uint64_t));
        memcpy(dst->coef, n_coef, (size_t)k * sizeof(uint8_t));
        dst->pivot = n_cols[0];
    } else {
        dst->pivot = 0u;
    }
    sidon_gf_addmul_buf(dst->rhs, src->rhs, factor, payload_len);
}

/* Returns 1 if the pivot (cols[0]) was eliminated and the row still has nnz >= 2 */
static inline int sidon_row_elim_var(sidon_row_t *row, uint64_t src_seq, const uint8_t *val_buf, size_t payload_len) {
    for (uint8_t i = 0u; i < row->nnz; ++i) {
        if (row->cols[i] == src_seq) {
            const uint8_t c = row->coef[i];
            sidon_gf_addmul_buf(row->rhs, val_buf, c, payload_len);
            for (uint8_t j = i; (uint8_t)(j + 1u) < row->nnz; ++j) {
                row->cols[j] = row->cols[j + 1u];
                row->coef[j] = row->coef[j + 1u];
            }
            row->nnz--;
            row->pivot = (row->nnz > 0u) ? row->cols[0] : 0u;
            return (i == 0u && row->nnz >= 2u) ? 1 : 0;
        } else if (row->cols[i] > src_seq) {
            return 0;
        }
    }
    return 0;
}

static inline uint8_t sidon_row_get_coef(const sidon_row_t *row, uint64_t col) {
    for (uint8_t i = 0u; i < row->nnz; ++i) {
        if (row->cols[i] == col) return row->coef[i];
        if (row->cols[i] > col) return 0u;
    }
    return 0u;
}

static inline int sidon_dec_find_pivot(const sidon_dec_t *dec, uint64_t piv) {
    for (int r = 0; r < (int)SIDON_MAX_BASIS; ++r) {
        if (dec->basis[r].active && dec->basis[r].pivot == piv) return r;
    }
    return -1;
}

static inline void sidon_dec_prune(sidon_dec_t *dec, uint64_t min_pivot_seq) {
    for (size_t r = 0u; r < SIDON_MAX_BASIS; ++r) {
        if (dec->basis[r].active && dec->basis[r].pivot < min_pivot_seq) {
            dec->basis[r].active = 0u;
            if (dec->active_basis_count > 0u) dec->active_basis_count--;
        }
    }
}

static inline void sidon_dec_advance_frame(sidon_dec_t *dec, uint64_t frame_idx) {
    const uint64_t cur_base = frame_idx * (uint64_t)dec->profile.src_per_frame;
    if (cur_base > (uint64_t)dec->profile.w_dec) {
        sidon_dec_prune(dec, cur_base - (uint64_t)dec->profile.w_dec);
    }
}

/* Insert an arbitrary sparse equation into dec->basis preserving full RREF invariant */
static inline void sidon_dec_insert_row(sidon_dec_t *dec, sidon_row_t eq) {
    while (eq.nnz > 0u) {
        const uint64_t piv = eq.cols[0];
        const int idx = sidon_dec_find_pivot(dec, piv);
        if (idx >= 0) {
            sidon_row_axpy(&eq, &dec->basis[idx], eq.coef[0], dec->payload_len);
        } else {
            const uint8_t inv_p = sidon_gf_inv(eq.coef[0]);
            if (inv_p != 1u) {
                for (uint8_t i = 0u; i < eq.nnz; ++i) eq.coef[i] = sidon_gf_mul(eq.coef[i], inv_p);
                sidon_gf_scale_buf(eq.rhs, inv_p, dec->payload_len);
            }
            eq.pivot = eq.cols[0];

            for (size_t r = 0u; r < SIDON_MAX_BASIS; ++r) {
                if (!dec->basis[r].active) continue;
                const uint8_t f = sidon_row_get_coef(&dec->basis[r], piv);
                if (f != 0u) sidon_row_axpy(&dec->basis[r], &eq, f, dec->payload_len);
            }

            int free_slot = -1;
            int oldest_slot = 0;
            uint64_t oldest_piv = UINT64_MAX;
            for (int r = 0; r < (int)SIDON_MAX_BASIS; ++r) {
                if (!dec->basis[r].active) { free_slot = r; break; }
                if (dec->basis[r].pivot < oldest_piv) {
                    oldest_piv  = dec->basis[r].pivot;
                    oldest_slot = r;
                }
            }
            if (free_slot < 0) {
                free_slot = oldest_slot;
                dec->total_evictions++;
            } else {
                dec->active_basis_count++;
            }
            eq.active = 1u;
            dec->basis[free_slot] = eq;
            if (dec->active_basis_count > dec->max_basis_seen) {
                dec->max_basis_seen = dec->active_basis_count;
            }
            break;
        }
    }
}

static inline size_t sidon_dec_extract_singletons(sidon_dec_t *dec, uint64_t cur_tick, uint64_t *out_rec_seqs, size_t max_out) {
    size_t n_rec = 0u;
    int changed = 1;
    while (changed) {
        changed = 0;
        for (size_t r = 0u; r < SIDON_MAX_BASIS; ++r) {
            if (!dec->basis[r].active) continue;
            if (dec->basis[r].nnz == 0u) {
                dec->basis[r].active = 0u;
                if (dec->active_basis_count > 0u) dec->active_basis_count--;
                continue;
            }
            if (dec->basis[r].nnz == 1u) {
                const uint64_t sol_col = dec->basis[r].cols[0];
                const uint8_t  sol_c   = dec->basis[r].coef[0];
                uint8_t sol_buf[SIDON_MAX_PAYLOAD_BYTES];
                memcpy(sol_buf, dec->basis[r].rhs, dec->payload_len);
                if (sol_c != 1u) {
                    sidon_gf_scale_buf(sol_buf, sidon_gf_inv(sol_c), dec->payload_len);
                }
                dec->basis[r].active = 0u;
                if (dec->active_basis_count > 0u) dec->active_basis_count--;
                if (!sidon_dec_has_source(dec, sol_col)) {
                    const size_t slot = (size_t)(sol_col & SIDON_WIN_MASK);
                    dec->known_valid[slot] = 1u;
                    dec->known_seq[slot]   = sol_col;
                    dec->known_tick[slot]  = cur_tick;
                    memcpy(dec->known_data[slot], sol_buf, dec->payload_len);
                    if (out_rec_seqs && n_rec < max_out) out_rec_seqs[n_rec] = sol_col;
                    n_rec++;
                }
                /* Eliminate sol_col from remaining rows; re-insert if a row lost its pivot */
                sidon_row_t reinsert[SIDON_MAX_BASIS];
                size_t n_reinsert = 0u;
                for (size_t ob = 0u; ob < SIDON_MAX_BASIS; ++ob) {
                    if (!dec->basis[ob].active) continue;
                    if (sidon_row_elim_var(&dec->basis[ob], sol_col, sol_buf, dec->payload_len)) {
                        reinsert[n_reinsert++] = dec->basis[ob];
                        dec->basis[ob].active = 0u;
                        if (dec->active_basis_count > 0u) dec->active_basis_count--;
                    }
                }
                for (size_t k = 0u; k < n_reinsert; ++k) {
                    reinsert[k].active = 0u;
                    sidon_dec_insert_row(dec, reinsert[k]);
                }
                changed = 1;
            }
        }
    }
    return n_rec;
}

static inline size_t sidon_dec_feed_source(sidon_dec_t *dec, uint64_t src_seq, const uint8_t *payload, uint64_t cur_tick, uint64_t *out_rec_seqs, size_t max_out) {
    if (!dec || !payload) return 0u;
    if (sidon_dec_has_source(dec, src_seq)) return 0u;
    const size_t slot = (size_t)(src_seq & SIDON_WIN_MASK);
    dec->known_valid[slot] = 1u;
    dec->known_seq[slot]   = src_seq;
    dec->known_tick[slot]  = cur_tick;
    memcpy(dec->known_data[slot], payload, dec->payload_len);

    sidon_row_t reinsert[SIDON_MAX_BASIS];
    size_t n_reinsert = 0u;
    for (size_t r = 0u; r < SIDON_MAX_BASIS; ++r) {
        if (!dec->basis[r].active) continue;
        if (sidon_row_elim_var(&dec->basis[r], src_seq, payload, dec->payload_len)) {
            reinsert[n_reinsert++] = dec->basis[r];
            dec->basis[r].active = 0u;
            if (dec->active_basis_count > 0u) dec->active_basis_count--;
        }
    }
    for (size_t k = 0u; k < n_reinsert; ++k) {
        reinsert[k].active = 0u;
        sidon_dec_insert_row(dec, reinsert[k]);
    }
    return sidon_dec_extract_singletons(dec, cur_tick, out_rec_seqs, max_out);
}

static inline size_t sidon_dec_feed_parity(sidon_dec_t *dec, uint64_t frame_idx, const uint8_t *parity_payload, uint64_t cur_tick, uint64_t *out_rec_seqs, size_t max_out) {
    if (!dec || !parity_payload) return 0u;
    sidon_row_t eq;
    memset(&eq, 0, sizeof(eq));
    memcpy(eq.rhs, parity_payload, dec->payload_len);
    const uint64_t k = (uint64_t)dec->profile.src_per_frame;
    const uint64_t last_si = frame_idx * k + (k - 1u);

    for (uint8_t i = 0u; i < dec->profile.n_taps; ++i) {
        const uint64_t lag = (uint64_t)dec->profile.taps[i].lag;
        if (last_si < lag) continue;
        const uint64_t si = last_si - lag;
        const uint8_t  c  = dec->profile.taps[i].coeff;
        if (sidon_dec_has_source(dec, si)) {
            const size_t slot = (size_t)(si & SIDON_WIN_MASK);
            sidon_gf_addmul_buf(eq.rhs, dec->known_data[slot], c, dec->payload_len);
        } else {
            uint8_t pos = eq.nnz;
            while (pos > 0u && eq.cols[pos - 1u] > si) {
                eq.cols[pos] = eq.cols[pos - 1u];
                eq.coef[pos] = eq.coef[pos - 1u];
                pos--;
            }
            eq.cols[pos] = si;
            eq.coef[pos] = c;
            eq.nnz++;
        }
    }

    if (eq.nnz == 0u) return 0u;
    eq.pivot = eq.cols[0];
    sidon_dec_insert_row(dec, eq);
    return sidon_dec_extract_singletons(dec, cur_tick, out_rec_seqs, max_out);
}

#ifdef __cplusplus
}
#endif

#endif /* SIDON_STREAM_GF256_H */
