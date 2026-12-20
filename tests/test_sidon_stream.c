/*
 * test_sidon_stream.c — Comprehensive C11 verification suite for sidon_stream_gf256.h v1.2.0
 * SPDX-License-Identifier: AGPL-3.0-or-later OR LicenseRef-CoSocial-Commercial
 *
 * Compile:
 *   gcc -O3 -std=c11 -Wall -Wextra -Werror -Wpedantic -I../include test_sidon_stream.c -o test_sidon_stream
 */
#include <assert.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "sidon_stream_gf256.h"

static uint64_t g_rng = 0x51D0420261220ULL;

static uint64_t next_u64(void) {
    uint64_t x = g_rng;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    g_rng = x;
    return x * 2685821657736338717ULL;
}

static void make_payload(uint64_t seq, uint8_t *buf, size_t len) {
    uint64_t s = 0xA5A5F0F02026ULL ^ (seq * 0x9E3779B97F4A7C15ULL);
    for (size_t i = 0; i < len; ++i) {
        s ^= s >> 12; s ^= s << 25; s ^= s >> 27;
        buf[i] = (uint8_t)((s * 2685821657736338717ULL) & 0xFFu);
    }
}

static void check_gf256_field_axioms(void) {
    for (unsigned a = 1u; a < 256u; ++a) {
        uint8_t inv = sidon_gf_inv((uint8_t)a);
        assert(sidon_gf_mul((uint8_t)a, inv) == 1u);
        assert(sidon_gf_mul(inv, (uint8_t)a) == 1u);
    }
    assert(sidon_gf_inv(0u) == 0u);
    assert(sidon_gf_mul(0u, 123u) == 0u);
    printf("[PASS] 1. GF(256) 0x11D field invertibility (255/255 nonzero elements)\n");
}

static void check_all_profiles_in_order(void) {
    sidon_profile_t profs[5] = {
        sidon_profile_r12_d8(),
        sidon_profile_r12_d8_1pkt(),
        sidon_profile_r34_d24(),
        sidon_profile_r34_d24_stoch(),
        sidon_profile_r45_d24()
    };
    const char *names[5] = {
        "r12_d8", "r12_d8_1pkt", "r34_d24", "r34_d24_stoch", "r45_d24"
    };

    uint8_t src[256], par[256], got[256], exp[256];
    static sidon_enc_t enc;
    static sidon_dec_t dec;

    for (int pi = 0; pi < 5; ++pi) {
        assert(sidon_profile_validate(&profs[pi]) == 0);
        assert(sidon_enc_init(&enc, profs[pi], 128u) == 0);
        assert(sidon_dec_init(&dec, profs[pi], 128u) == 0);

        unsigned long total_rec = 0;
        uint64_t k = (uint64_t)profs[pi].src_per_frame;
        for (uint64_t f = 0; f < 400; ++f) {
            sidon_dec_advance_frame(&dec, f);
            for (uint64_t r = 0; r < k; ++r) {
                uint64_t seq = f * k + r;
                make_payload(seq, src, 128u);
                assert(sidon_enc_push_source(&enc, seq, src) == 0);
                if ((next_u64() % 100u) >= 18u) {
                    uint64_t rec[SIDON_MAX_BASIS];
                    size_t n = sidon_dec_feed_source(&dec, seq, src, f, rec, SIDON_MAX_BASIS);
                    for (size_t i = 0; i < n; ++i) {
                        assert(sidon_dec_get_source(&dec, rec[i], got, NULL) == 0);
                        make_payload(rec[i], exp, 128u);
                        assert(memcmp(got, exp, 128u) == 0);
                        total_rec++;
                    }
                }
            }
            assert(sidon_enc_make_parity(&enc, f, par) == 0);
            if ((next_u64() % 100u) >= 6u) {
                uint64_t rec[SIDON_MAX_BASIS];
                size_t n = sidon_dec_feed_parity(&dec, f, par, f, rec, SIDON_MAX_BASIS);
                for (size_t i = 0; i < n; ++i) {
                    assert(sidon_dec_get_source(&dec, rec[i], got, NULL) == 0);
                    make_payload(rec[i], exp, 128u);
                    assert(memcmp(got, exp, 128u) == 0);
                    total_rec++;
                }
            }
        }
        assert(dec.total_evictions == 0u);
        assert(dec.max_basis_seen <= sidon_profile_basis_upper_bound(&profs[pi]));
        printf("[PASS] 2.%d Profile %-14s | rec=%4lu | max_basis=%2u <= bound=%2u | evictions=0 | 0 bit errors\n",
               pi + 1, names[pi], total_rec, dec.max_basis_seen, sidon_profile_basis_upper_bound(&profs[pi]));
    }
}

/* Stress test: heavy out-of-order arrivals (parities arriving BEFORE older source pivots) */
typedef struct {
    uint8_t is_par;
    uint64_t frame_idx;
    uint64_t seq;
    uint8_t pay[64];
} WirePkt;

static void check_out_of_order_udp_safety(void) {
    sidon_profile_t prof = sidon_profile_r34_d24_stoch();
    static sidon_enc_t enc;
    static sidon_dec_t dec;
    assert(sidon_enc_init(&enc, prof, 64u) == 0);
    assert(sidon_dec_init(&dec, prof, 64u) == 0);

    const uint64_t n_frames = 300;
    const size_t cap = (size_t)(n_frames * 4);
    WirePkt *wire = (WirePkt *)malloc(cap * sizeof(WirePkt));
    assert(wire != NULL);
    size_t nw = 0;

    for (uint64_t f = 0; f < n_frames; ++f) {
        for (uint64_t r = 0; r < 3; ++r) {
            uint64_t seq = f * 3 + r;
            uint8_t src[64];
            make_payload(seq, src, 64u);
            sidon_enc_push_source(&enc, seq, src);
            if ((next_u64() % 100u) >= 16u) {
                wire[nw].is_par = 0; wire[nw].frame_idx = f; wire[nw].seq = seq;
                memcpy(wire[nw].pay, src, 64u);
                nw++;
            }
        }
        uint8_t par[64];
        sidon_enc_make_parity(&enc, f, par);
        if ((next_u64() % 100u) >= 6u) {
            wire[nw].is_par = 1; wire[nw].frame_idx = f; wire[nw].seq = f * 3 + 2;
            memcpy(wire[nw].pay, par, 64u);
            nw++;
        }
    }

    /* Locally shuffle packets within a window of 10 slots (~60% out-of-order!) */
    for (size_t i = 0; i + 10 < nw; ++i) {
        size_t j = i + (size_t)(next_u64() % 10u);
        WirePkt tmp = wire[i]; wire[i] = wire[j]; wire[j] = tmp;
    }

    unsigned long total_rec = 0;
    uint8_t got[64], exp[64];
    for (size_t i = 0; i < nw; ++i) {
        if (wire[i].frame_idx >= 5u) {
            /* Prune conservatively with small jitter guard */
            sidon_dec_advance_frame(&dec, wire[i].frame_idx - 2u);
        }
        uint64_t rec[SIDON_MAX_BASIS];
        size_t n = 0;
        if (wire[i].is_par) {
            n = sidon_dec_feed_parity(&dec, wire[i].frame_idx, wire[i].pay, i, rec, SIDON_MAX_BASIS);
        } else {
            n = sidon_dec_feed_source(&dec, wire[i].seq, wire[i].pay, i, rec, SIDON_MAX_BASIS);
        }
        for (size_t k = 0; k < n; ++k) {
            assert(sidon_dec_get_source(&dec, rec[k], got, NULL) == 0);
            make_payload(rec[k], exp, 64u);
            assert(memcmp(got, exp, 64u) == 0);
            total_rec++;
        }
    }
    free(wire);
    printf("[PASS] 3. Heavy out-of-order stress test (window=10 shuffle) | recovered=%lu | 0 bit errors\n", total_rec);
}

int main(void) {
    printf("=== sidon_stream_gf256.h v%u.%u.%u Verification Suite ===\n",
           SIDON_STREAM_VERSION_MAJOR, SIDON_STREAM_VERSION_MINOR, SIDON_STREAM_VERSION_PATCH);
    printf("Static footprint (SIDON_MAX_PAYLOAD_BYTES=%u): sizeof(sidon_enc_t)=%zu B, sizeof(sidon_dec_t)=%zu B\n",
           SIDON_MAX_PAYLOAD_BYTES, sizeof(sidon_enc_t), sizeof(sidon_dec_t));
    check_gf256_field_axioms();
    check_all_profiles_in_order();
    check_out_of_order_udp_safety();
    printf("ALL TESTS PASSED (0 errors).\n");
    return 0;
}
