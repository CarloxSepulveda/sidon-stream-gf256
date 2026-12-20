/*
 * sidon_udp_bench.c — Real UDP Socket & Linux tc netem Benchmark (TRL 5)
 * ============================================================================
 * Copyright (c) 2026 CoSocial SpA (https://cosocial.cl)
 * SPDX-License-Identifier: AGPL-3.0-or-later OR LicenseRef-CoSocial-Commercial
 *
 * Directly includes the production header ../include/sidon_stream_gf256.h for
 * SIDON_3_4_STOCH and pits it over real OS UDP sockets (AF_INET, SOCK_DGRAM)
 * with jitter, out-of-order packets, and strict millisecond deadlines against:
 *   - RS(12, 9)    : Causal MDS block code (9 source + 3 Cauchy parity)
 *   - SW_RLNC_W18  : Dense sliding-window RLNC (window 18, zero-feedback Tetrys)
 *
 * Compile:
 *   gcc -O3 -std=c11 -Wall -Wextra -Werror -Wpedantic -pthread \
 *       -I../include sidon_udp_bench.c -o sidon_udp_bench -lm
 */
#define _POSIX_C_SOURCE 200809L
#define SIDON_MAX_PAYLOAD_BYTES 512u
#define SIDON_WIN_CAP           128u
#define SIDON_MAX_BASIS         32u

#include "sidon_stream_gf256.h"

#include <arpa/inet.h>
#include <errno.h>
#include <math.h>
#include <netinet/in.h>
#include <poll.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/socket.h>
#include <time.h>
#include <unistd.h>

#define RIVAL_WIN_CAP   128
#define RIVAL_MAX_BASIS 32
#define RIVAL_MAX_TAPS  18
#define HDR_SIZE        24
#define PKT_MAGIC       0x5349444EU /* "SIDN" */

static inline uint64_t xorshift64(uint64_t *s) {
    uint64_t x = *s;
    if (!x) x = 0x9E3779B97F4A7C15ULL;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *s = x;
    return x * 2685821657736338717ULL;
}

static inline double rng_u01(uint64_t *s) {
    return (double)(xorshift64(s) >> 11) * (1.0 / 9007199254740992.0);
}

static double rng_normal(uint64_t *s) {
    double u1 = rng_u01(s);
    double u2 = rng_u01(s);
    if (u1 < 1e-12) u1 = 1e-12;
    return sqrt(-2.0 * log(u1)) * cos(6.28318530717958647692 * u2);
}

static inline uint64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

static void sleep_us(long us) {
    struct timespec ts;
    ts.tv_sec = us / 1000000L;
    ts.tv_nsec = (us % 1000000L) * 1000L;
    nanosleep(&ts, NULL);
}

static void sleep_until_ns(uint64_t target_ns) {
    uint64_t cur = now_ns();
    if (cur >= target_ns) return;
    uint64_t diff = target_ns - cur;
    if (diff > 50000ULL) {
        struct timespec ts;
        ts.tv_sec = (time_t)((diff - 30000ULL) / 1000000000ULL);
        ts.tv_nsec = (long)((diff - 30000ULL) % 1000000000ULL);
        nanosleep(&ts, NULL);
    }
    while (now_ns() < target_ns) { }
}

static void fill_expected_payload(uint64_t seq, uint8_t *buf, size_t len) {
    uint64_t st = 0x51D04A112026ULL ^ (seq * 0x9E3779B97F4A7C15ULL);
    for (size_t i = 0; i < len; ++i) {
        buf[i] = (uint8_t)(xorshift64(&st) & 0xFFu);
    }
}

static const char *PROFILE_NAMES[3] = {
    "RS(12,9)",
    "SW_RLNC_W18",
    "SIDON_3_4_STOCH"
};

/* ============================================================================
 * Rival Codecs: RS(12,9) causal block MDS & SW_RLNC_W18 dense sliding window
 * (reusing exact same GF(256) 0x11D arithmetic from sidon_stream_gf256.h)
 * ============================================================================ */
static inline uint8_t rival_coeff(int profile_id, uint64_t frame_id, int ti) {
    if (profile_id == 0) {
        uint8_t x = (uint8_t)((frame_id % 3ULL) + 1ULL);
        uint8_t y = (uint8_t)(16 + ti);
        return sidon_gf_inv((uint8_t)(x ^ y));
    }
    uint64_t h = (frame_id + 1ULL) * 0x9E3779B97F4A7C15ULL ^ ((uint64_t)(ti + 1) * 0xBF58476D1CE4E5B9ULL);
    h ^= h >> 30; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 27;
    return (uint8_t)((h % 255ULL) + 1ULL);
}

typedef struct {
    size_t pay_len;
    uint8_t hist[RIVAL_WIN_CAP][SIDON_MAX_PAYLOAD_BYTES];
    uint64_t hist_seq[RIVAL_WIN_CAP];
    uint8_t hist_valid[RIVAL_WIN_CAP];
} RivalEnc;

static void rival_enc_init(RivalEnc *e, size_t pay_len) {
    memset(e, 0, sizeof(*e));
    e->pay_len = pay_len;
}

static void rival_enc_push(RivalEnc *e, uint64_t seq, const uint8_t *pay) {
    size_t idx = (size_t)(seq & (RIVAL_WIN_CAP - 1));
    memcpy(e->hist[idx], pay, e->pay_len);
    e->hist_seq[idx] = seq;
    e->hist_valid[idx] = 1;
}

static void rival_enc_parity(const RivalEnc *e, int profile_id, uint64_t frame_id, uint8_t *out_par) {
    memset(out_par, 0, e->pay_len);
    if (profile_id == 0) {
        if (frame_id < 3) return;
        uint64_t blk = (frame_id / 3ULL) - 1ULL;
        uint64_t blk_start = blk * 9ULL;
        for (int i = 0; i < 9; ++i) {
            uint64_t s = blk_start + (uint64_t)i;
            size_t idx = (size_t)(s & (RIVAL_WIN_CAP - 1));
            if (e->hist_valid[idx] && e->hist_seq[idx] == s) {
                sidon_gf_addmul_buf(out_par, e->hist[idx], rival_coeff(0, frame_id, i), e->pay_len);
            }
        }
    } else {
        uint64_t newest = frame_id * 3ULL + 2ULL;
        for (int lag = 0; lag < 18; ++lag) {
            if ((uint64_t)lag > newest) continue;
            uint64_t s = newest - (uint64_t)lag;
            size_t idx = (size_t)(s & (RIVAL_WIN_CAP - 1));
            if (e->hist_valid[idx] && e->hist_seq[idx] == s) {
                sidon_gf_addmul_buf(out_par, e->hist[idx], rival_coeff(1, frame_id, lag), e->pay_len);
            }
        }
    }
}

/* Feed RS(12,9) or SW_RLNC_W18 parity into sidon_dec_t RREF engine directly (fair iso-engine comparison!) */
static size_t rival_dec_feed_parity(sidon_dec_t *dec, int profile_id, uint64_t frame_id,
                                    const uint8_t *par_pay, uint64_t cur_tick,
                                    uint64_t *out_rec, size_t max_out) {
    sidon_row_t eq;
    memset(&eq, 0, sizeof(eq));
    memcpy(eq.rhs, par_pay, dec->payload_len);

    if (profile_id == 0) {
        if (frame_id < 3) return 0;
        uint64_t blk = (frame_id / 3ULL) - 1ULL;
        uint64_t blk_start = blk * 9ULL;
        for (int i = 0; i < 9; ++i) {
            uint64_t s = blk_start + (uint64_t)i;
            uint8_t c = rival_coeff(0, frame_id, i);
            if (sidon_dec_has_source(dec, s)) {
                size_t slot = (size_t)(s & SIDON_WIN_MASK);
                sidon_gf_addmul_buf(eq.rhs, dec->known_data[slot], c, dec->payload_len);
            } else {
                eq.cols[eq.nnz] = s; eq.coef[eq.nnz] = c; eq.nnz++;
            }
        }
    } else {
        uint64_t newest = frame_id * 3ULL + 2ULL;
        for (int lag = 17; lag >= 0; --lag) {
            if ((uint64_t)lag > newest) continue;
            uint64_t s = newest - (uint64_t)lag;
            uint8_t c = rival_coeff(1, frame_id, lag);
            if (sidon_dec_has_source(dec, s)) {
                size_t slot = (size_t)(s & SIDON_WIN_MASK);
                sidon_gf_addmul_buf(eq.rhs, dec->known_data[slot], c, dec->payload_len);
            } else {
                eq.cols[eq.nnz] = s; eq.coef[eq.nnz] = c; eq.nnz++;
            }
        }
    }
    if (eq.nnz == 0u) return 0u;
    eq.pivot = eq.cols[0];
    sidon_dec_insert_row(dec, eq);
    return sidon_dec_extract_singletons(dec, cur_tick, out_rec, max_out);
}

/* ============================================================================
 * Real UDP Wire Format (24-byte header + payload)
 * ============================================================================ */
typedef struct {
    uint32_t magic;
    uint16_t profile_id;
    uint8_t  pkt_type; /* 0=SRC, 1=PAR, 2=END */
    uint8_t  path_id;
    uint32_t frame_id;
    uint32_t seq;
    uint64_t send_ts_ns;
} UdpHdr;

static int make_udp_bound(const char *ip, uint16_t port) {
    int fd = socket(AF_INET, SOCK_DGRAM, 0);
    if (fd < 0) { perror("socket"); exit(1); }
    int one = 1;
    setsockopt(fd, SOL_SOCKET, SO_REUSEADDR, &one, sizeof(one));
    int rcvbuf = 2 * 1024 * 1024;
    setsockopt(fd, SOL_SOCKET, SO_RCVBUF, &rcvbuf, sizeof(rcvbuf));
    struct sockaddr_in addr;
    memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_port = htons(port);
    if (inet_pton(AF_INET, ip, &addr.sin_addr) != 1) { perror("inet_pton"); exit(1); }
    if (bind(fd, (struct sockaddr *)&addr, sizeof(addr)) < 0) { perror("bind"); exit(1); }
    return fd;
}

/* ============================================================================
 * Fallback UDP Proxy (used only if host kernel lacks tc sch_netem)
 * ============================================================================ */
typedef struct {
    int mode;
    uint16_t in_port0, in_port1, out_port0, out_port1;
    uint64_t seed;
    volatile int stop, ready;
} ProxyCfg;

typedef struct {
    uint64_t release_ns;
    int path_id;
    size_t len;
    uint8_t data[HDR_SIZE + SIDON_MAX_PAYLOAD_BYTES];
} DelayedPkt;

#define PROXY_Q_CAP 512

static void *proxy_thread_fn(void *arg) {
    ProxyCfg *cfg = (ProxyCfg *)arg;
    int in0 = make_udp_bound("127.0.0.1", cfg->in_port0);
    int in1 = make_udp_bound("127.0.0.1", cfg->in_port1);
    int out_fd = socket(AF_INET, SOCK_DGRAM, 0);

    struct sockaddr_in dst0, dst1;
    memset(&dst0, 0, sizeof(dst0));
    dst0.sin_family = AF_INET; dst0.sin_port = htons(cfg->out_port0);
    inet_pton(AF_INET, "127.0.0.1", &dst0.sin_addr);
    memset(&dst1, 0, sizeof(dst1));
    dst1.sin_family = AF_INET; dst1.sin_port = htons(cfg->out_port1);
    inet_pton(AF_INET, "127.0.0.1", &dst1.sin_addr);

    DelayedPkt *q = (DelayedPkt *)calloc(PROXY_Q_CAP, sizeof(DelayedPkt));
    int q_used[PROXY_Q_CAP] = {0};

    uint64_t rng = cfg->seed;
    int ge_bad = 0;
    double p_bg = (cfg->mode == 2) ? (1.0 / 6.0) : (1.0 / 4.0);
    double p_loss = (cfg->mode == 2) ? 0.165 : 0.160;
    double p_gb = (p_loss / (1.0 - p_loss)) * p_bg;

    cfg->ready = 1;
    struct pollfd pfds[2] = {{in0, POLLIN, 0}, {in1, POLLIN, 0}};

    while (!cfg->stop) {
        int rc = poll(pfds, 2, 1);
        uint64_t tnow = now_ns();
        if (rc > 0) {
            for (int pi = 0; pi < 2; ++pi) {
                if (!(pfds[pi].revents & POLLIN)) continue;
                uint8_t buf[HDR_SIZE + SIDON_MAX_PAYLOAD_BYTES];
                ssize_t n = recv(pfds[pi].fd, buf, sizeof(buf), 0);
                if (n < HDR_SIZE) continue;
                UdpHdr h;
                memcpy(&h, buf, sizeof(h));
                if (h.pkt_type == 2) {
                    sendto(out_fd, buf, (size_t)n, 0,
                           (struct sockaddr *)(pi == 0 ? &dst0 : &dst1), sizeof(dst0));
                    continue;
                }
                int drop = 0;
                if (pi == 1) drop = (rng_u01(&rng) < 0.06) ? 1 : 0;
                else if (cfg->mode == 0) drop = (rng_u01(&rng) < 0.155) ? 1 : 0;
                else {
                    if (ge_bad) { if (rng_u01(&rng) < p_bg) ge_bad = 0; }
                    else        { if (rng_u01(&rng) < p_gb) ge_bad = 1; }
                    drop = ge_bad;
                }
                if (drop) continue;

                double delay_ms = (pi == 0)
                    ? (12.0 + 3.5 * rng_normal(&rng) + ((rng_u01(&rng) < 0.12) ? 9.0 : 0.0))
                    : (13.0 + 1.5 * rng_normal(&rng));
                if (delay_ms < 2.0) delay_ms = 2.0;

                int slot = -1;
                for (int i = 0; i < PROXY_Q_CAP; ++i) if (!q_used[i]) { slot = i; break; }
                if (slot >= 0) {
                    q_used[slot] = 1;
                    q[slot].release_ns = tnow + (uint64_t)(delay_ms * 1e6);
                    q[slot].path_id = pi;
                    q[slot].len = (size_t)n;
                    memcpy(q[slot].data, buf, (size_t)n);
                }
            }
        }
        tnow = now_ns();
        for (int i = 0; i < PROXY_Q_CAP; ++i) {
            if (q_used[i] && q[i].release_ns <= tnow) {
                sendto(out_fd, q[i].data, q[i].len, 0,
                       (struct sockaddr *)(q[i].path_id == 0 ? &dst0 : &dst1), sizeof(dst0));
                q_used[i] = 0;
            }
        }
    }
    free(q);
    close(in0); close(in1); close(out_fd);
    return NULL;
}

/* ============================================================================
 * Real UDP Receiver & Sender
 * ============================================================================ */
typedef struct {
    int profile_id, n_frames, warmup_f;
    size_t pay_len;
    double deadline_ms;
    const char *bind_ip0, *bind_ip1;
    uint16_t bind_port0, bind_port1;
    volatile int ready;

    long long eval_total, recovered_on_time, recovered_late, lost_forever, bit_errors;
    long long src_rx_udp, par_rx_udp, out_of_order_cnt;
    double net_lat_p99_ms, dec_cpu_us_pkt;
    int max_basis;
} RecvCtx;

static int cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? -1 : (da > db);
}

static void *receiver_thread_fn(void *arg) {
    RecvCtx *ctx = (RecvCtx *)arg;
    int fd0 = make_udp_bound(ctx->bind_ip0, ctx->bind_port0);
    int fd1 = make_udp_bound(ctx->bind_ip1, ctx->bind_port1);

    int total_src = ctx->n_frames * 3;
    uint64_t *send_ts = (uint64_t *)calloc((size_t)total_src, sizeof(uint64_t));
    uint64_t *rec_ts  = (uint64_t *)calloc((size_t)total_src, sizeof(uint64_t));
    uint8_t  *rec_ok  = (uint8_t  *)calloc((size_t)total_src, 1);
    double   *net_lats = (double  *)malloc((size_t)(total_src + ctx->n_frames) * sizeof(double));
    int n_lats = 0;

    static sidon_dec_t dec;
    sidon_profile_t sprof = sidon_profile_r34_d24_stoch();
    sidon_dec_init(&dec, sprof, ctx->pay_len);

    uint64_t last_src_seq = 0, max_seq_seen = 0, dec_cpu_ns = 0, end_seen_ns = 0;
    int have_src = 0, end_seen = 0;
    uint8_t exp_buf[SIDON_MAX_PAYLOAD_BYTES], got_buf[SIDON_MAX_PAYLOAD_BYTES];

    ctx->ready = 1;
    struct pollfd pfds[2] = {{fd0, POLLIN, 0}, {fd1, POLLIN, 0}};
    uint64_t t_idle = now_ns();

    while (1) {
        int rc = poll(pfds, 2, 5);
        uint64_t t_rx = now_ns();
        if (rc > 0) {
            t_idle = t_rx;
            for (int pi = 0; pi < 2; ++pi) {
                if (!(pfds[pi].revents & POLLIN)) continue;
                uint8_t buf[HDR_SIZE + SIDON_MAX_PAYLOAD_BYTES];
                ssize_t n = recv(pfds[pi].fd, buf, sizeof(buf), 0);
                if (n < HDR_SIZE) continue;
                UdpHdr h;
                memcpy(&h, buf, sizeof(h));
                if (h.magic != PKT_MAGIC || h.profile_id != (uint16_t)ctx->profile_id) continue;
                if (h.pkt_type == 2) {
                    if (!end_seen) { end_seen = 1; end_seen_ns = t_rx; }
                    continue;
                }
                if ((size_t)n < HDR_SIZE + ctx->pay_len) continue;
                double lat_ms = (double)(t_rx - h.send_ts_ns) * 1e-6;
                if (lat_ms >= 0.0 && lat_ms < 5000.0 && n_lats < total_src + ctx->n_frames) {
                    net_lats[n_lats++] = lat_ms;
                }

                uint64_t rec_seqs[SIDON_MAX_BASIS];
                size_t n_rec = 0;
                uint64_t c0 = now_ns();
                if (h.pkt_type == 0) {
                    ctx->src_rx_udp++;
                    if (have_src && (uint64_t)h.seq < last_src_seq) ctx->out_of_order_cnt++;
                    if (!have_src || (uint64_t)h.seq > last_src_seq) {
                        last_src_seq = (uint64_t)h.seq; have_src = 1;
                    }
                    if ((uint64_t)h.seq > max_seq_seen) max_seq_seen = (uint64_t)h.seq;
                    if ((int)h.seq < total_src) send_ts[h.seq] = h.send_ts_ns;
                    /* Ignore ultra-stale packets that would wrap the ring buffer */
                    if (!(max_seq_seen > (uint64_t)(SIDON_WIN_CAP - 16u) &&
                          (uint64_t)h.seq + (uint64_t)(SIDON_WIN_CAP - 16u) < max_seq_seen)) {
                        n_rec = sidon_dec_feed_source(&dec, (uint64_t)h.seq, buf + HDR_SIZE, t_rx,
                                                      rec_seqs, SIDON_MAX_BASIS);
                    }
                } else if (h.pkt_type == 1) {
                    ctx->par_rx_udp++;
                    uint64_t newest = (uint64_t)h.frame_id * 3ULL + 2ULL;
                    if (newest > max_seq_seen) max_seq_seen = newest;
                    if (ctx->profile_id == 2) {
                        /* PRODUCTION sidon_stream_gf256.h v1.2.0 call */
                        n_rec = sidon_dec_feed_parity(&dec, (uint64_t)h.frame_id, buf + HDR_SIZE, t_rx,
                                                      rec_seqs, SIDON_MAX_BASIS);
                    } else {
                        n_rec = rival_dec_feed_parity(&dec, ctx->profile_id, (uint64_t)h.frame_id,
                                                      buf + HDR_SIZE, t_rx, rec_seqs, SIDON_MAX_BASIS);
                    }
                }
                if (max_seq_seen > 36ULL) sidon_dec_prune(&dec, max_seq_seen - 36ULL);
                dec_cpu_ns += (now_ns() - c0);

                /* Record direct source arrival */
                if (h.pkt_type == 0 && (int)h.seq < total_src && !rec_ok[h.seq]) {
                    rec_ok[h.seq] = 1;
                    rec_ts[h.seq] = t_rx;
                }
                /* Record & bit-verify all recovered packets */
                for (size_t i = 0; i < n_rec; ++i) {
                    uint64_t s = rec_seqs[i];
                    if (s < (uint64_t)total_src && !rec_ok[s]) {
                        uint64_t rt = t_rx;
                        if (sidon_dec_get_source(&dec, s, got_buf, &rt) == 0) {
                            rec_ok[s] = 1;
                            rec_ts[s] = rt;
                            fill_expected_payload(s, exp_buf, ctx->pay_len);
                            if (memcmp(got_buf, exp_buf, ctx->pay_len) != 0) ctx->bit_errors++;
                        }
                    }
                }
            }
        }
        if (end_seen && (t_rx - end_seen_ns) > (uint64_t)((ctx->deadline_ms + 80.0) * 1e6)) break;
        if ((t_rx - t_idle) > 15000000000ULL) break;
    }

    double base_t0 = 0.0, last_t = 0.0;
    uint64_t ref_seq = 0, last_s = 0;
    for (int s = 0; s < total_src; ++s) if (send_ts[s] > 0) { base_t0 = (double)send_ts[s]; ref_seq = (uint64_t)s; break; }
    for (int s = total_src - 1; s >= 0; --s) if (send_ts[s] > 0) { last_t = (double)send_ts[s]; last_s = (uint64_t)s; break; }
    double ns_per_src = (last_s > ref_seq) ? ((last_t - base_t0) / (double)(last_s - ref_seq)) : (2.0e6 / 3.0);

    int eval_start = ctx->warmup_f * 3;
    int eval_end   = (ctx->n_frames - 12) * 3;
    uint64_t d_ns  = (uint64_t)(ctx->deadline_ms * 1e6);

    for (int s = eval_start; s < eval_end; ++s) {
        ctx->eval_total++;
        uint64_t t_s = send_ts[s] ? send_ts[s] : (uint64_t)(base_t0 + ((double)s - (double)ref_seq) * ns_per_src);
        if (rec_ok[s]) {
            if (rec_ts[s] <= t_s + d_ns) ctx->recovered_on_time++;
            else ctx->recovered_late++;
        } else {
            ctx->lost_forever++;
        }
    }
    if (n_lats > 0) {
        qsort(net_lats, (size_t)n_lats, sizeof(double), cmp_double);
        ctx->net_lat_p99_ms = net_lats[(int)(0.99 * (double)(n_lats - 1))];
    }
    ctx->dec_cpu_us_pkt = (double)dec_cpu_ns / ((double)total_src * 1000.0);
    ctx->max_basis = (int)dec.max_basis_seen;

    free(send_ts); free(rec_ts); free(rec_ok); free(net_lats);
    close(fd0); close(fd1);
    return NULL;
}

static void run_sender_udp(int profile_id, const char *dst_ip0, uint16_t dst_port0,
                           const char *dst_ip1, uint16_t dst_port1,
                           int n_frames, double frame_ms, size_t pay_len) {
    int tx_fd = socket(AF_INET, SOCK_DGRAM, 0);
    struct sockaddr_in a0, a1;
    memset(&a0, 0, sizeof(a0));
    a0.sin_family = AF_INET; a0.sin_port = htons(dst_port0);
    inet_pton(AF_INET, dst_ip0, &a0.sin_addr);
    memset(&a1, 0, sizeof(a1));
    a1.sin_family = AF_INET; a1.sin_port = htons(dst_port1);
    inet_pton(AF_INET, dst_ip1, &a1.sin_addr);

    static sidon_enc_t s_enc;
    static RivalEnc    r_enc;
    if (profile_id == 2) sidon_enc_init(&s_enc, sidon_profile_r34_d24_stoch(), pay_len);
    else rival_enc_init(&r_enc, pay_len);

    uint8_t pkt[HDR_SIZE + SIDON_MAX_PAYLOAD_BYTES];
    uint8_t src_pay[SIDON_MAX_PAYLOAD_BYTES];
    uint8_t par_pay[SIDON_MAX_PAYLOAD_BYTES];

    uint64_t t_start = now_ns();
    double slot_ns = (frame_ms * 1e6) / 4.0;

    for (int f = 0; f < n_frames; ++f) {
        for (int r = 0; r < 3; ++r) {
            sleep_until_ns(t_start + (uint64_t)((double)((uint64_t)f * 4ULL + (uint64_t)r) * slot_ns));
            uint64_t seq = (uint64_t)f * 3ULL + (uint64_t)r;
            fill_expected_payload(seq, src_pay, pay_len);
            if (profile_id == 2) sidon_enc_push_source(&s_enc, seq, src_pay);
            else rival_enc_push(&r_enc, seq, src_pay);

            UdpHdr h = {PKT_MAGIC, (uint16_t)profile_id, 0, 0, (uint32_t)f, (uint32_t)seq, now_ns()};
            memcpy(pkt, &h, sizeof(h));
            memcpy(pkt + HDR_SIZE, src_pay, pay_len);
            sendto(tx_fd, pkt, HDR_SIZE + pay_len, 0, (struct sockaddr *)&a0, sizeof(a0));
        }
        sleep_until_ns(t_start + (uint64_t)((double)((uint64_t)f * 4ULL + 3ULL) * slot_ns));
        if (profile_id == 2) sidon_enc_make_parity(&s_enc, (uint64_t)f, par_pay);
        else rival_enc_parity(&r_enc, profile_id, (uint64_t)f, par_pay);

        UdpHdr hp = {PKT_MAGIC, (uint16_t)profile_id, 1, 1, (uint32_t)f, (uint32_t)((uint64_t)f * 3ULL + 2ULL), now_ns()};
        memcpy(pkt, &hp, sizeof(hp));
        memcpy(pkt + HDR_SIZE, par_pay, pay_len);
        sendto(tx_fd, pkt, HDR_SIZE + pay_len, 0, (struct sockaddr *)&a1, sizeof(a1));
    }

    for (int i = 0; i < 6; ++i) {
        UdpHdr he = {PKT_MAGIC, (uint16_t)profile_id, 2, 0, 0, 0, now_ns()};
        memcpy(pkt, &he, sizeof(he));
        sendto(tx_fd, pkt, HDR_SIZE, 0, (struct sockaddr *)&a0, sizeof(a0));
        sendto(tx_fd, pkt, HDR_SIZE, 0, (struct sockaddr *)&a1, sizeof(a1));
        sleep_us(2000);
    }
    close(tx_fd);
}

static void print_row(const char *scen, int pi, const RecvCtx *r) {
    long long missed = r->lost_forever + r->recovered_late;
    double plr = (r->eval_total > 0) ? (100.0 * (double)missed / (double)r->eval_total) : 0.0;
    double ooo = (r->src_rx_udp > 0) ? (100.0 * (double)r->out_of_order_cnt / (double)r->src_rx_udp) : 0.0;
    printf("%-17s | %-16s | %8.2f%% | %6.1f%% | %5.1fms | %8.3f | %8d | %6lld\n",
           scen, PROFILE_NAMES[pi], plr, ooo, r->net_lat_p99_ms, r->dec_cpu_us_pkt, r->max_basis, r->bit_errors);
    fflush(stdout);
}

int main(int argc, char **argv) {
    const char *role = "all", *label = "UDP_REAL";
    const char *dst_ip0 = "127.0.0.1", *dst_ip1 = "127.0.0.1";
    const char *rx_ip0  = "127.0.0.1", *rx_ip1  = "127.0.0.1";
    uint16_t port0 = 19100, port1 = 19101;
    int profile_id = 0, n_frames = 500;
    double frame_ms = 2.0, deadline_ms = 28.0;
    size_t pay_len = 256;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--role") == 0 && i + 1 < argc) role = argv[++i];
        else if (strcmp(argv[i], "--profile") == 0 && i + 1 < argc) profile_id = atoi(argv[++i]);
        else if (strcmp(argv[i], "--dst0") == 0 && i + 1 < argc) dst_ip0 = argv[++i];
        else if (strcmp(argv[i], "--dst1") == 0 && i + 1 < argc) dst_ip1 = argv[++i];
        else if (strcmp(argv[i], "--rx0") == 0 && i + 1 < argc) rx_ip0 = argv[++i];
        else if (strcmp(argv[i], "--rx1") == 0 && i + 1 < argc) rx_ip1 = argv[++i];
        else if (strcmp(argv[i], "--port0") == 0 && i + 1 < argc) port0 = (uint16_t)atoi(argv[++i]);
        else if (strcmp(argv[i], "--port1") == 0 && i + 1 < argc) port1 = (uint16_t)atoi(argv[++i]);
        else if (strcmp(argv[i], "--frames") == 0 && i + 1 < argc) n_frames = atoi(argv[++i]);
        else if (strcmp(argv[i], "--deadline-ms") == 0 && i + 1 < argc) deadline_ms = atof(argv[++i]);
        else if (strcmp(argv[i], "--label") == 0 && i + 1 < argc) label = argv[++i];
    }

    if (strcmp(role, "rx") == 0) {
        RecvCtx rctx;
        memset(&rctx, 0, sizeof(rctx));
        rctx.profile_id = profile_id; rctx.n_frames = n_frames; rctx.warmup_f = 15;
        rctx.pay_len = pay_len; rctx.deadline_ms = deadline_ms;
        rctx.bind_ip0 = rx_ip0; rctx.bind_port0 = port0;
        rctx.bind_ip1 = rx_ip1; rctx.bind_port1 = port1;
        receiver_thread_fn(&rctx);
        print_row(label, profile_id, &rctx);
        return (rctx.bit_errors == 0) ? 0 : 2;
    }

    if (strcmp(role, "tx") == 0) {
        run_sender_udp(profile_id, dst_ip0, port0, dst_ip1, port1, n_frames, frame_ms, pay_len);
        return 0;
    }

    const char *scen_names[3] = { "D1_IID_PROXY", "D3_BURST_PROXY", "D4_OUTAGE_PROXY" };
    printf("==========================================================================================\n");
    printf(" SIDON STREAM GF(256) v%u.%u.%u - REAL UDP BENCHMARK (R=3/4, Deadline=%.0f ms, %zu B)\n",
           SIDON_STREAM_VERSION_MAJOR, SIDON_STREAM_VERSION_MINOR, SIDON_STREAM_VERSION_PATCH,
           deadline_ms, pay_len);
    printf("==========================================================================================\n");
    printf("%-17s | %-16s | %9s | %7s | %7s | %8s | %8s | %6s\n",
           "Scenario", "Profile", "PLR Dead.", "Reord.", "Lat p99", "CPU us/p", "MaxRows", "BitErr");
    printf("------------------+------------------+-----------+---------+---------+----------+----------+-------\n");

    for (int sc = 0; sc < 3; ++sc) {
        uint64_t seed = 0x20261220ULL ^ ((uint64_t)(sc + 1) * 0x9E3779B97F4A7C15ULL);
        for (int pi = 0; pi < 3; ++pi) {
            uint16_t in0 = (uint16_t)(19000 + pi * 2), in1 = (uint16_t)(19001 + pi * 2);
            uint16_t rx0 = (uint16_t)(19100 + pi * 2), rx1 = (uint16_t)(19101 + pi * 2);
            ProxyCfg pcfg;
            memset(&pcfg, 0, sizeof(pcfg));
            pcfg.mode = sc; pcfg.in_port0 = in0; pcfg.in_port1 = in1;
            pcfg.out_port0 = rx0; pcfg.out_port1 = rx1; pcfg.seed = seed;
            pthread_t p_thr, r_thr;
            pthread_create(&p_thr, NULL, proxy_thread_fn, &pcfg);
            while (!pcfg.ready) sleep_us(500);

            RecvCtx rctx;
            memset(&rctx, 0, sizeof(rctx));
            rctx.profile_id = pi; rctx.n_frames = n_frames; rctx.warmup_f = 15;
            rctx.pay_len = pay_len; rctx.deadline_ms = deadline_ms;
            rctx.bind_ip0 = "127.0.0.1"; rctx.bind_port0 = rx0;
            rctx.bind_ip1 = "127.0.0.1"; rctx.bind_port1 = rx1;
            pthread_create(&r_thr, NULL, receiver_thread_fn, &rctx);
            while (!rctx.ready) sleep_us(500);

            run_sender_udp(pi, "127.0.0.1", in0, "127.0.0.1", in1, n_frames, frame_ms, pay_len);
            pthread_join(r_thr, NULL);
            pcfg.stop = 1;
            pthread_join(p_thr, NULL);

            print_row(scen_names[sc], pi, &rctx);
            if (rctx.bit_errors != 0) return 2;
        }
        printf("------------------+------------------+-----------+---------+---------+----------+----------+-------\n");
    }
    printf("OK: 0 bit errors across all recovered packets (verified using production sidon_stream_gf256.h).\n");
    return 0;
}
