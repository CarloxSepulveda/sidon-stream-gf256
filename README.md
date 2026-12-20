# sidon-stream-gf256

**Zero-Feedback, Header-Only C11 Sparse Streaming FEC over GF(256) (O(1) Static Memory, Zero `malloc`/`free`).**

> **Live Browser Simulator (real GF(256) RREF decoding in real time):**  
> **https://carloxsepulveda.github.io/sidon-stream-gf256/**

`sidon_stream_gf256.h` is a strict C11 (`-Wall -Wextra -Werror -Wpedantic`) sparse convolutional streaming Forward Error Correction (FEC) engine built for **real-time, deadline-constrained links with burst losses or asymmetric dual-path bonding** (e.g., BVLOS drones, teleoperated robotics, 5G + Starlink bonding, unidirectional telemetry) where retransmissions arrive too late (`RTT > D`).

* **Single header, zero dependencies:** drop `include/sidon_stream_gf256.h` into any C11/C++ or embedded project.
* **Strictly bounded static RAM (`O(1)`):** `8.5 KiB` encoder + `17.7 KiB` decoder at 256 B payloads (`48.3 KiB` + `77.5 KiB` at 1500 B MTU), zero heap allocations (`malloc`/`free`).
* **Proven zero-loss pruning bound:** `W_dec* = max(0, L_max - K + 1)` → active RREF basis rows `≤ W_dec* + 1 ≤ 16`.
* **Out-of-order UDP hardened (v1.2.0):** maintains full strict RREF under `57%–75%` packet reordering with `0` bit errors.
* **Live interactive browser simulator:** try it online at [carloxsepulveda.github.io/sidon-stream-gf256](https://carloxsepulveda.github.io/sidon-stream-gf256/) or open `docs/index.html` locally.

---

## 1. Real Linux `tc netem` UDP Benchmark (TRL 5)

Measured over **real OS UDP sockets (`AF_INET`, `SOCK_DGRAM`)** across two isolated Linux network namespaces (`veth0` = 5G path with jitter, Gilbert-Elliott bursts, and packet reordering; `veth1` = Starlink parity path with 6% i.i.d. loss), `3,000` frames per profile (`9,000` source packets each; `81,000` source packets total), strict **`28 ms` playout deadline**, Rate `R = 3/4`, zero feedback (`τ = ∞`).

Full raw transcript: [`results/trl5_tc_netem_3000f_28ms.txt`](results/trl5_tc_netem_3000f_28ms.txt).

| Real `tc netem` Scenario (28 ms deadline) | `RS(12, 9)` *(MDS Block)* | `SW_RLNC_W18` *(Dense Tetrys-0FB)* | **`SIDON_3_4_STOCH`** *(6-tap Sparse)* | Reordered UDP Pkts | Decoder CPU (`µs/pkt`, Sidon vs. RLNC) | Bit Errors |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`D1_IID_28MS`** *(Pure i.i.d. loss — honest boundary)* | `2.24%` | **`0.41%`** | `1.75%` | `56.9%` | `1.68 µs` vs. `2.98 µs` (`1.78×`) | **`0`** |
| **`D3_BURST_28MS`** *(Gilbert-Elliott bursts, Lb = 4)* | `11.13%` | `9.07%` | **`6.99%`** | `57.8%` | **`1.74 µs`** vs. `3.24 µs` (**`1.86×`**) | **`0`** |
| **`D4_OUTAGE_28MS`** *(Long micro-outages, Lb = 6)* | `11.09%` | `11.03%` | **`9.27%`** | `58.6%` | **`1.42 µs`** vs. `3.36 µs` (**`2.36×`**) | **`0`** |

### Key Takeaways & Honest Boundaries

* **Where Sidon wins:** Under burst losses (`D3`) and micro-outages (`D4`) with strict deadlines, `SIDON_3_4_STOCH` cuts deadline packet loss by **`-22.9%` to `-16.0%`** vs. dense sliding-window RLNC (`SW_RLNC_W18`) and **`-37.2%` to `-16.4%`** vs. causal `RS(12, 9)`, while consuming **`~2×` less decoder CPU** (`~3.3×` faster end-to-end at 1500 B MTU: `~438 MB/s` / `~3.5 Gbps` on a single scalar C11 core, no manual SIMD).
* **Where NOT to use Sidon (honest boundary):**
  * **Pure i.i.d. random loss (`D1_IID`):** Dense `SW_RLNC_W18` maximizes rank per parity and beats sparse Sidon (`0.41%` vs. `1.75%`).
  * **High-slack / low-RTT links:** When `RTT ≪ D`, standard ARQ (QUIC/TCP) or feedback-assisted Tetrys is preferable.
  * * **Production SIMD & interleaved block codes (real Starlink trace audit — REFUTED commercial claim):** Against real compiled production libraries on a mobile Starlink trace (`46,451` pkts, `0.98%` raw loss, `100.62 ms` mean gap, `24`-slot deadline, `256 B` payload, `24` phase shifts), `cm256` with simple `2×` interleaving (`cm256_Interl_2x(12,9)`) matched `sidon_profile_r34_d24` on short bursts `R1(3–6)` (`5.81%` vs. `5.81%`, `0.0%` reduction vs. `25%` contract target), also used `0` hot-path heap allocations, and ran `6–8×` faster at p99 via SIMD.

### Follow-Up Audit vs. Compiled Production Rivals (Real Starlink Mobile Trace)

| Codec (Rate `3/4`, `256 B`, `D = 24`) | Global Loss | Short Bursts `R1(3–6)` | Isolated `R2(1–2)` | Long Outages `R3(≥7)` | Hot `malloc` | Decoder p99 | Bit Errors |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Sidon_r34_d24_det`** *(scalar C11)* | `0.29%` | `5.81%` | `10.76%` | `61.48%` | `0` | `1,900 ns` | `0` |
| **`Sidon_r34_d24_stoch`** *(scalar C11)* | `0.21%` | `13.95%` | `8.11%` | `40.19%` | `0` | `2,600 ns` | `0` |
| **`cm256_Interl_2x(12,9)`** *(SIMD RS)* | `0.34%` | **`5.81%`** | `9.82%` | `75.56%` | **`0`** | **`300 ns`** | `0` |
| `cm256_RS(24,18)` *(SIMD RS)* | `0.38%` | `6.40%` | `8.08%` | `87.65%` | `0` | `300 ns` | `0` |
| `cm256_RS(12,9)` *(non-interleaved RS)* | `0.52%` | `63.95%` | `9.29%` | `92.96%` | `0` | `300 ns` | `0` |
| `Wirehair(24,18)` *(fountain)* | `0.38%` | `6.40%` | `8.08%` | `87.65%` | `10` | `4,000 ns` | `0` |

> **Audit Status (Closed):** Because interleaved `cm256` matches short-burst recovery with zero hot-path allocations and `6–8×` lower latency, active commercial development of `sidon-stream-gf256` is **closed**. Lower residual loss on long outages (`R3 ≥ 7`, `40.19%` vs. `75.56%`) is recorded as a post-hoc observation on a small sample (`180` lost packets), not a validated commercial claim. This repository remains public as a clean, zero-dependency, bit-exact scalar C11 reference.

---

## 2. Built-In Profiles (`include/sidon_stream_gf256.h`)

| Profile Constructor | Rate | Framing | Taps (Lags) | Max 1-Pkt Delay | Proven `W_dec*` | Max RREF Rows |
| :--- | :---: | :--- | :--- | :---: | :---: | :---: |
| `sidon_profile_r12_d8()` | `1/2` | Piggyback | `{1, 3, 8}` | `17` | `8` | `≤ 9` |
| `sidon_profile_r12_d8_1pkt()` | `1/2` | 1-pkt/slot | `{0, 1, 2}` | `8` | `2` | `≤ 3` |
| `sidon_profile_r34_d24()` | `3/4` | 1-pkt/slot | `{0, 4, 8, 10, 12, 17}` *(Sidon B₂)* | `23` | `15` | `≤ 16` |
| `sidon_profile_r34_d24_stoch()` | `3/4` | 1-pkt/slot | `{0, 3, 4, 5, 10, 17}` *(Default dual-path)* | `23` | `15` | `≤ 16` |
| `sidon_profile_r45_d24()` | `4/5` | 1-pkt/slot | `{0, 1, 2, 3, 7, 9, 12, 18}` | `23` | `15` | `≤ 16` |

---

## 3. Quick Start (C11)

```c
#define SIDON_MAX_PAYLOAD_BYTES 1500u
#include "sidon_stream_gf256.h"

sidon_profile_t prof = sidon_profile_r34_d24_stoch();
static sidon_enc_t enc;
static sidon_dec_t dec;

sidon_enc_init(&enc, prof, 1200u);
sidon_dec_init(&dec, prof, 1200u);

/* Encoder: push 3 source packets for frame f, emit 1 parity packet */
sidon_enc_push_source(&enc, 3*f + 0, pkt0);
sidon_enc_push_source(&enc, 3*f + 1, pkt1);
sidon_enc_push_source(&enc, 3*f + 2, pkt2);
sidon_enc_make_parity(&enc, f, parity_out);

/* Decoder: feed arriving source/parity packets in any order */
uint64_t recovered[SIDON_MAX_BASIS];
size_t n = sidon_dec_feed_parity(&dec, f, parity_in, now_tick, recovered, SIDON_MAX_BASIS);
for (size_t i = 0; i < n; ++i) {
    sidon_dec_get_source(&dec, recovered[i], recovered_buf, NULL);
}
```

### Build & Run Unit + Out-of-Order Stress Tests
```bash
gcc -O3 -std=c11 -Wall -Wextra -Werror -Wpedantic -Iinclude tests/test_sidon_stream.c -o test_sidon_stream
./test_sidon_stream
```

### Reproduce the Real Linux `tc netem` UDP Benchmark (Docker)
```bash
cd bench
docker compose up --build
```
*(Automatically runs over real Linux `ip netns` + `tc netem` when the host kernel supports `sch_netem`, or falls back to a real loopback UDP jitter/burst proxy.)*

---

## 4. Dual Licensing (Open Source & Commercial)

`sidon-stream-gf256` is **dual-licensed** by **CoSocial SpA**:

1. **Open Source License (`GNU AGPLv3`):** Free for open-source projects, academic research, evaluation, and benchmarks under the terms of the GNU Affero General Public License v3.0 or later (see [`LICENSE`](LICENSE)).
2. **Commercial License:** If you wish to integrate `sidon_stream_gf256.h` into a **closed-source / proprietary product, embedded firmware, drone/robotics stack, or commercial SaaS** without AGPLv3 copyleft obligations—or need custom profiles, SIMD (`AVX2`/`NEON`) acceleration, or RTP/UDP integration—please see [`COMMERCIAL_LICENSE.md`](COMMERCIAL_LICENSE.md) or email `contacto@cosocial.cl`.

See [`CONTRIBUTING.md`](CONTRIBUTING.md) regarding contributions and CLA policy.
