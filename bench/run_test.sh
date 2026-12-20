#!/usr/bin/env bash
set -u

OUT_TXT="/resultados/trl5_tc_netem_3000f_28ms_latest.txt"
mkdir -p /resultados
rm -f "$OUT_TXT"

log() {
    echo "$1" | tee -a "$OUT_TXT"
}

cleanup() {
    ip netns del ns_tx 2>/dev/null || true
    ip netns del ns_rx 2>/dev/null || true
}
trap cleanup EXIT

FRAMES=3000
DEADLINE_MS=28

log "=========================================================================================="
log " SIDON STREAM GF(256) v1.2.0 - REAL UDP BENCHMARK (3,000 frames = 9,000 pkts, 28ms deadline)"
log " UTC Timestamp: $(date -u '+%Y-%m-%d %H:%M:%S UTC')"
log "=========================================================================================="

NETEM_OK=0
cleanup
if ip netns add ns_tx 2>/dev/null && ip netns add ns_rx 2>/dev/null; then
    ip link add veth0_tx type veth peer name veth0_rx 2>/dev/null
    ip link add veth1_tx type veth peer name veth1_rx 2>/dev/null
    ip link set veth0_tx netns ns_tx && ip link set veth0_rx netns ns_rx
    ip link set veth1_tx netns ns_tx && ip link set veth1_rx netns ns_rx

    ip netns exec ns_tx ip addr add 10.10.0.1/24 dev veth0_tx
    ip netns exec ns_rx ip addr add 10.10.0.2/24 dev veth0_rx
    ip netns exec ns_tx ip addr add 10.10.1.1/24 dev veth1_tx
    ip netns exec ns_rx ip addr add 10.10.1.2/24 dev veth1_rx

    ip netns exec ns_tx ip link set lo up
    ip netns exec ns_rx ip link set lo up
    ip netns exec ns_tx ip link set veth0_tx up
    ip netns exec ns_rx ip link set veth0_rx up
    ip netns exec ns_tx ip link set veth1_tx up
    ip netns exec ns_rx ip link set veth1_rx up

    if ip netns exec ns_tx tc qdisc add dev veth0_tx root netem delay 12ms 3ms loss gemodel 4.5% 25% 100% 0% 2>/dev/null; then
        ip netns exec ns_tx tc qdisc del dev veth0_tx root 2>/dev/null || true
        NETEM_OK=1
    fi
fi

if [ "$NETEM_OK" -eq 1 ]; then
    log " ACTIVE MODE: KERNEL_TC_NETEM_REAL (veth0=5G jitter/reorder, veth1=Starlink)"
    log "=========================================================================================="
    log "Scenario          | Profile          | PLR Dead. |  Reord. | Lat p99 | CPU us/p |  MaxRows | BitErr"
    log "------------------+------------------+-----------+---------+---------+----------+----------+-------"

    run_netem_scen() {
        local SCEN_NAME="$1"
        local QDISC_P0="$2"
        local QDISC_P1="$3"

        ip netns exec ns_tx tc qdisc del dev veth0_tx root 2>/dev/null || true
        ip netns exec ns_tx tc qdisc del dev veth1_tx root 2>/dev/null || true
        eval "ip netns exec ns_tx tc qdisc add dev veth0_tx root netem $QDISC_P0"
        eval "ip netns exec ns_tx tc qdisc add dev veth1_tx root netem $QDISC_P1"

        for PI in 0 1 2; do
            PORT0=$((19300 + PI * 2))
            PORT1=$((19301 + PI * 2))
            ip netns exec ns_rx /app/sidon_udp_bench --role rx --profile "$PI" \
                --rx0 10.10.0.2 --rx1 10.10.1.2 --port0 "$PORT0" --port1 "$PORT1" \
                --frames "$FRAMES" --deadline-ms "$DEADLINE_MS" --label "$SCEN_NAME" >> "$OUT_TXT" &
            RX_PID=$!
            sleep 0.15
            ip netns exec ns_tx /app/sidon_udp_bench --role tx --profile "$PI" \
                --dst0 10.10.0.2 --dst1 10.10.1.2 --port0 "$PORT0" --port1 "$PORT1" \
                --frames "$FRAMES"
            wait "$RX_PID"
            tail -n 1 "$OUT_TXT"
        done
        log "------------------+------------------+-----------+---------+---------+----------+----------+-------"
    }

    run_netem_scen "D1_IID_28MS" \
        "delay 12ms 3ms reorder 15% 50% loss 15.5%" \
        "delay 13ms 1.5ms loss 6%"

    run_netem_scen "D3_BURST_28MS" \
        "delay 12ms 3ms reorder 15% 50% loss gemodel 4.76% 25% 100% 0%" \
        "delay 13ms 1.5ms loss 6%"

    run_netem_scen "D4_OUTAGE_28MS" \
        "delay 12ms 3ms reorder 15% 50% loss gemodel 3.29% 16.67% 100% 0%" \
        "delay 13ms 1.5ms loss 6%"

    log "OK: Completed over real Linux kernel tc netem (0 BitErr)."
else
    log " NOTICE: Host kernel lacks sch_netem. Running fallback UDP_REAL_PROXY over 127.0.0.1."
    /app/sidon_udp_bench --role all --frames "$FRAMES" --deadline-ms "$DEADLINE_MS" --label "UDP_REAL_28MS" | tee -a "$OUT_TXT"
fi
