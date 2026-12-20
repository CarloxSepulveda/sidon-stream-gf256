FROM debian:bookworm-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    gcc \
    libc6-dev \
    iproute2 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY include/sidon_stream_gf256.h /app/include/sidon_stream_gf256.h
COPY bench/sidon_udp_bench.c /app/bench/sidon_udp_bench.c
COPY bench/run_test.sh /app/bench/run_test.sh

RUN gcc -O3 -std=c11 -Wall -Wextra -Werror -Wpedantic -pthread \
    -I/app/include /app/bench/sidon_udp_bench.c -o /app/sidon_udp_bench -lm \
    && chmod +x /app/bench/run_test.sh

ENTRYPOINT ["/bin/bash", "/app/bench/run_test.sh"]
