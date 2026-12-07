#!/bin/bash
# Download the reference and the reads to central storage, verify the reads
# against the checksums published by the bucket, and make an uncompressed copy
# of the reads. Run on a node with internet access; takes a while (about 52 GB
# of downloads for 30x, about 210 GB uncompressed). submit_all.sh runs it as a job.
set -euo pipefail
source "$(dirname "$0")/config.sh"
if [ -n "$DOWNLOAD_PROXY" ]; then export http_proxy=$DOWNLOAD_PROXY https_proxy=$DOWNLOAD_PROXY ftp_proxy=$DOWNLOAD_PROXY; fi
mkdir -p "$BENCH_DIR/ref" "$BENCH_DIR/reads" "$BENCH_DIR/out" "$BENCH_DIR/logs"

if [ ! -s "$REF" ]; then
    curl -fL --retry 5 -o "$REF.gz" "$REF_URL"
    gunzip "$REF.gz"
fi

for r in R1 R2; do
    name=$SAMPLE.novaseq.pcr-free.$COVERAGE.$r.fastq.gz
    dst=$BENCH_DIR/reads/$SAMPLE.$COVERAGE.$r.fastq.gz
    if [ ! -s "$dst.ok" ]; then
        curl -fL --retry 5 -C - -o "$dst" "$READS_URL/$name"
        want=$(curl -fsI "$READS_URL/$name" | tr -d '\r' | sed -n 's/^x-goog-hash: md5=//p')
        have=$(openssl md5 -binary "$dst" | base64)
        if [ "$want" != "$have" ]; then echo "checksum mismatch for $dst" >&2; exit 1; fi
        echo "$have" > "$dst.ok"
    fi
    plain=${dst%.gz}
    if [ ! -s "$plain" ]; then
        if command -v pigz > /dev/null; then pigz -dc "$dst" > "$plain.tmp"; else zcat "$dst" > "$plain.tmp"; fi
        mv "$plain.tmp" "$plain"
    fi
done
ls -l "$BENCH_DIR/ref" "$BENCH_DIR/reads"
