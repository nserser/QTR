#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
outputs=(build/libqtraux.so build/libqtrref.so build/libqtrverify.so build/libqtrsign.so)
inputs=(build.sh scripts/build_auxiliary.sh scripts/build_verifier.sh \
        scripts/build_signer.sh src/*.c src/*.h third_party/sqisign/sqisign-round3.zip)
needs_build=0
for output in "${outputs[@]}"; do
    if [[ ! -f "$output" ]]; then
        needs_build=1
        break
    fi
    for input in "${inputs[@]}"; do
        if [[ "$input" -nt "$output" ]]; then
            needs_build=1
            break 2
        fi
    done
done
if (( needs_build )); then
    ./build.sh
fi
exec python3 scripts/benchmark.py "$@"
