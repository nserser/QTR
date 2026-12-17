#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ -f build/libqtrverify.so ]] || ./scripts/build_verifier.sh
cc -std=c11 -O3 -march=native -ffp-contract=off -fno-fast-math -Wall -Wextra -Wno-misleading-indentation -Werror -fPIC -shared src/signer.c -Lbuild -lqtraux -lgmp -lcrypto -lm -Wl,-rpath,'$ORIGIN' -o build/libqtrsign.so
