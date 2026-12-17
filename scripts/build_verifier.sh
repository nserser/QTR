#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ -f build/libqtraux.so && -f build/libqtrref.so ]] || ./scripts/build_auxiliary.sh
cc -std=c11 -O3 -march=native -Wall -Wextra -Wno-misleading-indentation -Werror -fPIC -shared src/verifier.c -Lbuild -lqtraux -lgmp -lcrypto -lm -Wl,-rpath,'$ORIGIN' -o build/libqtrverify.so
