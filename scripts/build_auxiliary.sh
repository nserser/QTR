#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p build
base=$(mktemp -d "$PWD/build/sqi.XXXXXX")
unzip -q third_party/sqisign/sqisign-round3.zip -d "$base"
src="$base/SQIsign/Additional_Implementations/broadwell"
cp src/sqi_adapter.c "$src/qtr_sqi_adapter.c"
cat >> "$src/CMakeLists.txt" <<'CMAKE'

add_library(qtraux SHARED qtr_sqi_adapter.c)
target_link_libraries(qtraux PRIVATE sqisign_p324_3_nistapi)
CMAKE
cmake -S "$src" -B "$base/out" -DSQISIGN_BUILD_TYPE=broadwell -DCMAKE_BUILD_TYPE=Release -DENABLE_TESTS=ON
cmake --build "$base/out" --target qtraux sqisign_test_kat_p324_3 sqisign_test_scheme_p324_3 --parallel 4
cp "$base/out/libqtraux.so" build/
cc -std=c11 -O3 -Wall -Wextra -Werror -fPIC -shared src/native.c -lgmp -o build/libqtrref.so
