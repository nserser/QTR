#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
./scripts/build_auxiliary.sh
./scripts/build_verifier.sh
./scripts/build_signer.sh
