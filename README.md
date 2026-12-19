# QTR hybrid signature research implementation

QTR combines a lattice recovery signature with a detached SQIsign signature. This repository contains the construction’s suite definitions, lattice key generation and signing algorithms, public verification code, an SQIsign adapter, and an end-to-end example.

> **Research software. Do not use in production or to protect real data.** The implementation is variable-time and has not received an independent security or side-channel audit. The proposed ROM/QROM security matching is unresolved, and the key-generation law, parameter security, reductions, and numerical implementation require independent review. This package makes no claim of security equivalence to SQIsign, Falcon, or another standardized scheme.

## Construction

For a message and both public keys, QTR forms a suite-bound context and obtains a detached SQIsign signature on that context. The 200-byte auxiliary signature is embedded in the lattice recovery payload. A fresh salt and domain-separated SHAKE256 target feed a rejection-corrected sampler. The response is encoded using a 500-byte canonical lattice codec, with a tag binding the recovered payload to the message context. Verification decodes the response, checks the lattice recovery conditions and tag, recovers the auxiliary signature, and verifies SQIsign over the same context.

The suite profiles are:

| Suite | Header | Salt | Tag | Signature | Lattice public key | SQIsign public key |
|---|---:|---:|---:|---:|---:|---:|
| `SQI13` | `0x33` | 31 B | 34 B | 535 B | 896 B | 83 B |
| `SQI16` | `0x34` | 56 B | 56 B | 557 B | 896 B | 83 B |

The combined public key consists of both public keys (979 bytes when concatenated). Both suites use the same 200-byte SQIsign p324_3 signature. Suite framing, hash domains, encodings, dimensions, and parameter values are defined in [`config/profiles.json`](config/profiles.json). The wire identifiers are specific to this research construction and do not claim compatibility with other QTR implementations.

The response codec keeps the canonical 500-byte format. Signing uses a certified reverse streaming encoder and invokes the exact GMP encoder for ambiguous boundary cases. Verification uses direct-limb block candidates, then checks each candidate against the exact affine interval; uncertain blocks are recursively refined and ultimately decoded with exact arithmetic. Neither path changes the signature format or acceptance conditions.

## Repository contents

- `src/keygen.py`, `src/sampler.py`: lattice key generation, exact rational geometry, and reference sampling.
- `src/signer.c`, `src/signer.py`: native factorized rejection-corrected signer with a same-coin exact fallback and optimized canonical response encoder. Python/FLINT performs exact key preparation and fallback.
- `src/verifier.c`, `src/codec_optimized.h`, `src/codec_info.h`, `src/native.c`, `src/native.py`, `src/qtr.py`: public verification, exact-checked response decoding, and reference arithmetic/framing. The primary verifier is native C; Python provides bindings and reference routines.
- `src/auxiliary.py`, `src/sqi_adapter.c`: adapter for the upstream detached SQIsign API.
- `scripts/benchmark.py`, `scripts/run_benchmark.sh`: reproducible timing run for codec, signing, verification, and setup.
- `third_party/sqisign/`: source archive and its upstream Apache-2.0 license and notice.
- `examples/demo.py`: fresh-key sign-and-verify example.
- `SECURITY.md`, `PROVENANCE.md`: security status, attribution, and licensing information.

## Build

The supported target is Linux x86-64 on a Broadwell-compatible CPU or newer, with Python 3.13, GCC, CMake, GMP development headers, OpenSSL development headers, and `unzip`. The native build uses `-march=native` and is architecture-specific. Python dependencies are pinned in [`requirements.txt`](requirements.txt).

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
./build.sh
```

## Run the example

The demo generates fresh lattice and SQIsign keys in memory, signs one message, and verifies the result. It does not write keys or signatures to disk. Key generation can take time and has an explicit attempt cap; increase `--key-cap` if no lattice key qualifies within the default limit.

```sh
PYTHONPATH=src python examples/demo.py --suite 13
PYTHONPATH=src python examples/demo.py --suite 16 --message "example message"
```

## Python API

After building, the same flow is available directly from Python:

```python
from auxiliary import SQIsign
from keygen import generate
from native import Native
from qtr import SQI13
from signer import FastPrepared

prepared, counts, secret_coefficients = generate(cap=4096)
if prepared is None:
    raise RuntimeError(f"lattice key generation failed: {counts}")
aux = SQIsign()
aux_pk, aux_sk = aux.keygen()
signer = FastPrepared(prepared)
message = b"message to sign"
signature, raw_aux_signature, stats = signer.sign(
    SQI13, aux, aux_pk, aux_sk, message
)
if signature is None:
    raise RuntimeError("signing reached its trial cap")
assert Native().verify(SQI13, prepared.pk, aux_pk, message, signature, aux.verify)
```

`secret_coefficients` and `aux_sk` are private key material. The example keeps them in process memory only; Python does not provide reliable zeroization. The signer may return `None` if the capped signing loop finds no acceptable response. Native or exact-fallback errors are raised explicitly. The raw auxiliary signature returned by the signer is intended for internal use.

## Performance benchmark

After building the native libraries, run the benchmark from the repository root:

```sh
./scripts/run_benchmark.sh --suite 13 --samples 10 --warmup 2
```

Use `--suite 16` for the other profile. The script generates one fresh lattice key and one fresh SQIsign keypair, then reuses them for the timed samples. It records standalone response encode/decode timings as well as end-to-end signing and public verification timings. Signing includes detached SQIsign signing; verification includes detached SQIsign verification. Key generation and signer preparation are timed separately in the summary.

Each run writes `measurements.csv` and `summary.json` to a timestamped directory under `benchmark-results/`. Set `--output-dir PATH` to choose another new directory. `--samples`, `--warmup`, `--key-cap`, `--sign-cap`, and `--message` can be adjusted; for example:

```sh
./scripts/run_benchmark.sh --suite 16 --samples 30 --warmup 5 --output-dir benchmark-results/sqi16-run
```

These are local timing measurements for this implementation and machine. For comparisons, run the same sample and warmup counts under the same machine conditions; this repository does not bundle baseline implementations.

## License

No license is granted for the QTR implementation in `src/`; its source remains with its respective authors. The included SQIsign source is distributed under Apache License 2.0, with its upstream `LICENSE` and `NOTICE` in [`third_party/sqisign/`](third_party/sqisign/).

## Limitations

- Key generation follows the distribution specified in this repository; no equivalence to Falcon’s key distribution is claimed.
- The exact sampler fallback and key preparation use Python/FLINT. Their complete numerical and implementation-security arguments have not been independently reviewed.
- The optimized path requires IEEE binary64 behavior and checks parts of the floating-point environment. Its bounded exact fallback is part of the finite implementation.
- Signing and verification are variable-time. Constant-time execution, fault resistance, memory hardening, and production readiness are not claimed.
- A successful build or demo shows basic functionality only; it does not establish a security level or prove the construction secure.
