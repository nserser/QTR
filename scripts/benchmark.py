#!/usr/bin/env python3
"""Measure QTR setup, canonical codec, signing, and public verification."""
import argparse
import csv
import ctypes as C
from datetime import datetime, timezone
import json
import platform
from pathlib import Path
import statistics
import sys
from time import perf_counter_ns

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from auxiliary import SQIsign
from keygen import generate
from native import Native
from qtr import SQI13, SQI16
from signer import ARR, FastPrepared


def percentile(values, p):
    ordered = sorted(values)
    return ordered[round((len(ordered) - 1) * p)]


def summarize(values):
    return {
        "median_ns": int(statistics.median(values)),
        "p10_ns": int(percentile(values, 0.10)),
        "p90_ns": int(percentile(values, 0.90)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("13", "16"), default="13")
    parser.add_argument("--samples", type=int, default=10,
                        help="number of timed sign and verify samples")
    parser.add_argument("--warmup", type=int, default=2,
                        help="untimed sign and verify iterations")
    parser.add_argument("--key-cap", type=int, default=4096,
                        help="maximum lattice key candidates")
    parser.add_argument("--sign-cap", type=int, default=3000,
                        help="maximum rejection-sampling trials per signature")
    parser.add_argument("--message", default="QTR benchmark message")
    parser.add_argument("--output-dir", type=Path,
                        help="output directory (defaults to benchmark-results/<UTC timestamp>)")
    args = parser.parse_args()
    if args.samples < 1 or args.warmup < 0 or args.key_cap < 1 or args.sign_cap < 1:
        parser.error("samples and caps must be positive; warmup must be nonnegative")

    profile = SQI13 if args.suite == "13" else SQI16
    message = args.message.encode("utf-8")

    start = perf_counter_ns()
    prepared, keygen_counts, secret_coefficients = generate(cap=args.key_cap)
    keygen_ns = perf_counter_ns() - start
    if prepared is None:
        raise RuntimeError(f"lattice key generation reached its cap: {keygen_counts}")

    auxiliary = SQIsign()
    start = perf_counter_ns()
    aux_pk, aux_sk = auxiliary.keygen()
    auxiliary_keygen_ns = perf_counter_ns() - start

    start = perf_counter_ns()
    signer = FastPrepared(prepared)
    signer_prepare_ns = perf_counter_ns() - start
    native = Native()

    verify_lib = C.CDLL(str(ROOT / "build/libqtrverify.so"))
    verify_lib.qtr_verify_decode.argtypes = [C.c_void_p, C.POINTER(C.c_int32)]
    verify_lib.qtr_verify_decode.restype = C.c_int
    signer.lib.qtr_sign_encode.argtypes = [C.POINTER(C.c_int32), C.c_void_p]
    signer.lib.qtr_sign_encode.restype = C.c_int

    def measure_one():
        start = perf_counter_ns()
        signature, _raw_aux, stats = signer.sign(
            profile, aux_pk, aux_sk, message, cap=args.sign_cap
        )
        sign_ns = perf_counter_ns() - start
        if signature is None:
            raise RuntimeError(f"signing reached its trial cap: {stats}")

        wire = signature[1 + profile.tag:1 + profile.tag + 500]
        encoded = C.create_string_buffer(500)
        decoded = ARR()
        start = perf_counter_ns()
        if not verify_lib.qtr_verify_decode(C.c_char_p(wire), decoded):
            raise RuntimeError("optimized response decoder rejected a generated signature")
        codec_decode_ns = perf_counter_ns() - start

        start = perf_counter_ns()
        if not signer.lib.qtr_sign_encode(decoded, encoded):
            raise RuntimeError("optimized response encoder rejected a decoded response")
        codec_encode_ns = perf_counter_ns() - start
        if encoded.raw != wire:
            raise RuntimeError("response codec round trip changed the canonical encoding")

        start = perf_counter_ns()
        valid = native.verify(
            profile, prepared.pk, aux_pk, message, signature, auxiliary.verify
        )
        verify_ns = perf_counter_ns() - start
        if not valid:
            raise RuntimeError("public verification rejected a generated signature")
        return {
            "sign_ns": sign_ns,
            "verify_ns": verify_ns,
            "codec_encode_ns": codec_encode_ns,
            "codec_decode_ns": codec_decode_ns,
            "signature_bytes": len(signature),
            "sign_trials": stats["trials"],
            "sign_fallbacks": stats["fallbacks"],
        }

    for _ in range(args.warmup):
        measure_one()
    rows = [measure_one() for _ in range(args.samples)]

    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ")
    output_dir = args.output_dir or ROOT / "benchmark-results" / timestamp
    output_dir.mkdir(parents=True, exist_ok=False)
    columns = ["sample", "codec_encode_ns", "codec_decode_ns", "sign_ns",
               "verify_ns", "signature_bytes", "sign_trials", "sign_fallbacks"]
    with (output_dir / "measurements.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for i, row in enumerate(rows, start=1):
            writer.writerow({"sample": i, **row})

    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "suite": profile.name.decode("ascii"),
        "samples": args.samples,
        "warmup": args.warmup,
        "message_bytes": len(message),
        "signature_bytes": rows[0]["signature_bytes"],
        "setup_ns": {
            "lattice_keygen": keygen_ns,
            "auxiliary_keygen": auxiliary_keygen_ns,
            "signer_prepare": signer_prepare_ns,
        },
        "timings": {
            name: summarize([row[name] for row in rows])
            for name in ("codec_encode_ns", "codec_decode_ns", "sign_ns", "verify_ns")
        },
        "sign_trials": summarize([row["sign_trials"] for row in rows]),
        "sign_fallbacks": summarize([row["sign_fallbacks"] for row in rows]),
        "environment": {
            "platform": platform.platform(),
            "processor": platform.processor(),
            "python": platform.python_version(),
        },
        "note": "Sign includes detached SQIsign signing; verify includes detached SQIsign verification. Setup is timed separately.",
    }
    with (output_dir / "summary.json").open("x") as stream:
        json.dump(summary, stream, indent=2)
        stream.write("\n")

    print(f"results: {output_dir}")
    for name, result in summary["timings"].items():
        print(f"{name}: median {result['median_ns']} ns "
              f"(p10 {result['p10_ns']}, p90 {result['p90_ns']})")
    # Keep private key objects live until all benchmark operations have ended.
    _ = secret_coefficients, aux_sk, keygen_counts
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
