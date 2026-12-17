#!/usr/bin/env python3
"""Generate ephemeral keys, sign a message with QTR, and verify it."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from auxiliary import SQIsign
from signer import FastPrepared
from keygen import generate
from native import Native
from qtr import SQI13, SQI16


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("13", "16"), default="13")
    parser.add_argument("--key-cap", type=int, default=4096)
    parser.add_argument("--message", default="QTR research demo")
    args = parser.parse_args()
    if args.key_cap < 1:
        parser.error("--key-cap must be positive")

    profile = SQI13 if args.suite == "13" else SQI16
    prepared, counts, secret_coefficients = generate(cap=args.key_cap)
    if prepared is None:
        print(f"No lattice key qualified within {args.key_cap} attempts: {counts}", file=sys.stderr)
        return 2

    auxiliary = SQIsign()
    aux_pk, aux_sk = auxiliary.keygen()
    signer = FastPrepared(prepared)
    message = args.message.encode("utf-8")
    signature, _raw_auxiliary_signature, stats = signer.sign(
        profile, auxiliary, aux_pk, aux_sk, message
    )
    if signature is None:
        print(f"Signing reached its trial cap: {stats}", file=sys.stderr)
        return 3

    valid = Native().verify(
        profile, prepared.pk, aux_pk, message, signature, auxiliary.verify
    )
    print(f"suite: {profile.name.decode()}")
    print(f"lattice public key bytes: {len(prepared.pk)}")
    print(f"SQIsign public key bytes: {len(aux_pk)}")
    print(f"signature bytes: {len(signature)}")
    print(f"verified: {valid}")
    print(f"signing counters: {stats}")
    # Keep references alive until the operation completes. Python cannot reliably
    # erase immutable or extension-managed secret values from memory.
    _ = secret_coefficients, aux_sk
    return 0 if valid else 4


if __name__ == "__main__":
    raise SystemExit(main())
