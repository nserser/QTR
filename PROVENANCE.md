# Provenance and licensing

The QTR source in `src/` implements the lattice recovery construction and its SQIsign hybrid. No license is granted for the QTR implementation; copyright remains with its respective authors.

The auxiliary implementation is the SQIsign Round-3 p324_3 Broadwell implementation. Its source archive is included unchanged at `third_party/sqisign/sqisign-round3.zip`, together with the upstream `LICENSE` and `NOTICE`. Preserve these notices when redistributing the archive or derived builds.

SHA-256 of the included SQIsign archive:

```text
c2136c49a103f94b69e1a79b3385ad087184b0daee08954ad6807e860edf2261  third_party/sqisign/sqisign-round3.zip
```

The distribution contains no private keys, trapdoors, RNG seeds, compiled libraries, or generated signature data.
