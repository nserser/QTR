# Security status

QTR is a research prototype for evaluating a lattice-plus-SQIsign signature construction. It is not suitable for production use, real signatures, key custody, or protection of confidential data.

The implementation is variable-time and combines native C with Python key preparation and an exact sampler fallback. Its fast sampling decisions use bounded floating-point calculations with an exact same-coin fallback. The implementation and mathematical argument have not received an independent audit. The key-generation law and parameterization are specific to this research code.

The proposed security argument remains under study. Concrete ROM/QROM matching and parameter-level comparisons are unresolved. Do not treat profile names, byte lengths, or functional verification as security-strength ratings.
