"""Exact rational lower bound on the 2D 1-particle Townes soliton ratio R_{1,2}^{(1)}.

For a radial Gaussian superposition u(x) = sum_k c_k exp(-a_k |x|^2) on R^2
with rational coefficients c_k and positive rational exponents a_k:
    int |u|^2      = pi * sum_{j,k} c_j c_k / (a_j + a_k),
    int |grad u|^2 = 4*pi * sum_{j,k} c_j c_k a_j a_k / (a_j + a_k)^2,
    int |u|^4      = pi * sum_{i,j,k,l} c_i c_j c_k c_l / (a_i + a_j + a_k + a_l).

Since K_2^{(1)} = inf (int |grad u|^2 * int |u|^2) / int |u|^4 and R_{1,2}^{(1)} = 2*pi / K_2^{(1)},
the factor pi cancels identically, giving a pure exact rational lower bound on R_{1,2}^{(1)}.
"""

import json
from pathlib import Path
from flint import fmpq as R, arb

DATA = Path(__file__).resolve().parent.parent / "data"


def certify(root=DATA):
    raw = json.loads((root / "townes_2d.json").read_text())
    den = raw["den"]
    coeffs = raw["coeffs"]
    exps = raw["exponents"]
    assert type(den) is int and den > 0
    assert len(coeffs) == len(exps) and len(coeffs) >= 1
    assert all(type(c) is int for c in coeffs)
    assert all(type(a) is int and a > 0 for a in exps)

    C = [R(c, den) for c in coeffs]
    A = [R(a, den) for a in exps]
    n = len(C)

    I2 = sum(C[i] * C[j] / (A[i] + A[j]) for i in range(n) for j in range(n))
    IG = 4 * sum(
        C[i] * C[j] * A[i] * A[j] / (A[i] + A[j]) ** 2
        for i in range(n)
        for j in range(n)
    )
    I4 = sum(
        C[i] * C[j] * C[k] * C[l] / (A[i] + A[j] + A[k] + A[l])
        for i in range(n)
        for j in range(n)
        for k in range(n)
        for l in range(n)
    )
    assert I2 > 0 and IG > 0 and I4 > 0

    # K_2^{(1)} <= pi * (IG * I2 / I4), so R_{1,2}^{(1)} = 2*pi / K_2^{(1)} >= 2 * I4 / (IG * I2).
    R_townes_lo = (2 * I4) / (IG * I2)
    K_townes_up = arb.pi() * arb((IG * I2) / I4)
    print(
        f"2D Townes trial ({n} Gaussians): K_2^(1) <= {K_townes_up.str(12)}, "
        f"exact rational R_{{1,2}}^(1) >= {arb(R_townes_lo).str(12)}"
    )
    return R_townes_lo, K_townes_up


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    certify()
