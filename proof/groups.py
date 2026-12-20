"""Exact rational verification of the 3D scale-distribution (groups) inequality.

For nonincreasing step functions p, h on (0, inf) with int p = 1, A = int p^3,
H = int h^3, and F(r) = int_0^inf p(y) h(y / r^{3/2}) dy, certifies:
    2 F(r) - (2/3) H - (1/3) A r^3 + (k/3)(1 - r^3) - ell (r^2 - r^3) >= J
for all r >= 0, using exact rational arithmetic and degree-6 Bernstein/polar
positivity on z = sqrt(r) in [0, 2] plus monotonicity on z >= 2.
"""

import json
from math import comb
from pathlib import Path
from flint import fmpq as R

DATA = Path(__file__).resolve().parent.parent / "data"


def polar_q(coeffs, a, b):
    """Exact rational coefficients of (1 + u)^d P((a + b u) / (1 + u))."""
    d = len(coeffs) - 1
    assert a < b
    out = [R(0)] * (d + 1)
    for j, c in enumerate(coeffs):
        if not c:
            continue
        for k in range(j + 1):
            v = c * comb(j, k) * (a ** (j - k)) * (b**k)
            for r in range(d - j + 1):
                out[k + r] += v * comb(d - j, r)
    return out


def certify(root=DATA):
    raw = json.loads((root / "groups_3d.json").read_text())
    k = R(raw["k"])
    J = R(raw["J"])
    den = raw["den"]
    ell = R(raw["ell"], den)
    steps = raw["steps"]
    assert k > 0 and J > 0 and ell > 0 and type(den) is int and den > 0
    assert len(steps) >= 2

    xs, p_raw, h_raw = [], [], []
    for row in steps:
        assert len(row) == 3 and all(type(v) is int for v in row)
        assert row[0] > 0 and row[1] >= 0 and row[2] >= 0
        xs.append(R(row[0], den))
        p_raw.append(R(row[1], den))
        h_raw.append(R(row[2], den))
    assert all(a < b for a, b in zip(xs, xs[1:]))

    norm_p = sum(x * dp for x, dp in zip(xs, p_raw))
    assert norm_p > 0
    dp = [v / norm_p for v in p_raw]
    dh = h_raw

    # Exact values of step functions p, h on each interval (x_{i-1}, x_i]
    p_cum = []
    s = R(0)
    for v in reversed(dp):
        s += v
        p_cum.append(s)
    p_cum.reverse()

    h_cum = []
    s = R(0)
    for v in reversed(dh):
        s += v
        h_cum.append(s)
    h_cum.reverse()

    dx = [xs[0]] + [xs[i] - xs[i - 1] for i in range(1, len(xs))]
    A = sum(d * (v**3) for d, v in zip(dx, p_cum))
    H = sum(d * (v**3) for d, v in zip(dx, h_cum))

    # Coefficient of z^6 = r^3: c6 = ell - (A + k) / 3
    c6 = ell - (A + k) / 3
    # For z >= 2, F(z^2) is nondecreasing and d/dz (-ell z^4 + c6 z^6) = z^3 (6 c6 z^2 - 4 ell) > 0
    assert c6 > 0 and 24 * c6 > 4 * ell, "Tail monotonicity failed for z >= 2"

    def F_of_z3(w):
        return sum(
            pi * hj * min(xi, xj * w)
            for xi, pi in zip(xs, dp)
            for xj, hj in zip(xs, dh)
        )

    # Verify value at z = 2 is >= J (hence entire tail z >= 2 is >= J)
    val_at_2 = 2 * F_of_z3(R(8)) - 2 * H / 3 + k / 3 - 16 * ell + 64 * c6
    assert val_at_2 >= J

    # Partition [0, 2] and verify chord lower bound in w = z^3 (valid since F(z^2) is concave in z^3)
    knots = (
        [R(i, 20) for i in range(0, 14)]
        + [R(i, 100) for i in range(70, 136)]
        + [R(i, 20) for i in range(28, 41)]
    )
    knots = sorted(set(knots))
    assert knots[0] == 0 and knots[-1] == 2

    panels = 0
    max_depth = 0

    def check_panel(a, b, depth):
        nonlocal panels, max_depth
        wa, wb = a**3, b**3
        Fa, Fb = F_of_z3(wa), F_of_z3(wb)
        slope = (Fb - Fa) / (wb - wa)
        intercept = Fa - slope * wa
        poly = [
            2 * intercept - 2 * H / 3 + k / 3 - J,
            R(0),
            R(0),
            2 * slope,
            -ell,
            R(0),
            c6,
        ]
        bern = polar_q(poly, a, b)
        if all(c >= 0 for c in bern):
            panels += 1
            max_depth = max(max_depth, depth)
            return
        assert depth < 12, f"Groups verification failed on [{a}, {b}]"
        mid = (a + b) / 2
        check_panel(a, mid, depth + 1)
        check_panel(mid, b, depth + 1)

    for a, b in zip(knots, knots[1:]):
        check_panel(a, b, 0)

    print(
        f"Groups 3D: k={k}, J={J} ({float(J):.6f}), {len(steps)} steps, "
        f"{panels} exact panels (max depth {max_depth})."
    )
    return k, J


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    certify()
