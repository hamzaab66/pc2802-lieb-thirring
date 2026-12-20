"""Rigorous Arb Taylor-ball verification of the 1D Matrix Nash Fourier minorant.

Verifies for all real xi that:
    xi^2 + 2 sin(L xi) / xi - sum_j w_j cos(t_j xi) >= kappa,
where L = span, 0 < t_j <= L, w_j > 0 are exact rationals in data/nash.json.
"""

import json
from math import factorial, isqrt
from pathlib import Path
from flint import arb, arb_mat, ctx, fmpq as R

DATA = Path(__file__).resolve().parent.parent / "data"


def parse_rat(s):
    if "/" in s:
        return R(s)
    if "." in s:
        a, b = s.split(".")
        return R(int(a + b), 10 ** len(b))
    return R(int(s))


def certify(file=DATA / "nash.json"):
    d = json.loads(Path(file).read_text())
    ctx.prec = 150
    span = d["span"]
    scale = d["scale"]
    assert type(span) is int and span > 0
    assert type(scale) is int and scale > 0
    kappa = parse_rat(str(d["kappa"]))
    assert 3 < kappa < 4
    assert all(type(z) is int for row in d["atoms"] for z in row)
    points = [(R(t, scale), R(w, scale)) for t, w in d["atoms"]]
    assert len(points) > 0 and all(0 < t <= span and w > 0 for t, w in points)

    total_w = sum(w for _, w in points)
    # Tail bound for |xi| >= limit: xi^2 - 2/|xi| - total_w > kappa
    limit = 1 + isqrt(2 * span + 8)
    while limit**2 - R(2, limit) - total_w <= kappa:
        limit += 1
    assert limit**2 - R(2, limit) - total_w > kappa

    # On [0, limit], partition into N = span * limit panels of half-width h = 1/(2*span).
    order = 12
    h = R(1, 2 * span)
    rem = (2 * span + total_w) * (h * span) ** order / factorial(order)
    assert rem < R(1, 10**9)

    N = span * limit
    factors = arb_mat(
        [
            [
                w * (-1) ** ((j + 1) // 2) * (t * h) ** j / factorial(j)
                for j in range(order)
            ]
            for t, w in points
        ]
    )
    tvec = [arb(t * h) for t, _ in points]
    leaves = 0
    max_depth = 0
    smallest = arb(limit**2)

    def check_panel(a, k, l):
        nonlocal leaves, max_depth, smallest
        u = arb(R(l, 2**k), R(1, 2**k))
        v = a[-1]
        for c in reversed(a[:-1]):
            v = c + u * v
        v -= arb(rem)
        if v > kappa:
            leaves += 1
            max_depth = max(max_depth, k)
            smallest = smallest.min(v.lower())
            return
        assert k < 30, ("Nash verification failed", k, l, v)
        check_panel(a, k + 1, 2 * l - 1)
        check_panel(a, k + 1, 2 * l + 1)

    for start in range(0, N, 32):
        batch = range(start, min(start + 32, N))
        trig = [[(t * (2 * i + 1)).sin_cos() for t in tvec] for i in batch]
        sine = arb_mat([[v[0] for v in row] for row in trig]) * factors
        cosine = arb_mat([[v[1] for v in row] for row in trig]) * factors
        for row, i in enumerate(batch):
            c = arb((2 * i + 1) * h)
            sn, cs = (span * c).sin_cos()
            cycle = (sn, cs, -sn, -cs)
            prev = arb(0)
            a = []
            for j in range(order):
                prev = (
                    2 * cycle[j % 4] * arb((span * h) ** j / factorial(j))
                    - arb(h) * prev
                ) / c
                a.append(prev - (sine if j % 2 else cosine)[row, j])
            a[0] += c * c
            a[1] += 2 * c * arb(h)
            a[2] += arb(h * h)
            check_panel(a, 0, 0)

    assert smallest > kappa
    kappa_cl = R(6, 5) * (R(3, 2) * arb.pi()) ** R(2, 3)
    r_N = (kappa_cl / arb(kappa)) ** R(3, 2)
    print(
        f"Nash 1D: span={span}, {len(points)} atoms, cutoff={limit}, "
        f"{leaves} leaves (max depth {max_depth}), certified kappa={kappa} "
        f"({float(kappa):.8f}), r_N={r_N.str(12)}."
    )
    return kappa


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    certify()
