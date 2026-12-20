"""Exact piecewise-quadratic majorant D_ang(r) for the acute-triangle angular integral.

Adapted from Jinbo Zhang (Physics Commons PC-579, #804, Apache 2.0). Certifies
that for EVERY dimension d >= 2:
    2 <Z, G_d Z> <= L_0 * E_e int_0^inf t sum_i D_ang(r_i(t)) dt,
where L_0 = 6931471805599 / 10^13 < log(2).
"""

import json
from functools import lru_cache
from pathlib import Path
from flint import arb, fmpq as R
from lens import weights

DATA = Path(__file__).resolve().parent.parent / "data"
G = 10**12
U = 10**18
S = 10**22
L0 = R(6931471805599, 10**13)
SYMBOLS = ".0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"


@lru_cache(maxsize=4)
def geometry(n, lam):
    cells = list(weights(n, R(lam), 22))
    excess = sum(row[0] for _, row in cells) - 3 * S * arb(R(4, 3)).log()
    assert 0 < excess < 2 * len(cells)
    print(f"Lens: lam={lam}, n={n}, {len(cells)} cells, doubled area=1/2 verified.")
    return cells


def rates(symbol, den):
    a = SYMBOLS.index(symbol) - 1
    if a < 0:
        return U, 0, 0
    return 0, (U // den) * a, (U * den + den + a - 1) // (den + a)


def program(z, seq, den):
    n = len(z) - 1
    assert len(seq) == n
    c, b, h = ([0] * (n + 1) for _ in range(3))
    v = [rates(s, den) for s in seq]
    for k in reversed(range(n)):
        dc, db, dh = v[k]
        length = z[k] - z[k + 1]
        c[k] = c[k + 1] + length * dc
        b[k] = b[k + 1] + length * db
        h[k] = h[k + 1] + length * dh
    return c, b, h, v


def profile(entry):
    n = entry["n"]
    den = entry["den"]
    assert type(den) is int and den > 0 and U % den == 0
    assert type(n) is int and n >= 3
    z = entry["heights"]
    assert len(z) == n + 1 and z[0] == G and 0 < z[-1] < G
    assert all(type(a) is int for a in z) and all(a >= b for a, b in zip(z, z[1:]))
    epsilon = z[-1]
    cells = geometry(n, entry["lambda"])
    ids = entry["ids"]
    assert len(ids) == len(cells)
    table = [program(z, s, den) for s in entry["patterns"]]
    linear = [0] * n
    quad = [0] * n
    for idx, ((i, j, k, h), (A, X, Y, D)) in zip(ids, cells):
        assert type(idx) is int and 0 <= idx < len(table)
        c, b, H, slopes = table[idx]
        for s, (dc, db, dh) in enumerate(slopes):
            if z[s] == z[s + 1]:
                continue
            p = max(s - i, 0)
            q = max(s - j, 0)
            P = min(s + i + 1, n)
            Q = min(s + j + 1, n)
            r = min(s + k + 1, n)
            R0 = max(s - k, 0)
            v = min(s + h + 1, n)
            V = max(s - h, 0)
            linear[s] += (
                4 * A * (z[p] - epsilon) * (z[q] - epsilon) * dc
                + 4 * X * (z[r] - epsilon) * c[P]
                + 4 * Y * (z[R0] - epsilon) * c[Q]
                + 4 * A * z[q] ** 2 * db
                + A * (G + z[v]) * ((G - z[s + 1]) * dh + H[s + 1])
                + D * (G + z[V]) * H[V]
            )
            quad[s] += G * (4 * Y * b[Q] + A * (G + z[v]) * dh)

    denom = 4 * S * G**4 * U
    loss = 8 * epsilon * (denom // G**3)
    a = b = 0
    c = loss
    yield 0, (a, b, c)
    for s in reversed(range(n)):
        x = z[s + 1]
        if x == z[s]:
            continue
        v = a + x * (b + x * c)
        b = linear[s] * G
        c = loss + quad[s]
        a = v - x * (b + x * c)
        yield x, (a, b, c)


def combine(entries):
    jumps = {}
    total = 0
    for entry in entries:
        w = entry["weight"]
        assert type(w) is int and w > 0
        total += w
        prev = (0, 0, 0)
        for x, triple in profile(entry):
            vals = jumps.setdefault(x, [0] * 3)
            for j in range(3):
                vals[j] += w * (triple[j] - prev[j])
            prev = triple
    assert total > 0 and arb(L0) < arb(2).log()
    scale = 4 * S * G**4 * U * total * L0
    knots = sorted(jumps)
    assert knots[0] == 0 and knots[-1] < G
    parts = []
    a = b = c = 0
    for x in knots:
        A, B, C = jumps[x]
        assert A + x * (B + x * C) == 0
        a += A
        b += B
        c += C
        assert b >= 0 and c >= 0
        parts.append((a, b, c))
    assert parts[0][0] == parts[0][1] == 0
    return knots, parts, scale
