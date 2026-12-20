"""Exact verification of noncommutative cubic trace inequalities.

For a finite-rank projection P, trace-class 0 <= Q <= d_0 I, and bounded positive W:
    a = W^{1/2},  A = a P a,  Y = a Q a,  S_W = Tr(W^3 P),  Delta_W = S_W - Tr(A^3),
certifies:
    Tr(A + Y)^3 <= S_W - (1 - alpha) Delta_W + 3 Tr(W^3 Q) + c_2 Tr(W Y^2).

Every Gram matrix is verified strictly positive definite via the exact integer
characteristic polynomial of (-G), and every cyclic word orbit residual is
verified to be identically zero in exact integer arithmetic.
"""

import json
from collections import defaultdict
from pathlib import Path
from flint import fmpq as R, fmpz_mat

DATA = Path(__file__).resolve().parent.parent / "data"

WEIGHT_EXPANSIONS = {
    "p": [(1, "p")],
    "1-p": [(1, ""), (-1, "p")],
    "q": [(1, "q")],
    "1-q": [(1, ""), (-1, "q")],
}


def canonical_word(s):
    """Reduce adjacent p^2 -> p (including cyclically) and canonicalize under
    cyclic shifts and reversal, anchored at a leading 'w'."""
    w = list(s)
    changed = True
    while changed:
        changed = False
        out = []
        for ch in w:
            if out and out[-1] == "p" and ch == "p":
                changed = True
            else:
                out.append(ch)
        w = out
        if len(w) >= 2 and w[0] == "p" and w[-1] == "p":
            w.pop()
            changed = True
    s = "".join(w)
    cands = [
        u[i:] + u[:i]
        for u in (s, s[::-1])
        for i in range(len(u))
        if (u[i:] + u[:i])[0] == "w"
    ]
    assert cands, f"Word without 'w': {s}"
    return min(cands)


def check_pd(packed):
    """Verify exact strict positive definiteness of a packed lower-triangular
    symmetric integer matrix via det(t I + M) > 0 for all t >= 0."""
    n = len(packed)
    assert n >= 1 and all(len(row) == i + 1 for i, row in enumerate(packed))
    assert all(type(v) is int for row in packed for v in row)
    M = [
        [packed[i][j] if j <= i else packed[j][i] for j in range(n)]
        for i in range(n)
    ]
    coeffs = (-fmpz_mat(M)).charpoly().coeffs()
    assert all(c > 0 for c in coeffs), "Gram matrix is not strictly positive definite"
    return M


def verify_entry(entry):
    alpha = R(entry["alpha"])
    d0 = R(entry["d0"])
    c2 = R(entry["c2"])
    den = entry["den"]
    assert 0 < alpha <= 1 and d0 > 0 and c2 > 0
    assert type(den) is int and den > 0

    # Target difference (RHS - LHS) in terms of p = P, q = Q/d_0, w = W:
    #   alpha*(w^3 p - (wp)^3) + 3*d0*(w^3 q - wpwpwq) - 3*d0^2*(wpwqwq)
    #   - d0^3*(wq)^3 + c2*d0^2*(w^2 q w q)
    target = defaultdict(lambda: R(0))
    target[canonical_word("wwwp")] += alpha
    target[canonical_word("wpwpwp")] -= alpha
    target[canonical_word("wwwq")] += 3 * d0
    target[canonical_word("wpwpwq")] -= 3 * d0
    target[canonical_word("wpwqwq")] -= 3 * d0 * d0
    target[canonical_word("wqwqwq")] -= d0**3
    target[canonical_word("wwqwq")] += c2 * d0 * d0

    residual = defaultdict(int)
    for w, qv in target.items():
        scaled = qv * den
        assert scaled.denominator == 1, f"Non-integer scaled target for {w}: {scaled}"
        residual[w] += int(scaled)

    sizes = []
    for block in entry["blocks"]:
        weight = block["weight"]
        assert weight in WEIGHT_EXPANSIONS
        complement = weight in ("1-p", "1-q")
        basis = block["basis"]
        M = check_pd(block["gram"])
        m = len(basis)
        assert len(M) == m
        sizes.append(m)

        # Trace-class guard: for complement weights (1-p or 1-q), every monomial
        # in every basis vector M_i must contain at least one 'p' or 'q' so
        # w M_i^* B M_j is trace class in infinite-dimensional L^2.
        for row in basis:
            assert row
            for coeff, u, v in row:
                assert type(coeff) is int and set(u + v) <= {"p", "q"}
                if complement:
                    assert len(u) + len(v) >= 1, (
                        f"Trace-class violation in complement block {weight}"
                    )

        b_exp = WEIGHT_EXPANSIONS[weight]
        for i in range(m):
            for j in range(i, m):
                g_ij = M[i][j]
                if not g_ij:
                    continue
                mult = g_ij if i == j else 2 * g_ij
                for ci, ui, vi in basis[i]:
                    for cj, uj, vj in basis[j]:
                        prod_c = mult * ci * cj
                        for sgn, bch in b_exp:
                            w = canonical_word(
                                "w" + vi[::-1] + "w" + ui[::-1] + bch + uj + "w" + vj
                            )
                            residual[w] -= prod_c * sgn

    nonzero = {w: v for w, v in residual.items() if v != 0}
    assert not nonzero, f"Nonzero orbit residuals: {nonzero}"
    return alpha, d0, c2, sizes, len(residual)


def certify_3d(root=DATA):
    entry = json.loads((root / "cubic_3d.json").read_text())
    alpha, d0, c2, sizes, n_orb = verify_entry(entry)
    print(
        f"Cubic 3D: alpha={alpha}, d0={d0}, c2={c2} ({float(c2):.5f}), "
        f"blocks={sizes} strictly PD, {n_orb} orbits exact zero."
    )
    return alpha, d0, c2


def certify_nogap(root=DATA):
    entries = json.loads((root / "cubic_nogap.json").read_text())
    out = {}
    for entry in entries:
        alpha, d0, c2, sizes, n_orb = verify_entry(entry)
        assert alpha == 1
        out[d0] = c2
    print(
        f"Cubic no-gap (alpha=1): certified {len(out)} d0 values "
        f"{[str(k) for k in sorted(out)]}, all blocks strictly PD, all orbits exact zero."
    )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    certify_3d()
    certify_nogap()
