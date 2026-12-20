#!/usr/bin/env python3
"""Top-level rigorous verifier for Physics Commons PC-2802 submission.

Run with:
    python3 -I -B verify.py

Uses exact integer/rational arithmetic and Arb ball arithmetic (python-flint)
with assertions enabled and zero numerical optimization inside the verifier.
Verifies all theorems in paper/article.tex across every dimension d >= 2:
  - Theorem 1.1(a): 2D global operator-valued bound R_{1,2}^{op} <= 1.137973
  - Theorem 1.1(b): Exact 2D Lieb-Thirring conjecture on 0 <= u <= 3/50 (all N >= 1)
  - Theorem 1.2:    Improved 3D global bound R_{1,3} <= 1.123871 (beating #804's 1.123895)
  - Theorem 1.3(a): Universal decreasing bound R_d <= r_N R_X (1 - u/(9(d-2)))^((d-2)/2)
  - Theorem 1.3(b): Explicit certified bounds for all 4 <= d <= 20 (starting R_{1,4} <= 1.12601)
  - Theorem 1.3(c): Universal all-d closure R_{1,d} <= r_N R_X exp(-1/(72 d)) for ALL d >= 3
"""

import sys
import time
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so all verification assertions are active.")

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "proof"))

from flint import fmpq as R  # noqa: E402
import refl  # noqa: E402
import nash  # noqa: E402
import tilt  # noqa: E402
import cubic  # noqa: E402
import groups  # noqa: E402
import townes  # noqa: E402
import combine_all  # noqa: E402


def main():
    t0 = time.time()
    print("=" * 78)
    print("PC-2802 RIGOROUS VERIFICATION (python-flint exact + Arb interval arithmetic)")
    print("=" * 78)

    print("\n[1/7] Verifying 2D Townes 6-Gaussian exact rational trial bound...")
    R_townes_lo, _ = townes.certify()

    print("\n[2/7] Verifying freshly certified noncommutative cubic SOS Gram matrices...")
    cubic_3d = cubic.certify_3d()
    cubic_nogap = cubic.certify_nogap()

    print("\n[3/7] Verifying freshly certified 3D scale-distribution (groups) step function...")
    groups_3d = groups.certify()

    print("\n[4/7] Verifying 3D three-piece tilted rectangle moment estimate...")
    tilt_res = tilt.certify()

    print("\n[5/7] Verifying 1D Matrix Nash Fourier cosine-sum minorant...")
    kappa = nash.certify()

    print("\n[6/7] Verifying collinear reflection & angular exchange (all d >= 3 + 2D S^1 absorption)...")
    rx, r2_op, _ = refl.certify_all_dimensions()

    print("\n[7/7] Assembling all theorems across d = 2, 3, 4..20, and all d >= 21...")
    pivot_3d = R(1774968, 10000000)
    target_3d = R(1123871, 1000000)
    combine_all.certify_all(
        rx=rx,
        r2_op=r2_op,
        kappa=kappa,
        tilt_res=tilt_res,
        cubic_3d=cubic_3d,
        cubic_nogap=cubic_nogap,
        groups_3d=groups_3d,
        R_townes_lo=R_townes_lo,
        pivot_3d=pivot_3d,
        target_3d=target_3d,
    )

    elapsed = time.time() - t0
    print("=" * 78)
    print(f"VERIFICATION COMPLETE: ALL CHECKS PASSED in {elapsed:.1f}s.")
    print("=" * 78)


if __name__ == "__main__":
    main()
