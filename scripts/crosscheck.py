"""Independent numerical and Monte Carlo cross-checks of all analytical lemmas in PC-2802.

These numerical checks do NOT enter the certified proof (which runs strictly in
exact integer/rational + Arb ball arithmetic via verify.py); they serve as an
independent sanity check on every analytic identity, constant, and sign.
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_gegenbauer, eval_legendre, erfc
from flint import fmpq as R

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def test_equatorial_restriction_positivity():
    print("[1] Checking Equatorial Restriction Positivity Lemma (d = 3, 4, 5, 6, 8, 10)...")
    for d in [3, 4, 5, 6, 8, 10]:
        nu = (d - 2) / 2.0
        for m in range(1, 16, 2):
            c_norm = eval_gegenbauer(m, nu, 1.0)
            val, _ = quad(lambda phi: (2.0 / math.pi) * (phi / math.sin(phi)) * (eval_gegenbauer(m, nu, math.cos(phi)) / c_norm), 0.0, math.pi / 2.0, limit=100)
            if m == 1:
                assert abs(val - math.log(2.0)) < 1e-12, f"d={d} m=1 mismatch: {val}"
            else:
                assert val > 0.0, f"d={d} m={m} not positive: {val}"
            # Also check Legendre expansion coefficients c_{m,k}^{(d)} >= 0
            for k in range(1, m + 1, 2):
                ck, _ = quad(
                    lambda t: 0.5 * (2 * k + 1) * (eval_gegenbauer(m, nu, t) / c_norm) * eval_legendre(k, t),
                    -1.0, 1.0, limit=100,
                )
                assert ck >= -1e-12, f"Negative connection coeff d={d}, m={m}, k={k}: {ck}"
    print("    PASSED: lambda_1^(d) = log 2, all odd lambda_m^(d) > 0, all c_{m,k}^(d) >= 0.")


def test_s1_alternating_harmonic():
    print("[2] Checking S^1 Alternating-Harmonic-Tail Lemma (d = 2)...")
    lam = math.log(2.0)
    vals = [lam]
    for k in range(1, 15):
        lam += ((-1) ** k) / k
        m = 2 * k + 1
        q, _ = quad(lambda phi: (2.0 / math.pi) * (phi / math.sin(phi)) * math.cos(m * phi), 0.0, math.pi / 2.0, limit=200)
        assert abs(q - lam) < 1e-10, f"S^1 m={m} mismatch: {q} vs {lam}"
        vals.append(q)
    assert abs(min(vals) - (math.log(2.0) - 1.0)) < 1e-10
    print("    PASSED: lambda_{2k+1}^(2) = log 2 + sum_{j=1}^k (-1)^j/j, min = log 2 - 1.")


def test_grassmannian_2plane_plancherel():
    print("[3] Checking Grassmannian 2-plane Plancherel identity E_P int_P tr(M_P^2) = D_d/(2 pi)...")
    # Test on explicit isotropic Gaussian u(x) = (2 a / pi)^{d/4} exp(-a |x|^2) with a = 1 (N = 1)!
    # For u(x) = (2/pi)^{d/4} exp(-|x|^2):
    #   Q(x) = rho(x) = (2/pi)^{d/2} exp(-2|x|^2), int rho = 1.
    #   F(k) = hat{Q}(k) = exp(-|k|^2 / 8).
    #   D_d = (1/|S^{d-1}|) int |F(k)|^2 / |k|^{d-2} dk = int_0^inf r * exp(-r^2/4) dr = 2.0 (INDEPENDENT OF d!!).
    #   On any 2-plane P, M_P(y) = int_{P^perp} rho(y+z) dz = (2/pi) exp(-2|y|^2).
    #   int_P M_P(y)^2 dy = (4/pi^2) * (pi / 4) = 1 / pi = 2.0 / (2 pi) = D_d / (2 pi)!!
    for d in [3, 4, 5, 6]:
        # Verify by 1D radial integration
        D_d, _ = quad(lambda r: r * math.exp(-r * r / 4.0), 0.0, 20.0)
        int_MP2 = (4.0 / (math.pi**2)) * (math.pi / 4.0)
        assert abs(int_MP2 - D_d / (2.0 * math.pi)) < 1e-12
    # Also test anisotropic Gaussian Q(x) = prod_j sqrt(2 a_j / pi) exp(-2 a_j x_j^2) in d = 4 via Monte Carlo over Gr(2, 4)!
    rng = np.random.default_rng(7)
    a = np.array([1.0, 2.3, 0.7, 1.5])
    # Exact D_4 = (1 / |S^3|) int_{R^4} exp(-sum k_j^2/(4 a_j)) / |k|^2 dk
    # In spherical coords k = r e: int_0^inf r exp(-r^2 sum e_j^2/(4 a_j)) dr = 2 / sum(e_j^2 / a_j)!
    n_mc = 100000
    e_s = rng.normal(size=(n_mc, 4))
    e_s /= np.linalg.norm(e_s, axis=1, keepdims=True)
    D_4_mc = float(np.mean(2.0 / np.sum(e_s**2 / a[None, :], axis=1)))
    # Random 2-planes P in Gr(2, 4): orthonormal columns V (4 x 2)
    # On P, hat{M_P}(xi) = exp(-xi^T (V^T diag(1/(8a)) V) xi), so int_P |hat{M_P}|^2 dxi/(2pi)^2 = 1/(4pi * sqrt(det(V^T diag(1/(4a)) V)))!
    vals_P = []
    for _ in range(25000):
        Z = rng.normal(size=(4, 2))
        V, _ = np.linalg.qr(Z)
        G_mat = V.T @ (V / (4.0 * a[:, None]))
        det_G = G_mat[0, 0] * G_mat[1, 1] - G_mat[0, 1] ** 2
        vals_P.append(1.0 / (4.0 * math.pi * math.sqrt(det_G)))
    lhs_mc = float(np.mean(vals_P))
    rhs_mc = D_4_mc / (2.0 * math.pi)
    rel_err = abs(lhs_mc - rhs_mc) / rhs_mc
    assert rel_err < 0.015, f"Gr(2,4) Plancherel mismatch: {lhs_mc} vs {rhs_mc}"
    print(f"    PASSED: Gr(2,4) anisotropic MC LHS={lhs_mc:.5f}, D_4/(2 pi)={rhs_mc:.5f} (rel err {rel_err:.4f}).")


def test_lognormal_and_gamma_occupation():
    print("[4] Checking Log-Normal and Gamma Q_d occupation formulas via Monte Carlo...")
    rng = np.random.default_rng(19)
    for d, v in [(2, 0.14), (4, 0.08), (10, 0.015)]:
        N = 400000
        X = rng.normal(0.0, math.sqrt(v), size=N)
        Y = rng.normal(0.0, math.sqrt(v), size=N)
        md = math.exp(0.5 * d * d * v)
        # Check D0 ratio m_{d+2} / m_d^{(d+2)/d} = exp((d+2)*v)
        emp_ratio = float(np.mean(np.exp((d + 2) * X))) / (md ** ((d + 2) / d))
        exact_ratio = math.exp((d + 2) * v)
        assert abs(emp_ratio - exact_ratio) / exact_ratio < 0.02
        # Check theta_d(v) = E[exp(d*min(X,Y)) * 0.5*(a0*exp(-(X+Y)/3) + a0^{-1}*exp((X+Y)/3))] / m_d
        # Wait: exact optimal a0 = exp(d*v/3) gives E[+] = E[-] = exp(d^2 v/4 + v/9) * E[exp(-d|Z|)]!
        a0 = math.exp(d * v / 3.0)
        wW = a0 * np.exp(-(X + Y) / 3.0)
        emp_theta = float(np.mean(np.exp(d * np.minimum(X, Y)) * 0.5 * (wW + 1.0 / wW))) / md
        exact_theta = math.exp(v / 9.0) * float(erfc(d * math.sqrt(v) / 2.0))
        assert abs(emp_theta - exact_theta) / exact_theta < 0.02, f"d={d}: {emp_theta} vs {exact_theta}"
    print("    PASSED: Log-Normal moments and theta_d(v) = exp(v/9)*erfc(d*sqrt(v)/2) match MC.")


def test_cubic_inequalities_random_matrices():
    print("[5] Checking cubic trace inequalities on 3,000 random noncommuting matrices...")
    rng = np.random.default_rng(99)
    c3d = json.loads((DATA / "cubic_3d.json").read_text())
    nogap = json.loads((DATA / "cubic_nogap.json").read_text())
    tests = [(float(R(c3d["alpha"])), float(R(c3d["d0"])), float(R(c3d["c2"])))]
    for e in nogap:
        tests.append((float(R(e["alpha"])), float(R(e["d0"])), float(R(e["c2"]))))
    # Also test our 3-line pure-algebra bound c2 = 9/(2*alpha) + d0!
    tests.append((0.45, 0.45, 4.5 / 0.45 + 0.45))
    tests.append((1.0, 1.0, 5.5))

    min_margin = 1e9
    for _ in range(3000):
        n = int(rng.choice([2, 3, 4]))
        r = int(rng.integers(1, n))
        U1, _ = np.linalg.qr(rng.normal(size=(n, n)))
        d1 = np.exp(rng.uniform(-3.0, 3.0, size=n))
        W = U1 @ np.diag(d1) @ U1.T
        Wsqrt = U1 @ np.diag(np.sqrt(d1)) @ U1.T
        U2, _ = np.linalg.qr(rng.normal(size=(n, n)))
        q_eigs = rng.uniform(0.0, 1.0, size=n)
        q_unit = U2 @ np.diag(q_eigs) @ U2.T
        P = np.zeros((n, n))
        P[:r, :r] = np.eye(r)
        A = Wsqrt @ P @ Wsqrt
        SW = np.trace(W @ W @ W @ P)
        DeltaW = SW - np.trace(A @ A @ A)
        for alpha, d0, c2 in tests:
            Q = d0 * q_unit
            Y = Wsqrt @ Q @ Wsqrt
            AY = A + Y
            lhs = np.trace(AY @ AY @ AY)
            rhs = SW - (1.0 - alpha) * DeltaW + 3.0 * np.trace(W @ W @ W @ Q) + c2 * np.trace(W @ Y @ Y)
            margin = (rhs - lhs) / (np.trace(W @ W @ W) + 1e-15)
            assert margin >= -1e-11, f"Cubic violation: {(alpha, d0, c2)} margin={margin}"
            min_margin = min(min_margin, margin)
    print(f"    PASSED: 3,000 random matrix triples x {len(tests)} lemmas, min normalized margin = {min_margin:.3e}.")


def test_townes_quadrature():
    print("[6] Checking 6-Gaussian 2D Townes trial integrals against radial numerical quadrature...")
    raw = json.loads((DATA / "townes_2d.json").read_text())
    den = raw["den"]
    cs = [c / den for c in raw["coeffs"]]
    as_ = [a / den for a in raw["exponents"]]

    def u(r):
        return sum(c * math.exp(-a * r * r) for c, a in zip(cs, as_))

    def du(r):
        return sum(-2.0 * c * a * r * math.exp(-a * r * r) for c, a in zip(cs, as_))

    I2_q, _ = quad(lambda r: 2.0 * math.pi * r * (u(r) ** 2), 0.0, 20.0, limit=200)
    IG_q, _ = quad(lambda r: 2.0 * math.pi * r * (du(r) ** 2), 0.0, 20.0, limit=200)
    I4_q, _ = quad(lambda r: 2.0 * math.pi * r * (u(r) ** 4), 0.0, 20.0, limit=200)
    K_q = (IG_q * I2_q) / I4_q
    R_q = 2.0 * math.pi / K_q
    assert abs(K_q - 5.85044853582) < 1e-9
    assert abs(R_q - 1.07396642646) < 1e-9
    print(f"    PASSED: radial quadrature K_2^(1) <= {K_q:.10f}, R_2^(1) >= {R_q:.10f}.")


if __name__ == "__main__":
    test_equatorial_restriction_positivity()
    test_s1_alternating_harmonic()
    test_grassmannian_2plane_plancherel()
    test_lognormal_and_gamma_occupation()
    test_cubic_inequalities_random_matrices()
    test_townes_quadrature()
    print("\nALL INDEPENDENT ANALYTICAL & NUMERICAL CROSS-CHECKS PASSED!")
