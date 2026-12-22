# Work Log — Physics Commons `PC-2802`

Problem: `PC-2802` — *Sharp constant in the fermionic kinetic-energy inequality ($\gamma = 1$ Lieb–Thirring conjecture)*
Tier: `grand_challenge` | Field: `mathematical_physics`
Repository directory: `pc2802-lieb-thirring/`

---

## Phase 1: Problem Selection & Prior-Art Survey

- Read `https://openrsi.foundation/openrsi-physics/join.txt` and surveyed `data/commons_founding.json`, `data/commons.json`, and `data/commons_contributions.json`.
- Checked existing GitHub issues on `OpenRSI-Foundation/physics-commons`:
  - `PC-2802` had `0` prior issues and `0` prior accepted solutions.
  - Related 3D problem `PC-579` had an accepted solution (`#804`, Jinbo Zhang, 14 Dec 2026) proving $R_{1,3} \le 1.123895$, building on Ali Uyar (`doi:10.5281/zenodo.25121253`, $R_{1,3} < 1.1299712$ and $R_{1,2}^{\mathrm{op}} \le 1.14291$) and Read & Schulz (`arXiv:2609.10478v2`, $K_1 = \pi^2/4$ and $R_{1,d} \le 2/\sqrt{3} \approx 1.1547005$ for all $d \ge 2$).
- Identified three major open targets within `PC-2802` *(see Phase 5 below for the corrected literature baselines after review)*:
  1. **Every higher dimension $d \ge 4$:** Initially surveyed against Read–Schulz's $2/\sqrt{3} \approx 1.1547005$ *(corrected in Phase 5 to the concurrent lifted baseline $1.14291$ from Uyar's Eq. (14) via Laptev–Weidl / Schimmer dimension lifting)*.
  2. **Dimension $d = 2$:** Global operator-valued bound stood at $1.14291$ (Uyar), and aimed to prove the exact conjectured Townes constant $K_2^{(1)}$ on a macroscopic low-$u$ regime *(Phase 5 acknowledges Seiringer–Solovej 2023 already implied $u \le 0.001$; our Theorem 1.1(b) extends this $60\times$ to $u \le 0.06$)*.
  3. **Dimension $d = 3$:** Could Zhang's `1.123895` be strictly improved by tightening the noncommutative cubic SOS certificate, scale-distribution (`groups`) step function, and 1D Matrix Nash minorant?

---

## Phase 2: Analytical Derivations, Dead Ends & Breakthroughs

### Dead Ends & Course Corrections (Recorded Honestly)
1. **Mercedes-Benz 3-soliton / directional frame tests:** Explored discrete 3-ray frames in 2D to beat $R_{1,2}^{\mathrm{op}}$ directly; found isotropic angular averaging with exact Fourier kernel diagonalization is strictly tighter and cleaner.
2. **Higher-moment $\gamma > 3/2$ slicing & naive $h_y = \rho_y H$ ansatz:** Tested whether bypassing the cubic intermediate via $\gamma > 3/2$ or direct density scaling improves $d \ge 4$; the nonlinear $W$ retention failed to telescope cleanly.
3. **Laptev–Weidl operator-valued lifting for general-$d$ Bound 1 (CRITICAL BUG CAUGHT):** Initially considered lifting the 1D Matrix Nash bound into $d-2$ dimensions via Laptev–Weidl to obtain $\sqrt{1 - u/9}$. Caught the flaw before writing any proof: Laptev–Weidl requires linear trace bounds and **cannot** carry the nonlinear Hoffmann–Ostenhof gradient term $-\frac{1}{9} W$.
   - **Fix:** Re-derived Bound 1 completely from first principles with ZERO Laptev–Weidl, using our **Inductive Gradient-Retaining Slicing Lemma** (alternating the 1D cubic occupation inequality with Aizenman–Lieb Beta integration, applying pointwise Cauchy–Schwarz on $W_{x_m}$) together with the **Grassmannian 2-Plane Plancherel Identity** $\mathbb{E}_{P \in \mathrm{Gr}(2,d)}\int_P \mathrm{tr}(M_P(y)^2)\,dy = \mathcal{D}_d/(2\pi)$. This yielded the airtight universal bound
     $$\mathcal{R}_d(\{u_n\}) \le r_N R_X \left(1 - \frac{u}{9(d-2)}\right)^{\frac{d-2}{2}} \le r_N R_X e^{-u/18} \qquad (\forall\, d \ge 3).$$
4. **All-$d \ge 21$ asymptotic closure:** First attempt using coarse $e^{-x} \ge 1 - x$ and elementary $c_2 = 11/2$ gave $R_{2,0}^{\mathrm{up}} = 1.1355 > 1.1351$ (failed to close).
   - **Fix:** Retained the 2nd-order alternating Taylor bound on $Y - D_0$ and used our single already-certified SOS certificate `cubic_nogap[1]` ($c_2 = 8001/2000$), giving $R_{2,0}^{\mathrm{up}} \approx 1.1195 < 1.1351$ and closing EVERY dimension $d \ge 21$ (hence all $d \ge 3$) with $R_{1,d} \le r_N R_X e^{-1/(72 d)} \le r_N R_X (1 - 1/(73 d))$.

### Key Analytical Breakthroughs
1. **Equatorial Restriction Positivity Lemma ($d \ge 3$):** Restricting the $S^{d-1}$ spherical harmonic reproducing kernel $P_m^{(d)}(\langle e, e'\rangle)$ to an equatorial $S^2 \subset S^{d-1}$ immediately proves $c_{m,k}^{(d)} \ge 0$ in its Legendre expansion, hence $\lambda_m^{(d)} = \sum_{k\text{ odd}} c_{m,k}^{(d)} \lambda_k^{(3)} \ge 0$ and $\mathcal{G}_d \ge (\log 2)\Pi_1$ for **every $d \ge 3$**. Cross-checked numerically by quadrature for $d = 3, 4, 5, 6, 8, 10$ (`scripts/crosscheck.py`).
2. **$S^1$ Alternating-Harmonic-Tail Lemma & Direct Absorption ($d = 2$):** Proved $\lambda_{2k+1}^{(2)} - \lambda_{2k-1}^{(2)} = (-1)^k/k$, hence $\min_{m\in\mathbb{Z}}\lambda_m^{(2)} = \lambda_3^{(2)} = \log 2 - 1$ and $\mathcal{G}_2 + (1-\log 2)I \ge \Pi_1$. Since $2\|Z\|^2 = \overline{H} = 2\mathcal{I}(K(0,0,0)) \ge 0$, absorbing the $(1-\log 2)$ shift directly into the Read–Schulz weight $c_2 = c_3 + \frac{4}{3}(1-L_0)j_2$ with $j_2 = j_3/L_0$, $v_2 = 24415625/10^8$, and $\theta_2 = v_2^2/j_2 + 10^{-12}$ certified **$R_{1,2}^{\mathrm{op}} \le 1137973/1000000 = 1.137973$**.
3. **Dimension-Independent Acute-Triangle Reduction ($d \ge 2$):** Verified cancellation of $|S^{d-2}|, |S^{d-1}|, \eta^{d-2}$ and $d$-independent radial rescaling Jacobian $a^{-d} a^{d-2} = a^{-2}$ in $d\mu_d(k) = dk/(|S^{d-1}||k|^{d-2})$, extending the collinear + lens exchange bound $T/d \ge \mathcal{D}_d/(2 R_X)$ ($R_X = 28377693/25000000$) to **all $d \ge 3$**.
4. **Exact $u = 1$ Maximal-Gradient Endpoint (All $d \ge 1, N \ge 1$):** Proved $T = W \implies T \ge K_d^{(1)}\int \rho^{1+2/d}$ by an elementary half-page $H^1(\mathbb{R}^d)$ argument using smooth radial cutoffs $G_\eta(z) = \chi(|z|/\eta) F(z/|z|)|z|$ and zero-boundary Borel partitions of $S^{2N-1}$.
5. **General-$d$ Weighted Slicing with $-\frac{1}{9}W_d$ Retention + Closed-Form $q_0(d)$ + Log-Normal $Q_d$:**
   - Proved weight exponent recurrence $\frac{3}{4}(m-1) + \frac{m+3}{4} = m$ for all $m \ge 2$, retaining a strictly **negative** gradient coefficient on $x_d$ for all $d \ge 4$.
   - Derived exact closed-form $q_0(d)^{-d/2}$ and 3-line Gamma log-convexity bound $q_0(d)^{-d/2} < r_N\sqrt{\pi e/6}$ for all $d \ge 2$.
   - Derived exact closed-form Log-Normal low-momentum constants $D_0, J_0, \theta_d(v) = e^{v/9}\mathrm{erfc}(d\sqrt{v}/2)$ via the orthogonal change of variables $(U, Z_0) = ((X+Y_0)/2, (X-Y_0)/2)$.
6. **3-Line Pure-Algebra Cubic Trace Lemma:** Proved $\mathrm{Tr}(A+Y)^3 \le S_W - (1-\alpha)\Delta_W + 3\mathrm{Tr}(W^3 Q) + (\frac{9}{2\alpha} + d_0)\mathrm{Tr}(W Y^2)$ analytically in 3 lines for all $\alpha \in (0, 1], d_0 > 0$.

---

## Phase 3: Generation of Fresh Exact Certificates

1. **`data/townes_2d.json` (Fresh 6-Gaussian Radial Trial):**
   - Optimized 6-Gaussian radial superposition in $\mathbb{R}^2$ and rounded to exact rationals (`den = 10000`).
   - Caught & fixed an initial display bug that omitted $\pi$ in `K_townes_up`; note $\pi$ cancels identically in the pure rational bound $R_{1,2}^{(1)} \ge 2 I_4/(I_G I_2) \ge 1.07396642646$ ($K_2^{(1)} \le 5.85044853582$).
   - Verified with `python3 -I -B proof/townes.py` and cross-checked against `scipy.integrate.quad` to 10 digits.

2. **`data/cubic_3d.json` & `data/cubic_nogap.json` (7 Fresh Facially-Reduced SOS Gram Certificates):**
   - Full cubic monomial basis had structural commuting null vectors (`w+wp`, `qw+qwp+qpw`, `pqw`) and linearly dependent orbit rows (rank 62 out of 81), causing KKT singularity in SDP solvers.
   - **Fix:** Constructed exact asymmetric `{-1, 0, +1}` facially-reduced `[7, 8, 13, 11]` basis (114 cyclic word orbits, exact rank 89), passed only the 89 linearly independent rows to Clarabel, and projected the floating-point Gram matrices onto the exact rational constraint affine subspace via `fmpq_mat.solve()` (`den = 200000000`).
   - Certified `cubic_3d.json`: $\alpha = 9/20, d_0 = 9/20, c_2 = 3509/1000 = 3.509$ (strictly beating `#804`'s $c_2 = 3.53$).
   - Certified `cubic_nogap.json`: $\alpha = 1, c_2 = 3 + d_0 + 1/2000$ at $d_0 \in \{2/5, 1/2, 3/5, 3/4, 9/10, 1\}$.
   - Verified all 7 entries (`28` strictly-PD integer blocks, `114` exact-zero cyclic orbits each) with `python3 -I -B proof/cubic.py`.

3. **`data/groups_3d.json` (Fresh 63-Step Scale-Distribution Certificate):**
   - Solved the semi-infinite minimax problem at $k = 8$ (vs `#804`'s $k = 29/4 = 7.25$) and rounded to a 63-step exact rational distribution.
   - Initial coarse 145-point grid overestimated the minimum by $3 \times 10^{-5}$ near $z = 1.015$; re-evaluated on a 20,001-point dense grid and certified $J = 49473/50000 = 0.989460$ (strictly beating `#804`'s $J = 0.987961$).
   - Verified with `python3 -I -B proof/groups.py` (104 exact degree-6 Bernstein/polar panels, max depth 3, exact tail monotonicity on $z \ge 2$).

4. **`data/nash.json` (Fresh $L = 96$ 1D Matrix Nash Cosine-Sum Certificate):**
   - First attempt using spherical Bessel $j_1(\Lambda t)$ zeros aliased at $\xi = 4\Lambda = 6.706$ ($\kappa = -19.7$) because optimal atoms bifurcate into half-period spacing for $t > 34$ and drift from Bessel zeros.
   - Unbounded HiGHS LP hit status 15 degeneracy; Clarabel interior-point produced dense weights (`nz = 279`).
   - **Fix:** Bounded HiGHS dual simplex (`bounds = [(0,4)] + [(0,8)]*m`) with multi-stage atom clustering & refinement (`step = 0.06 -> 0.015 -> 0.003 -> 0.0006`) followed by barycenter deduplication (`116 -> 108` well-separated atoms, min gap `0.0066`) and locked-atom cutting planes with quadratic local-minimum interpolation.
   - Arb interval verification (`proof/nash.py`) caught a narrow high-curvature trough at $\xi = 4.26457254$ (`3.37291680`), leading to the clean certified rational bound $\kappa = 843229/250000 = 3.372916$, $r_N = 1.00001085102 \pm 3.16 \times 10^{-12}$ (12,447 leaves, max depth 20, cutoff 15).

5. **Attributed Re-Verified Data:**
   - `data/words.json` and `data/angles.json` staged from Jinbo Zhang (`PC-579`, `#804`, Apache 2.0) and independently re-verified from scratch in `proof/refl.py`, `proof/charge.py`, and `proof/lens.py` (all 608 strictly-PD local blocks, 24 angular lens profiles, and our new 2D $S^1$-absorption algebraic corollary).

---

## Phase 4: Verification, Cross-Checks & Negative Tests

- `python3 scripts/crosscheck.py`: **6/6 PASSED** (numerical quadrature of Equatorial Restriction Positivity for $d = 3,4,5,6,8,10$; $S^1$ alternating harmonic tail; anisotropic 4D Monte Carlo verification of Grassmannian 2-plane Plancherel rel err `0.0019`; Log-Normal and Gamma MC; 3,000 random noncommuting matrices across all 9 cubic inequalities; 2D radial quadrature of 6-Gaussian Townes trial function).
- `python3 -I -B scripts/negative_tests.py`: **6/6 PASSED** (every perturbed Gram entry, lowered `c_2`, trace-class guard violation, inflated `groups` `J`, inflated `nash` `kappa`, and zero Townes exponent strictly rejected with `AssertionError`).
- `python3 -I -B verify.py | tee check_output.txt`: **ALL CHECKS PASSED in 170.5s**:
  - 2D global operator-valued: $R_{1,2}^{\mathrm{op}} \le 1.13797246521 \le 1137973/1000000 = 1.137973$.
  - 2D exact conjecture on $[0, 3/50]$: $\mathcal{R}_2(0) \le 1.0450064$, $\mathcal{R}_2(3/50) \le 1.0739007 < 1.0739664 \le R_{1,2}^{(1)}$.
  - 3D new record: $R_{1,3} \le 1123871/1000000 = 1.123871$ at pivot $u_* = 221871/1250000 = 0.1774968$ ($R_1 = 1.123870955$, $R_2 = 1.123870977$, strictly improving `#804`'s $1.123895$).
  - Explicit $d = 4,\dots,20$: $R_{1,4} \le 1.12601$, $R_{1,5} \le 1.12709$, …, $R_{1,10} \le 1.13038$, …, $R_{1,20} \le 1.13283$ (all strictly below $1.14291$ and $r_N R_X e^{-1/(72 d)}$).
  - Universal all-$d$ closure ($d \ge 21$, hence all $d \ge 3$): $R_2(u_0/d) \le 1.1341162337 < r_N R_X e^{-1/(72\cdot 21)} = 1.1343695445$, proving $R_{1,d} \le r_N R_X e^{-1/(72 d)} \le r_N R_X (1 - 1/(73 d))$ for every $d \ge 3$.

---

## Phase 5: Revision Addressing Maintainer Literature Review (22 Dec 2026)

Following maintainer review on Physics Commons issue `#4401` (which requested two literature-baseline clarifications with no mathematical objections to the proofs or certificates), updated `paper/article.tex`, `paper/PROOF.md`, `README.md`, `proof/combine_all.py`, and `check_output.txt`:
1. **Higher-dimensional baseline ($d \ge 4$):** Removed the unqualified claim of "first sub-$2/\sqrt{3}$ bounds for $d \ge 4$" throughout the article, summary, README, and verifier output. Updated all comparison tables and improvement figures against the concurrent lifted bound $1.14291$, which follows from Uyar's operator-valued Eq. (14) (`doi:10.5281/zenodo.25121253`) by dimension lifting (Laptev–Weidl, *Acta Math.* 184 (2000), Theorem 3.1; Schimmer, `arXiv:2203.06051`, Theorem 8). Also noted that by the same lifting, our Theorem 1.1(a) gives $R_{1,d}^{\mathrm{op}} \le 1.137973$ for all $d \ge 2$, while our scalar bounds for $d \ge 4$ improve the lifted $1.14291$ baseline by $-0.01690$ ($d=4$) through $-0.01008$ ($d=20$) and at least $-0.00778$ for all $d \ge 21$.
2. **Low-gradient exact 2D regime:** Explicitly acknowledged in the abstract, introduction, and summary tables that Seiringer and Solovej's Theorem 1 with Eq. (4) (`arXiv:2303.04504v2`, exact title corrected in bibliography) already implies the sharp 2D inequality $T \ge K_2^{(1)}\int \rho^2$ for $u \le 0.001$ (at $\varepsilon = 0.01$, $\mathcal{R}_2 \le 1.05 e^{0.02} \approx 1.07121 < 15/14 \approx 1.07143 \le R_{1,2}^{(1)}$ from $\psi(x) = (1 + |x|^2)^{-2}$), and framed Theorem 1.1(b) cleanly as extending this rigorous low-gradient interval by a factor of $60$ to $u \le 3/50 = 0.06$.
3. Re-ran full `python3 -I -B verify.py`, `scripts/crosscheck.py`, `scripts/negative_tests.py`, LaTeX syntax/citation audit, privacy scan, and regenerated `check_output.txt` and `SHA256SUMS`.

