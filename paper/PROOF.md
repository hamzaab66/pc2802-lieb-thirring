# Complete Proof Summary for Physics Commons `PC-2802`

*This document is a GitHub-readable companion to the full LaTeX paper [`paper/article.tex`](article.tex). Every theorem, lemma, proof step, and verified constant matches `paper/article.tex` and the exact `python-flint` verifier [`verify.py`](../verify.py).*

---

## 1. Problem Statement (`PC-2802`)

For spatial dimension $d \ge 1$ and any $L^2(\mathbb{R}^d)$-orthonormal family $u_1, \dots, u_N \in H^1(\mathbb{R}^d; \mathbb{C})$ with density $\rho(x) = \sum_{n=1}^N |u_n(x)|^2$, define

$$T = \sum_{n=1}^N \int_{\mathbb{R}^d} |\nabla u_n|^2\,dx, \qquad W = \int_{\mathbb{R}^d} |\nabla \sqrt{\rho}|^2\,dx, \qquad I_d = \int_{\mathbb{R}^d} \rho^{1+2/d}\,dx, \qquad u = \frac{W}{T} \in [0, 1].$$

The sharp Lieb–Thirring kinetic-energy constant $K_d > 0$ is the largest $N$-independent constant in $T \ge K_d I_d$, equivalently expressed via the dimensionless ratio

$$R_{1,d} = \frac{L_{1,d}}{L_{1,d}^{\mathrm{cl}}} = \left(\frac{K_d^{\mathrm{cl}}}{K_d}\right)^{d/2} = \sup_{N \ge 1} \sup_{\{u_n\}} \mathcal{R}_d(\{u_n\}), \qquad \mathcal{R}_d(\{u_n\}) = \left(\frac{K_d^{\mathrm{cl}} I_d}{T}\right)^{d/2},$$

where $L_{1,d}^{\mathrm{cl}} = (4\pi)^{-d/2} / \Gamma(2 + d/2)$ and $K_d^{\mathrm{cl}} = \frac{4\pi d}{d+2}\Gamma(1+d/2)^{2/d}$. Let $K_d^{(1)}$ be the sharp 1-particle Gagliardo–Nirenberg constant and $R_{1,d}^{(1)} = (K_d^{\mathrm{cl}}/K_d^{(1)})^{d/2}$. The classical Lieb–Thirring conjecture predicts $K_2 = K_2^{(1)}$ ($R_{1,2} = R_{1,2}^{(1)} \approx 1.073966$, Townes soliton) and $K_d = K_d^{\mathrm{cl}}$ ($R_{1,d} = 1$) for $d \ge 3$.

---

## 2. Main Theorems Proved

1. **Theorem 1.1(a) — Global 2D Operator-Valued Bound (and Higher-$d$ Operator-Valued Lift):**
   For every separable Hilbert space $\mathcal{H}$ and every $L^2(\mathbb{R}^2;\mathcal{H})$-orthonormal family $u_1,\dots,u_N \in H^1(\mathbb{R}^2;\mathcal{H})$ with $\gamma(x) = \sum_{n=1}^N |u_n(x)\rangle\langle u_n(x)|$,
   $$R_{1,2} \;\le\; R_{1,2}^{\mathrm{op}} \;\le\; \frac{1137973}{1000000} = 1.137973.$$
   This improves Uyar's concurrent operator-valued bound ($1.14291$, Eq. (14) of `doi:10.5281/zenodo.25121253`) by $0.00494$ (and Read–Schulz's $2/\sqrt{3} \approx 1.154701$ by $0.01673$). By dimension lifting (Laptev–Weidl 2000, Theorem 3.1; Schimmer `arXiv:2203.06051`, Theorem 8), this also yields $R_{1,d}^{\mathrm{op}} \le 1.137973$ for every $d \ge 2$.

2. **Theorem 1.1(b)–(c) — Exact 2D Conjecture Extended to $[0, 3/50] \cup \{1\}$ (and All $d \ge 1$ at $u = 1$):**
   - Seiringer and Solovej (`arXiv:2303.04504v2`, Theorem 1 with Eq. (4)) already imply the sharp 2D inequality $T \ge K_2^{(1)}\int \rho^2$ for $u \le 0.001$ (taking $\varepsilon = 0.01$ gives $\mathcal{R}_2 \le 1.05 e^{0.02} \approx 1.07121 < 15/14 \approx 1.07143 \le R_{1,2}^{(1)}$ via $\psi(x) = (1+|x|^2)^{-2}$). We extend this rigorous low-gradient interval by a factor of $60$ to $0 \le u = W/T \le 3/50 = 0.06$ for every $N \ge 1$:
     $$T \;\ge\; K_2^{(1)} \int_{\mathbb{R}^2} \rho(x)^2\,dx.$$
   - For **every** $d \ge 1$, **every** $N \ge 1$, and any orthonormal family in $H^1(\mathbb{R}^d;\mathbb{C})$ with $u = W/T = 1$ (i.e. $T = W$),
     $$T = W \;\ge\; K_d^{(1)} \int_{\mathbb{R}^d} \rho(x)^{1+2/d}\,dx.$$
     (Completely elementary half-page $H^1$ proof using smooth radial cutoffs $G_\eta(z) = \chi(|z|/\eta) F(z/|z|)|z|$ and zero-boundary Borel partitions of $S^{2N-1}$.)

3. **Theorem 1.2 — Improved 3D Global Constant:**
   $$R_{1,3} \;\le\; \frac{1123871}{1000000} = 1.123871,$$
   strictly improving Jinbo Zhang's `1.123895` (`PC-579`, `#804`) by $0.000024$, using freshly certified noncommutative cubic SOS Gram matrices (`alpha = d_0 = 9/20`, `c_2 = 3509/1000` vs `3.53`), freshly certified scale-distribution step functions (`k = 8`, `J = 49473/50000 = 0.989460` vs `k = 29/4, J = 0.987961`), and a freshly certified 108-atom $L=96$ Matrix Nash minorant (`kappa = 843229/250000`, `r_N = 1.000010851`).

4. **Theorem 1.3 — Improved Higher-Dimensional Scalar Bounds and Universal All-$d$ Closure ($d \ge 4$):**
   Strictly improving the concurrent lifted bound $1.14291$ obtained from Uyar's operator-valued Eq. (14) via dimension lifting (Laptev–Weidl Theorem 3.1; Schimmer `arXiv:2203.06051` Theorem 8), as well as Read–Schulz's $2/\sqrt{3}$ and our own lifted operator-valued bound $1.137973$:
   - **Universal decreasing bound (every $d \ge 3$):**
     $$\mathcal{R}_d(\{u_n\}) \;\le\; r_N R_X \left(1 - \frac{u}{9(d-2)}\right)^{\frac{d-2}{2}} \;\le\; r_N R_X e^{-u/18} \qquad \forall\, d \ge 3,\ \forall\, u \in [0, 1],$$
     where $R_X = 28377693/25000000 = 1.13510772$ and $r_N < 1.000011$ (hence $R_{1,d} \le r_N R_X < 1.135121 < 1.14291$ uniformly across all $d \ge 3$).
   - **Explicit certified bounds for $4 \le d \le 20$:**
     $R_{1,4} \le 1.12601$, $R_{1,5} \le 1.12709$, $R_{1,6} \le 1.12798$, $R_{1,7} \le 1.12872$, $R_{1,8} \le 1.12935$, $R_{1,9} \le 1.12990$, $R_{1,10} \le 1.13038$, $R_{1,14} \le 1.13173$, $R_{1,15} \le 1.13197$, …, $R_{1,20} \le 1.13283$.
   - **Universal strict improvement for ALL $d \ge 3$:**
     $$R_{1,d} \;\le\; r_N R_X \exp\!\left(-\frac{1}{72 d}\right) \;\le\; r_N R_X \left(1 - \frac{1}{73 d}\right) \;<\; r_N R_X \qquad \forall\, d \ge 3.$$

---

## 3. Core Mathematical Ideas (Proof Architecture)

### 3.1 Equatorial Restriction Positivity ($d \ge 3$) & $S^1$ Absorption ($d = 2$)
On $S^{d-1}$ ($d \ge 2$), the odd rotation-invariant angular exchange kernel
$$g_d(\phi) = \frac{1}{\pi c_d} \frac{\phi_*}{(\sin\phi)^{d-1}}, \qquad c_d = \frac{|S^{d-2}|}{|S^{d-1}|},$$
has $d$-independent $L^1$ norm and Funk–Hecke eigenvalues $\lambda_m^{(d)} = \frac{2}{\pi}\int_0^{\pi/2}\frac{\phi}{\sin\phi} P_m^{(d)}(\cos\phi)\,d\phi$ for odd $m$ ($0$ for even $m$), with $\lambda_1^{(d)} = \log 2$ for every $d \ge 2$.

- **For $d \ge 3$ (Lemma 2.1 — Equatorial Restriction Positivity):** Restricting the reproducing kernel $P_m^{(d)}(\langle e, e'\rangle) = N(d,m)^{-1}\sum_\alpha Y_{m,\alpha}(e)\overline{Y_{m,\alpha}(e')}$ from $S^{d-1}$ to an equatorial $S^2 \subset S^{d-1}$ shows it is positive semidefinite on $S^2$. Hence its Legendre expansion $P_m^{(d)} = \sum_{k\text{ odd}} c_{m,k}^{(d)} P_k^{(3)}$ has $c_{m,k}^{(d)} \ge 0$, so $\lambda_m^{(d)} = \sum_k c_{m,k}^{(d)} \lambda_k^{(3)} \ge 0$ for every odd $m$. Thus $\mathcal{G}_d \ge (\log 2)\Pi_1$ for **every $d \ge 3$**.
- **For $d = 2$ (Lemma 2.2 — $S^1$ Alternating-Harmonic-Tail Bound):** Since $\cos((2k+1)\phi) - \cos((2k-1)\phi) = -2\sin(2k\phi)\sin\phi$, integrating by parts gives $\lambda_{2k+1}^{(2)} - \lambda_{2k-1}^{(2)} = (-1)^k/k$, hence
  $$\lambda_{2k+1}^{(2)} = \log 2 + \sum_{j=1}^k \frac{(-1)^j}{j}.$$
  Its global minimum over all $m \in \mathbb{Z}$ is $\lambda_3^{(2)} = \log 2 - 1$, proving $\mathcal{G}_2 + (1-\log 2)I \ge \Pi_1$. Because $2\|Z\|^2 = \overline{H} = 2\mathcal{I}(K(0,0,0)) \ge 0$, the $(1-\log 2)\cdot 2\|Z\|^2$ remainder absorbs **identically** into the Read–Schulz weight $c_2 = c_3 + \frac{4}{3}(1 - L_0) j_2$ ($j_2 = j_3/L_0$), certifying $R_{1,2}^{\mathrm{op}} \le 1.137973$ as a 3-line algebraic corollary of the exact certified collinear polynomial bound!
- **Dimension-Independent Acute-Triangle Reduction (Proposition 2.3):** When $l = |k|(\xi\hat k + \eta e')$ ($e' \in S^{d-2} \subset k^\perp$), all factors $|S^{d-2}|, |S^{d-1}|, \eta^{d-2}$ cancel identically in $2\langle Z, \mathcal{G}_d Z\rangle$, and rescaling $k \mapsto a k$ in $d\mu_d(k) = dk/(|S^{d-1}||k|^{d-2})$ multiplies $d\mu_d$ by $a^{-d} a^{d-2} = a^{-2}$ in **every** dimension $d \ge 2$. Therefore the exact same certified lens weights and `D_ang(r)` prove $2\langle Z, \mathcal{G}_d Z\rangle \le L_0 \overline{\int t \sum D_{\mathrm{ang}}(r_i(t))\,dt}$ for all $d \ge 2$, and $T/d \ge \mathcal{D}_d/(2 R_X)$ for all $d \ge 3$.

### 3.2 Grassmannian 2-Plane Plancherel + Inductive Gradient-Retaining Slicing ($d \ge 3$)
Crucially, Laptev–Weidl operator-valued lifting cannot carry the nonlinear $-\frac{1}{9}W$ term. We bypass Laptev–Weidl completely via two clean lemmas:

1. **Inductive Gradient-Retaining Slicing (Lemma 3.1):** Alternating the 1D cubic occupation inequality `eq:sign` along $x_1$ with Aizenman–Lieb Beta-integral lifting (using pointwise Cauchy–Schwarz for $W_{x_m}$) proves by induction on $m \ge 1$ that BOTH
   $$\int_{\mathbb{R}^m} V r - \mathcal{T}_m(v) - \frac{b}{2}\mathrm{Tr}(\Gamma^2) + \frac{1}{9} W_{x_m}(r) \;\le\; \frac{r_N}{2b} L_{2,m}^{\mathrm{cl}} \int_{\mathbb{R}^m} V_+^{(m+4)/2}$$
   and the cubic slicing inequality ($L_{\mathrm{cube},m} = \frac{2}{3} r_N L_{3/2,m}^{\mathrm{cl}}$) hold for **every** $m \ge 1$ while retaining $+\frac{1}{9} W_{x_m}(r)$!
2. **Grassmannian 2-Plane Plancherel Identity (Lemma 3.2):** For $M_P(y) = \int_{P^\perp} Q(y+z)\,dz$ ($P \in \mathrm{Gr}(2,d)$),
   $$\mathbb{E}_{P \in \mathrm{Gr}(2,d)} \int_P \mathrm{tr}(M_P(y)^2)\,dy = \frac{\mathcal{D}_d}{2\pi} \qquad (\forall\, d \ge 3).$$
   Applying Lemma 3.1 on the $(d-2)$-dimensional fiber $P^\perp$ with last axis $e_d \in S(P^\perp)$, averaging over Haar flags $(P, e_d)$, substituting $T/d \ge \mathcal{D}_d/(2 R_X)$, and optimizing $b > 0$ yields Theorem 1.3(a): $\mathcal{R}_d \le r_N R_X (1 - u/(9(d-2)))^{(d-2)/2}$.

### 3.3 General-$d$ Weighted Slicing, Closed-Form $q_0(d)$, Cubic SOS, and Log-Normal $Q_d$
- **Closed-Form $q_0(d)$ & Gamma Log-Convexity (Lemma 3.3):**
  $$q_0(d)^{-d/2} = \frac{r_N\sqrt{\pi}}{2\sqrt{3}}\,\frac{(d+3)^{(d+3)/2}}{(d+2)^{(d+2)/2}}\,\frac{\Gamma((d+4)/2)}{\Gamma((d+5)/2)} < r_N \sqrt{\frac{\pi e}{6}} \qquad (\forall\, d \ge 2).$$
- **Weighted Slicing Induction with $-\frac{1}{9}W_d$ Retention (Lemma 4.1):** The weight exponent recurrence $\frac{3}{4}(m-1) + \frac{m+3}{4} = m$ holds identically in every dimension $m \ge 2$, retaining $-\frac{1}{9}\int a^{-\xi_d}|\partial_d\sqrt{a^{\xi_d} r}|^2$ on the final axis ($\xi_j = (3/4)^{j-1}$). Notably, on $x_d$, the pointwise gradient cost $\frac{8}{9}(1 + \frac{\xi_d h}{3d})^2 - 1$ is strictly **negative** for every $d \ge 4$!
- **Cubic Trace Inequalities (Lemma 4.2):** Both a 3-line pure-algebra proof ($c_2 = \frac{9}{2\alpha} + d_0$) and 7 freshly certified facially-reduced `[7,8,13,11]` strictly-PD integer Gram SOS certificates (`data/cubic_3d.json`, `data/cubic_nogap.json`), with trace-class guards on complement blocks $1-p, 1-q$ and exact zero residual across all 114 cyclic word orbits.
- **Closed-Form Log-Normal Low-Momentum Ensemble (Proposition 4.3):** Choosing $\log(t/\sigma) \sim \mathcal{N}(0, v)$ makes $D_0 = d_0 e^{(d+2)v}(B/d_0)^{(d+2)/d}$, $J_0 = 1 + 1/(d^2 v)$, and $\theta_d(v) = e^{v/9}\mathrm{erfc}(d\sqrt{v}/2)$ exact closed-form elementary functions (via the orthogonal $(U, Z_0) = ((X+Y_0)/2, (X-Y_0)/2)$ factorization), enabling both the explicit $4 \le d \le 20$ table and the universal $d \ge 21$ Taylor closure proving Theorem 1.3(c) for **every** $d \ge 3$.

---

## 4. Reproducibility & Verification

Run the complete exact + Arb verifier (zero optimizer calls; all assertions enabled):
```bash
python3 -I -B verify.py
```
Run independent numerical & Monte Carlo cross-checks and adversarial negative tests:
```bash
python3 scripts/crosscheck.py
python3 -I -B scripts/negative_tests.py
```
Full captured verification output is saved in [`check_output.txt`](../check_output.txt).

## 5. What Remains Open

The full sharp Lieb–Thirring conjectures $K_2 = K_2^{(1)}$ (for intermediate gradient ratios $u \in (3/50, 1)$) and $K_d = K_d^{\mathrm{cl}}$ ($R_{1,d} = 1$) for $d \ge 3$ remain open.
