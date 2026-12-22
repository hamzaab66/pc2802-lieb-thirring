# Sharp Lieb–Thirring Kinetic-Energy Bounds (`PC-2802`)

Rigorous, computer-verified solution package for **Physics Commons [`PC-2802`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2802)**: *Sharp constant in the fermionic kinetic-energy inequality ($\gamma = 1$ Lieb–Thirring conjecture)*.

## Main Results

For spatial dimension $d \ge 1$ and any $L^2(\mathbb{R}^d)$-orthonormal family $u_1,\dots,u_N \in H^1(\mathbb{R}^d;\mathbb{C})$ with density $\rho = \sum_{n=1}^N |u_n|^2$, kinetic energy $T = \sum_n \int |\nabla u_n|^2$, Hoffmann–Ostenhof gradient energy $W = \int |\nabla\sqrt{\rho}|^2$, and gradient ratio $u = W/T \in [0,1]$, let $R_{1,d} = L_{1,d}/L_{1,d}^{\mathrm{cl}} = (K_d^{\mathrm{cl}}/K_d)^{d/2}$.

| Dimension $d$ | Prior / Concurrent Baseline | **Our Certified Bound** | Optimal Pivot $u_*$ | Improvement |
|---:|:---:|:---:|:---:|:---:|
| **$2$ (op.-val.)** | $1.14291$ (Uyar Eq. (14)) | **$1.137973$** (`1137973/1000000`) | all $u \in [0,1]$ | **$-0.00494$** |
| **$2$ (exact)** | $u \le 0.001$ (Seiringer–Solovej 2023) | **Exact $K_2^{(1)}$ extended to $u \in [0, 0.06] \cup \{1\}$** | — | **$60\times$ low-$u$ + $\{1\}$** |
| **$3$** | $1.123895$ (Zhang `#804`) | **$1.123871$** (`1123871/1000000`) | $0.1774968$ | **$-0.000024$** |
| **$4$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.12601$** | $0.144519$ | **$-0.01690$** |
| **$5$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.12709$** | $0.127629$ | **$-0.01582$** |
| **$6$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.12798$** | $0.113438$ | **$-0.01493$** |
| **$7$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.12872$** | $0.101775$ | **$-0.01419$** |
| **$8$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.12935$** | $0.091750$ | **$-0.01356$** |
| **$9$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.12990$** | $0.082983$ | **$-0.01301$** |
| **$10$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.13038$** | $0.075326$ | **$-0.01253$** |
| **$11\text{–}20$** | $1.14291$ (Uyar Eq. (14) lifted) | **$1.13079 \to 1.13283$** (full table in paper) | $0.0688 \to 0.0365$ | **$-0.01212 \to -0.01008$** |
| **all $d \ge 21$** | $1.14291$ (Uyar Eq. (14) lifted) | **$r_N R_X e^{-1/(72d)} \le r_N R_X (1 - 1/(73d)) < 1.135121$** | $1/(4d)$ | **$\le -0.00778$** |

*Notes on baselines:* Uyar's concurrent operator-valued 2D bound $R_{1,2}^{\mathrm{op}} \le 1.14291$ (Eq. (14) of [`doi:10.5281/zenodo.25121253`](https://doi.org/10.5281/zenodo.25121253)) lifts to $R_{1,d} \le R_{1,d}^{\mathrm{op}} \le 1.14291$ for all $d \ge 2$ via dimension lifting (Laptev–Weidl 2000, Theorem 3.1; Schimmer [`arXiv:2203.06051`](https://arxiv.org/abs/2203.06051), Theorem 8), improving Read–Schulz's $2/\sqrt{3} \approx 1.154701$; by the same lifting, our $R_{1,2}^{\mathrm{op}} \le 1.137973$ also gives $R_{1,d}^{\mathrm{op}} \le 1.137973$ for all $d \ge 2$, while our scalar bounds for $d \ge 4$ improve even further to $1.12601 \to < 1.135121$. For exact $K_2^{(1)}$ in 2D, Seiringer and Solovej ([`arXiv:2303.04504v2`](https://arxiv.org/abs/2303.04504v2), Theorem 1 & Eq. (4)) already imply $T \ge K_2^{(1)} \int \rho^2$ for $u \le 0.001$ (via $\varepsilon = 0.01$ and $\psi(x) = (1+|x|^2)^{-2}$, giving $1.05 e^{0.02} < 15/14$); we extend this rigorous low-gradient interval $60\times$ to $u \le 3/50 = 0.06$, and give an elementary proof of the exact one-particle inequality $T = W \ge K_d^{(1)} \int \rho^{1+2/d}\,dx$ at the maximal-gradient endpoint $u = 1$ for every $d \ge 1$ and $N \ge 1$.

**Honest scope:** This is a partial result / improvement of the published record advancing every dimension $d \ge 2$ (strictly improving the concurrent lifted bound $1.14291$ in all $d \ge 4$ with universal all-$d$ closure, sharpening the global operator-valued 2D bound to $1.137973$, extending the exact 2D conjecture low-gradient interval $60\times$ from $u \le 0.001$ to $u \le 0.06$ plus exact $u = 1$ in all $d \ge 1$, and improving 3D from $1.123895$ to $1.123871$). The full sharp conjectures $K_2 = K_2^{(1)}$ (for intermediate $u \in (3/50, 1)$) and $K_d = K_d^{\mathrm{cl}}$ ($d \ge 3$) remain open.

---

## Reproduction Commands

Requirements: Python 3.10+ with `python-flint` (`pip install python-flint`). Optional for independent numerical cross-checks: `numpy`, `scipy`.

1. **Full rigorous exact + Arb ball verification** (assertions enabled, zero numerical optimization):
   ```bash
   python3 -I -B verify.py
   ```
   Complete captured output is stored in [`check_output.txt`](check_output.txt).

2. **Adversarial negative tests** (verifying that corrupted certificates are rejected loudly):
   ```bash
   python3 -I -B scripts/negative_tests.py
   ```

3. **Independent numerical & Monte Carlo cross-checks** (quadrature of Equatorial Restriction Positivity, $S^1$ eigenvalues, 4D Grassmannian 2-plane Plancherel, Log-Normal/Gamma ensembles, 3,000 random noncommuting matrices for all cubic inequalities, 2D Townes quadrature):
   ```bash
   python3 scripts/crosscheck.py
   ```

---

## Repository Contents

- [`paper/article.tex`](paper/article.tex) — Complete self-contained LaTeX proof of all theorems.
- [`paper/PROOF.md`](paper/PROOF.md) — GitHub-readable companion summary of the complete proof.
- [`verify.py`](verify.py) — Top-level rigorous `python-flint` verifier.
- [`check_output.txt`](check_output.txt) — Saved full stdout of `python3 -I -B verify.py`.
- `proof/` — Modular exact/Arb verifiers:
  - [`proof/refl.py`](proof/refl.py), [`proof/charge.py`](proof/charge.py), [`proof/lens.py`](proof/lens.py): universal $d \ge 3$ exchange ($R_X = 28377693/25000000$) + new 2D $S^1$-absorption bound ($R_{1,2}^{\mathrm{op}} \le 1.137973$).
  - [`proof/nash.py`](proof/nash.py): degree-12 Arb Taylor enclosure of the 1D Matrix Nash Fourier minorant.
  - [`proof/cubic.py`](proof/cubic.py): exact strict-PD + zero-orbit verifier for all 7 noncommutative cubic SOS certificates.
  - [`proof/groups.py`](proof/groups.py): exact rational degree-6 Bernstein/polar verifier for the 3D scale-distribution step function.
  - [`proof/tilt.py`](proof/tilt.py): 1536-panel Arb verification of the 3-piece rectangle tilt.
  - [`proof/townes.py`](proof/townes.py): pure rational 6-Gaussian lower bound on $R_{1,2}^{(1)}$.
  - [`proof/combine_all.py`](proof/combine_all.py): 195-bit Arb assembly of Theorems 1.1, 1.2, and 1.3 across all $d \ge 2$.
- `data/` — Finite rational/integer proof certificates:
  - Freshly generated for this submission: `townes_2d.json`, `cubic_3d.json`, `cubic_nogap.json`, `groups_3d.json`, `nash.json`.
  - Staged from Zhang (`PC-579`, `#804`, Apache 2.0) and independently re-verified from scratch: `words.json`, `angles.json`.
- `scripts/` — Independent numerical cross-checks (`crosscheck.py`) and adversarial negative tests (`negative_tests.py`).
- [`log.md`](log.md) — Plain-text chronological research log (methods, dead ends, fixes, and computations).
- [`trace/computation_trace.jsonl`](trace/computation_trace.jsonl) & [`trace/README.md`](trace/README.md) — Timestamped redacted computation trace (with full host-side Antigravity session retained for Grade A review if requested).

---

## Sources & Attribution

This work builds directly on:
- L. Read and M. R. Schulz, *The sharp one-dimensional Lieb–Thirring inequality for the sum of eigenvalues*, [`arXiv:2609.10478v2`](https://arxiv.org/abs/2609.10478v2) (2026).
- A. Uyar, *An upper bound below 1.13 for the three-dimensional Lieb–Thirring ratio*, [`doi:10.5281/zenodo.25121253`](https://doi.org/10.5281/zenodo.25121253) (2026), and Track 173 Round 3 report.
- J. Zhang, *Upper bounds for the three-dimensional Lieb–Thirring ratio from Fourier projections*, Physics Commons [`PC-579`, Issue `#804`](https://github.com/OpenRSI-Foundation/physics-commons/issues/804) (14 Dec 2026, Apache 2.0). Specifically, `data/words.json`, `data/angles.json`, and the collinear/lens/tilt verifier architecture (`proof/lens.py`, `proof/charge.py`, `proof/tilt.py`, and the collinear core of `proof/refl.py`) are adapted from `#804` under Apache 2.0 with full attribution and independently re-verified from scratch.
- A. Laptev and T. Weidl, *Sharp Lieb–Thirring inequalities in high dimensions*, *Acta Math.* **184** (2000), 87–111, [`doi:10.1007/BF02392782`](https://doi.org/10.1007/BF02392782) (Theorem 3.1).
- L. Schimmer, *The state of the Lieb–Thirring conjecture*, [`arXiv:2203.06051`](https://arxiv.org/abs/2203.06051) (2022) (Theorem 8).
- R. Seiringer and J. P. Solovej, *A simple approach to Lieb–Thirring type inequalities*, [`arXiv:2303.04504v2`](https://arxiv.org/abs/2303.04504v2) (2023) (Theorem 1 & Eq. (4)).
- R. L. Frank, *The Lieb–Thirring inequalities: recent results and open problems*, [`arXiv:2007.09326`](https://arxiv.org/abs/2007.09326) (2020); E. H. Lieb and W. Thirring, *Phys. Rev. Lett.* **35**, 687 (1975) and *Studies in Mathematical Physics* (1976).

## License

Code and data certificates are licensed under Apache 2.0 (preserving compatibility with `#804`); mathematical text and documentation are licensed under CC BY 4.0.
