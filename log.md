# Chronological Research & Bug-Catch Log — PC-841

1. **Prior-work & literature audit (2026-12-29):**
   - Retrieved live problem card `PC-000841.json` and all prior PC-841 GitHub issues (`#86`, `#635`, `#1526`, `#2790`, `#13230` including comments).
   - Downloaded all 12 card-source PDFs plus `arXiv:2612.34187v1` (21 Dec 2026) into an external private cache (not redistributed).
   - Visually inspected rendered PNGs (`gs -sDEVICE=png16m`) of `0909.0940` pp. 34 & 43 (Conjecture 1, Eqs. A9–A10), `1008.2830` pp. 5, 14–15 (Lemmas 3.1/3.3, Table 2, Sec. 6), `2304.07833` p. 3, `2609.23210v3` p. 1, `2611.37781v1` p. 1, `2612.34187v1` p. 2 (Table 1 citing unrefereed Dec 2026 SE(3) preprints `hexagon:2612.01282v1` and `teorth/optimizationproblems` PR `#1131`/`#1152`), `2310.18643v2` p. 1, and `1503.04571v1` p. 1.

2. **Caught & corrected errors during derivation and verification:**
   - **T1 `sup_W0` bug in exploratory script:** Initial prototype returned `sup_{W0}(-1,0,0) = 1/sqrt(3)` instead of `1`, falsely suggesting two caps + `W0` beat `0.8278`. Fixed by checking whether `(ux, uy)` lies inside the cone `W0_xy` first; true extremizer is hemisphere + tangent cap (`0.82779705`, deficit `0.17220295`).
   - **T1 2D angle wrap bug:** Exploratory 2-cap scan passed negative `psi - a2` into `F(cos(b2))`, producing a fake negative deficit. Clamped `lo = max(0, psi - a2)` before sampling.
   - **T1 coarse midpoint quadrature scare:** Initial 80-panel midpoint test suggested GEK Lemma 3.1 failed at `r = 0.05` by `+7.6e-5`. 80-dps `mpmath.quad` proved GEK Lemma 3.1 holds strictly (`exact - GEK = -1.2986e-5 < 0`).
   - **T1 plane vs bounded-triangle distance:** Caught `c_F = 1/sqrt(6)` (not `1/sqrt(2)`) in `prove_theorem_1.py` (`64172401`, `RC=1`), and confirmed `zeta_o = sqrt(3)/2` is the exact bounded-triangle distance whereas the infinite-plane distance is `sqrt(2/3)` (`5.72%` smaller).
   - **T1 `arb` ball-rounding strict comparisons:** Caught `d_end >= 2*rho_exc`, `2*r_pp <= g4*r_p`, and `L_rem <= 0` failing on overlapping `arb` balls (`64173708`, `RC=1`). Fixed using downward-rounded `.lower()` endpoints with exact integer loop filtering.
   - **T2 `arb` equality & superseded assertion:** Caught `delta_over_r == arb(48)/49` ball equality and a superseded `tau0=1/100` naive-`h^3` assertion in `prove_theorem_2.py`. Replaced with `abs(...) < arb("1e-75")` and AM–GM Hadamard bound `|det H| <= h^3/(3*sqrt(3))`.
   - **T2b cube shift-operator bug:** SymPy caught `M_poly = (1+da)(1+db)(1+dc)/8` instead of `(2+da)(2+db)(2+dc)/8`, and caught `E_ab` mental algebra (`E_ab == 0` identically, `M - P_ab = -(1/8) da db (2+dc)`).
   - **T2c syntax cleanup:** Removed Python 3.8+ walrus inside `assert` and unused placeholder assertions (`ast.parse` verified under Python 3.13).
   - **T3a SC density expectation:** Fixed comment/assertion from `2/3` to exact `1/6` (axis-aligned SC has `det = 8`, `phi = 1/6`; `2/3` is FCC octet truss).
   - **C++17 `-Werror` cleanup:** Removed unused `d21_gek` (emitted to JSON instead), unused `M_half`, and unused helper `Vec3 scale(...)` caught in `64183657` (`dbgPackF`, where all Python/SymPy/Arb/SAT/audit steps passed on `nid004142`).

3. **Slurm compute-node execution:**
   - `64172401` (`pc841_run1`, `dbgPackA` `64173459`, `nid004698`): `RC=1` (T1 `c_F` bug — fixed).
   - `64173708` (`pc841_run2`, `dbgPackC` `64173711`, `nid004360`): `RC=1` (T1 `arb` ball-rounding line 726 — fixed; T1 `certify_delta_inf_21_arb` passed).
   - `64183657` (`pc841_run3`, `dbgPackF` `64184260`, `nid004142`): `RC=1` (T1, T2, T3, Exact SAT, and Audit ALL PASSED; C++17 unused `scale()` under `-Werror` — fixed).
   - `64185092` (`pc841_run4`, `dbgPackG` `64186634`, `nid004191`): **`RC=0`**, zero stderr — C++17 cross-check (`mink_err=4.44e-16`, `beats=0`), `36/36` tamper tests rejected, `21` manifest files verified, `PYC_COUNT=0`, `LEAK_HITS=0`, **`BYTE-IDENTICAL DOUBLE-RUN PASS`**.
   - `64188891` (`pc841_clean`, `-q shared`, `nid004101`): **`COMPLETED 0:0`** in `19s`, zero stderr — `23` manifest files verified, `CLEAN_CLONE_DOUBLE_RUN=PASS`.

4. **Revision 1 addressing `#issuecomment-8213747998` (2026-12-30):**
   - **Point 1 (GEK octahedron analogue proofs):** Replaced sampled-only checks in `proof.md` §1a with complete self-contained analytic proofs for **all** $r \in [0, 1]$ of the octahedron analogues of GEK Lemmas 2.1, 3.1 (incl. obtuse translation monotonicity and $L(t)-A(t) \ge (\pi/2 - 17/24)t^2 > 0$), Cor. 3.2, Lemma 3.3 (planar $\theta'(\alpha)=1+f(\alpha)$ proving $\psi=\pi$ unique min for any $2\phi\in(0,\pi)$ + direct Leibniz $a'(r), a''(r)$), Cor. 3.4 ($\frac{1}{2}(1-r) > \sigma_w(r)$ on $[0,1]$), Lemma 3.5 (full $O_1$, all 8 faces, exact SOS identities for both opposite faces and 4-face vertex cone giving $\eta_o = 2$, noting extended planes would give $\eta=3$), Lemmas 4.1–4.3 (incl. 3-case obtuse-wedge disconnection proof and $\psi_o'(r) < 0$ on $[0,1]$), plus all-3-edge $\zeta_o = \sqrt{3}/2$, skew-edge separation $\ge \sqrt{2/3}$, and `4*r'' < d_end` check in `prove_theorem_1.py` (`prove_gek_octahedron_lemmas_symbolic()`).
   - **Point 2 (strongest public claimed unrefereed congruent bound):** Verified `10.5281/zenodo.25448100` via DataCite API (`A. Houlberg`, `v2.0.0`, `2026-12-20`, `https://zenodo.org/records/25448100`, $\delta_{\mathrm{pack}}(O) \le 0.972854901$). Added prominently next to Theorem 1 in `proof.md`, `README.md`, `results_t1.json`, `audit_literature.py` (`AUD-06`), and `#14628`, explicitly stating $1 - 4.307893\times 10^{-11}$ is much weaker than `0.972854901` and improves only over the earlier elementary GEK (2011) bound (noting Houlberg's 22 Dec 2026 Palomar record `0.950481232` is translative).
