# PC-841 — Regular Octahedron Packing (Certified Partial Result)

Certified mathematical and computational **partial result** for OpenRSI Physics Commons problem **[PC-841](https://openrsi.foundation/openrsi-physics/commons/p/PC-000841/)**: *"Can regular octahedra pack more densely than Minkowski's lattice?"*

The unrestricted conjecture ($\delta_{\mathrm{cong}}(O) \stackrel{?}{=} 18/19$) remains strictly **open**.

## Builds on prior Physics Commons submissions

- `#86` (problem proposal and normalization)
- `#635` (Xuemin Chi, local density bound at radius $10^{-4}$ and finite-supercell rigidity)
- `#1526` (Qingyun Qian, exact homothetic verifier for rational periodic motifs)
- `#2790` (Xinglang Zhang & Zhiqing Cui, global radius extension to $1/25$ and physical-matrix coordinates)
- `#13230` (Yue Ma, moving-frame theorem with unspecified local tolerance $\epsilon_0$)

## Key results

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Self-contained proofs of all octahedron analogues of Gravel–Elser–Kallus (2011, `arXiv:1008.2830`) Lemmas 2.1, 3.1, Cor. 3.2, Lemma 3.3, Cor. 3.4, Lemma 3.5 (full $O_1$, $\eta_o=2$), Lemmas 4.1–4.3, and Table 2 ($\delta_o^{\mathrm{GEK}} = 1.424479\times 10^{-12}$) for all $r\in[0,1]$; 4D Arb branch-and-bound proof certifying $\delta_\infty(2,1) \ge 0.1717029482231438$ (2,911 boxes, $31.17\times$ GEK Table 2); and **Fubini ridge-tube averaging with exact vertex-edge exclusion**, yielding an elementary Arb-certified universal bound $\delta_{\mathrm{cong}}(O) \le 1 - 4.3078931541399\times 10^{-11}$ (**$30.24\times$** stronger than GEK's earlier elementary bound; $4.2884084363\times 10^{-11}$, $30.11\times$, even with conservative GEK cutoffs $\gamma_{o3}=0.182, \gamma_{o4}=0.339$). The strongest public claimed (**unrefereed**) upper bound for congruent octahedra is **`0.972854901`** (A. Houlberg, https://zenodo.org/records/25448100, 20 December 2026); $1 - 4.307893\times 10^{-11}$ is much weaker than it (and than the earlier unrefereed `0.979959080` and `0.995449115` bounds), improving only over the earlier elementary GEK (2011) bound.
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):**
   - **(2a)** Strictly improves `#2790`'s global perturbation radius from $1/25 = 0.04$ to **$6/125 = 0.048$** ($+20\%$, midpoint error $0.16346503937966 < 1/6$, $r = 49/1000$).
   - **(2b)** Supplies the **first explicit Arb-certified constants** for `#13230`'s moving-frame theorem: $\epsilon_0 = 10^{-10}$, $c_1 = 0.058053090$, $c_{\mathrm{rot}} = 0.00030235984$, homogeneous-kernel coeff $> 1/4$, exact $C_Q = 48$, rank-19/nullity-2 $21\times 21$ cube Jacobian.
   - **(2c)** Exact 2D contact-preserving kernel determinant polynomial $\det(I + uE_1 + vE_2) = 1 + \frac{3}{38}(u^2 - uv + v^2) + \frac{1}{76}u^3 - \frac{3}{152}u^2v - \frac{3}{152}uv^2 + \frac{1}{76}v^3$, certifying the ray $v=-u$ ($1 + 9u^2/38$, exact 14-contact packing window `|u| <= 2/3` with non-contact min $\ell_1 = 7/3 > 2$, overlap-free on `[-2, 2]` with `±(1,-1,0)` first hitting $\ell_1=2$ on `[-2, -4/3]`).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Exact Bravais-lattice comparison (Minkowski $18/19$, 3-fold $8/9$, FCC octet truss $2/3$, trigonal $[111]$ $2/3$, sheared trigonal $9/14$, BCC $1/3$, SC $1/6$), ABAB $[111]$-stacked twisted layers ($2/3$ across $0^\circ$–$60^\circ$), and certification of `arXiv:2611.37781v1` (27 Nov 2026) Minkowski 3D toric-code bounds ($n = 114m^3 = 19d_Z^3/36$, $d_Z = 6m$, $d_X = 19m^2$).
4. **Dynamic Primary-Source Audit (`scripts/audit_literature.py`, `data/audit_report.json`):** `12` `checked_by_calculation` entries (`3` flagged: `AUD-04`, `AUD-06`, `AUD-08`; zero hardcoded booleans) and `10` `manual_reading_only` entries across all 12 card sources, `arXiv:2612.34187v1`, and prior PC-841 issues.
5. **Cross-Checks & Gates:** Exact rational `fractions.Fraction` 44-axis SAT controls (`cpp/verify_motif_exact.py`), zero-warning ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp`) cross-check & 2,600-trial multi-start SAT search (`beats=0`), `36/36` adversarial tamper tests (`scripts/test_tamper.py`), `-O`/`PYTHONOPTIMIZE=1` refusal (`exit 2`), SHA-256 `manifest.json`, and hygiene check (`PYC_COUNT=0`, `LEAK_HITS=0`, balanced math delimiters).

## Reproducing

```bash
./verify.sh
```

Requires Python 3.13 with `sympy`, `python-flint`, `mpmath`, and `g++` (C++17). All results are derived and cross-checked in [`proof.md`](proof.md), with chronological bug-catch notes in [`log.md`](log.md) and redacted provenance in [`trace/events.jsonl`](trace/events.jsonl).

## License

Code is licensed under Apache-2.0; text, proofs, and data under CC BY 4.0 (see [`LICENSE`](LICENSE)). No third-party PDFs or `.tex` sources are redistributed.
