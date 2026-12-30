# Certified Partial Results for PC-841: Regular Octahedron Packing

**Problem:** [PC-841 · Can regular octahedra pack more densely than Minkowski's lattice?](https://openrsi.foundation/openrsi-physics/commons/p/PC-000841/)

**Status:** **Partial result** (the unrestricted conjecture $\delta_{\mathrm{cong}}(O) \stackrel{?}{=} 18/19$ remains strictly **open**).

We build explicitly on prior accepted OpenRSI-Physics submissions `#86` (problem proposal), `#635` (Xuemin Chi, local bound at radius $10^{-4}$), `#1526` (Qingyun Qian, exact homothetic periodic-motif verifier), `#2790` (Xinglang Zhang & Zhiqing Cui, radius $1/25$ and physical-matrix coordinates), and `#13230` (Yue Ma, moving-frame theorem with unspecified tolerance $\epsilon_0$). We do **not** claim known theorems (Minkowski 1904, Gravel–Elser–Kallus 2011, Betke–Henk 2000, Li–Zong 2025, Lian–Xue 2026, Zou 2026) as new.

---

## Theorem 1 — Complete Nested-Sphere Proof, Certified $\delta_\infty(2,1)$, and Fubini Ridge-Tube Universal Bound

Normalize to the unit-edge regular octahedron $O_1 = \{x \in \mathbb{R}^3 : |x_1|+|x_2|+|x_3| \le 1/\sqrt{2}\}$. SymPy (`scripts/prove_theorem_1.py`, `data/results_t1.json`) certifies:

- Edge length $e_{\mathrm{len}} = 1$, $e_o = 12$ edges, $g_o = 6$ vertices, volume $v_o = \sqrt{2}/3$.
- Dihedral angle $\theta_o = \arccos(-1/3) = 2\arctan(\sqrt{2}) = 2\pi\alpha_o$, where $\alpha_o = \arctan(\sqrt{2})/\pi = 0.3040867239846964\ldots$.
- Vertex solid angle (Girard's theorem for a spherical quadrilateral): $\Omega_v = 4\theta_o - 2\pi = 4\arcsin(1/3) = 1.3593476378\ldots\,\mathrm{sr}$, so $\Omega_v/(4\pi) = \arcsin(1/3)/\pi = 0.1081734480\ldots$.
- **Inscribed vertex cone height:** from $(0,0,1/\sqrt{2})$ to the equator $z=0$ is $1/\sqrt{2}$ (distance to the four opposite faces is $\sqrt{2/3} > 1/\sqrt{2}$), so $O_1$ contains a full cone of solid angle $\Omega_v$ and radius $R$ at every vertex whenever $R \le 1/\sqrt{2}$.
- **Exact bounded-triangle clearance $\zeta_o = \sqrt{3}/2$:** for $p = ((1-r)/\sqrt{2}, r/\sqrt{2}, 0)$ on edge $((1/\sqrt{2},0,0), (0,1/\sqrt{2},0))$ and non-adjacent face $F = \{x - y + z = 1/\sqrt{2},\; x \ge 0,\; y \le 0,\; z \ge 0\}$ (unit normal $n_F = (1,-1,1)/\sqrt{3}$, plane constant $c_F = 1/\sqrt{6}$), the perpendicular distance to the **infinite plane** is $c_F - n_F\cdot p = \sqrt{2/3}\,r$, whose foot has $y = r/(3\sqrt{2}) > 0$ (outside $F$). Minimizing distance over the convex triangle $F$ places the foot on the edge $y=0, x+z=1/\sqrt{2}$ at $t = r/2$, giving exact distance $\zeta_o r = (\sqrt{3}/2)\,r$ (5.72% larger than the plane distance).
- **Exact vertex-exclusion constant $\eta_o = 2$:** attained along the angle bisector $u = (1,-1,-2)/\sqrt{6}$ of a face $F_3$ at a vertex, which makes angle $30^\circ$ with both adjacent edges of $F_3$ ($\sin 30^\circ = 1/2$, hence $|u|/d = 2$).

### 1a. Complete 80-dps Audit of Gravel–Elser–Kallus (2011) `arXiv:1008.2830` Sec. 6

In `arXiv:1008.2830` Sec. 6 (pp. 14–15), the complete octahedron proof is omitted and only the six substituted parameters and Table 2 are stated. We supply the full derivation and verify every entry in 80-dps `python-flint` Arb (`data/results_t1.json`):

- Exact base case: $\delta_\infty(1,1) = \delta_\infty(0,2) = 1/2 - \alpha_o = 0.1959132760\ldots$.
- Table 2 reproduction:
  - $(2,1)$: $t = 1 + \alpha_o = 1.304087$, $\pi_o = 0.304087$, $\hat{\delta}_\infty(2,1) = 5.508790\times 10^{-3}$ (printed `5.5...e-3`).
  - $(1,2)$: $t = 1/2 + 2\alpha_o = 1.108173$, $\pi_o = 0.119101$, $\hat{\delta}_\infty(1,2) = 3.309879\times 10^{-4}$ (printed `3.3...e-4`).
  - $(0,3)$: $t = 3\alpha_o = 0.912260$, $\pi_o = 0.127533$, $\hat{\delta}_\infty(0,3) = 6.865682\times 10^{-7}$ (printed `6.8...e-7`).
- Exact monotonicity of GEK Lemma 4.2 on $[0,1]$: $\psi'(1) = -(w-1)\bigl(\frac{3}{8}\sin(2\pi\alpha_o) + \frac{3}{4\pi}\sin(4\pi\alpha_o)\bigr) = -(w-1)\sqrt{2}\bigl(\frac{1}{4} - \frac{1}{3\pi}\bigr) < 0$ (fixing the p. 15 bullet 4 typo printed as `$r \le 0 \le 1$`, meant `$0 \le r \le 1$`).
- Exact roots of Lemma 3.3 (with $+r^2\sin(2\pi\alpha_o)/(4\pi)$): $\gamma_{o3}^{\mathrm{ex}} = 0.18278664\ldots > 0.182$ and $\gamma_{o4}^{\mathrm{ex}} = 0.33993571\ldots > 0.339$.
- Pearl packing ($k=7, s=4$): $r(7) = 0.03306486\ldots$, $b_o/\delta_\infty(0,3) = 2.074781\times 10^{-6}$ (printed `2.07...e-6`), and $\delta_o^{\mathrm{GEK}} = 1.424479\times 10^{-12}$ (printed `1.42...e-12`).
- Exact 80-dps `mpmath.quad` checks confirm Lemma 3.1 holds strictly at every tested $r \in [0.01, 0.25]$ (slack $-1.05\times 10^{-7}$ at $r=0.01$ to $-1.57\times 10^{-3}$ at $r=0.25$) and Lemma 3.3 holds strictly at every tested $r \in [0.05, 0.339]$ (margin $+9.13\times 10^{-8}$ at $r=0.05$ to $+2.02\times 10^{-4}$ at $r=0.339$).

### 1b. Certified $\delta_\infty(2,1)$ via Convexity and 4D Arb Branch-and-Bound

For a centered wedge $W_0 = \{x \le -|y|/\sqrt{2}\}$ and two disjoint $B$-caps $C_i = \{u_i\cdot x \ge d_i\}$ ($d_i = \cos a_i$, $a_i \in [0,\pi/2]$) avoiding $\mathrm{int}(W_0)$:

- Writing $u_i = (\cos\lambda_i\cos\phi_i, \cos\lambda_i\sin\phi_i, \sin\lambda_i)$ with $|\phi_i| \le \beta/2 = \pi(1-\alpha_o)$, avoiding $W_0$'s edge $(0,0,\pm 1)$ forces $a_i \le \pi/2 - |\lambda_i|$, and avoiding $W_0$'s faces forces $\sin a_i \le \cos\lambda_i\sin(\beta/2 - |\phi_i|)$ whenever $\beta/2 - |\phi_i| < \pi/2$.
- Disjointness of $C_1, C_2$ in $\mathrm{int}(B)$ is equivalent to $a_1 + a_2 \le \arccos(u_1\cdot u_2)$.
- SymPy proves the normalized cap volume $g(a) = F(\cos a) = (1-\cos a)^2(2+\cos a)/4$ satisfies $g'(a) = \frac{3}{4}\sin^3 a \ge 0$ and $g''(a) = \frac{9}{4}\sin^2 a\cos a \ge 0$ on $[0,\pi/2]$. By convexity, maximizing $g(a_1) + g(a_2)$ over $\{0 \le a_i \le A_i,\; a_1 + a_2 \le \bar\psi\}$ always attains its maximum at one of the two extreme points $(\min(A_1,\bar\psi), \min(A_2, \max(0,\bar\psi-a_1)))$ or swapped.
- A rigorous 4D `python-flint` Arb interval branch-and-bound over $(\lambda_1,\phi_1,\lambda_2,\phi_2) \in [0,\pi/2]\times[0,\beta/2]\times[-\pi/2,\pi/2]\times[-\beta/2,\beta/2]$ terminates in **2,911 boxes** (1,456 pruned) and certifies:
  $$\mathrm{vol}(C_1\cup C_2)/\mathrm{vol}(B) \le 0.524210327792159814, \qquad \delta_\infty(2,1) \ge 0.1717029482231438,$$
  within $0.0005$ of the exact extremizer (hemisphere + tangent cap of half-angle $\arccos\sqrt{2/3}$: $1 - \alpha_o - \frac{1}{2} - F(\sqrt{2/3}) = 0.1722029482\ldots$). This improves GEK Table 2's $\hat\delta_\infty(2,1) = 5.5088\times 10^{-3}$ by **$31.17\times$**.

### 1c. Fubini Ridge-Tube Averaging with Exact Vertex-Edge Exclusion

Instead of GEK's $k=7$ pearl-packing graph (which incurs an independent-set factor $1/(2s-1)$ and scales as $r^3$), take every unit-edge octahedron $O_i$ in a packing of $N$ copies inside volume $V$ and trim $d_{\mathrm{end}}$ from both ends of each of its 12 edges to form $J_e$ of length $1 - 2d_{\mathrm{end}}$. Set $V_{\mathrm{exc}} = \bigcup_v B_{\rho_v}(v)$ and $I_e = J_e \setminus \bigcup_{v\notin e} B_{\rho_{\mathrm{exc}}}(v)$ with $\rho_{\mathrm{exc}} = \rho_v + r''$. Under:

- (C1) $d_{\mathrm{end}} > 2\rho_{\mathrm{exc}}$ (so no $O_e$ with a vertex in $B_{\rho_{\mathrm{exc}}}(v)$ has $J_e$ hitting $B_{\rho_{\mathrm{exc}}}(v)$, and no $O_e$ has two distinct segments $J_e$ hitting $B_{\rho_{\mathrm{exc}}}(v)$ since adjacent trimmed segments are separated by $\ge d_{\mathrm{end}}$ and non-adjacent edges by $\ge 1/\sqrt{2}$);
- (C2) $r' \le \zeta_o d_{\mathrm{end}}$ (so $O_e \cap B_{r'}(p)$ is a centered wedge for $p\in J_e$);
- (C3) $\rho_v \ge 2r'$ and $d_{\mathrm{end}} - 2r'' \ge 2r'$ (so for $p\in I_e$, $B_{r'}(p)$ avoids all vertices of other octahedra via $\eta_o = 2$, and for any $x \in B_{r''}(p)$ and $q_0 \in I_{e_0}\cap B_{r''}(x)$, $B_{r'}(q_0)$ is vertex-free with $O_{e_0}$ centered);
- (C4) $r'' \le \gamma_{o3} r'$ (so at most 3 octahedra meet $B_{r''}(p)$, giving empty volume $\ge \delta_\infty(0,3)\cdot\frac{4\pi}{3}(r'')^3$);
- (C5) $2r'' \le \gamma_{o4} r'$ (so every $I_e$ meeting $B_{r''}(x)$ meets $B_{2r''}(q_0)$, limiting multiplicity to at most $s = 4$ distinct edges, $\sum_e |I_e\cap B_{r''}(x)| \le 8r''$);
- (C6) $R = \rho_{\mathrm{exc}} + r_w \le 1/\sqrt{2}$ with $r_w = \zeta_o d_{\mathrm{end}}$ (each $O_v$ contains a cone of solid angle $\Omega_v$ and radius $R$ inside $B_R(v)$; each distinct $O_e\neq O_v$ whose $J_e$ meets $B_{\rho_{\mathrm{exc}}}(v)$ at $p$ contains a full wedge of radius $r_w$ centered at $p$ inside $B_R(v)$, giving volume $\ge \alpha_o\frac{4\pi}{3}r_w^3$). Disjointness yields
  $$M \le \left\lfloor \frac{1 - \Omega_v/(4\pi)}{\alpha_o}\left(\frac{R}{r_w}\right)^3 \right\rfloor, \qquad L_{\mathrm{rem}} \ge 12(1 - 2d_{\mathrm{end}}) - 12M\rho_{\mathrm{exc}}.$$

Note $B_{r''}(p)\subset \mathbb{R}^3\setminus V_{\mathrm{exc}}$ for all $p\in I_e$ (endpoints of $e$ are at distance $\ge d_{\mathrm{end}} > 2\rho_{\mathrm{exc}} > \rho_{\mathrm{exc}}$; all other vertices are at distance $\ge \rho_{\mathrm{exc}} = \rho_v + r''$). Applying Fubini's theorem to $E_{\mathrm{empty}}\setminus V_{\mathrm{exc}}$ yields:
$$\delta_\infty(0,3)\cdot\frac{4\pi}{3}(r'')^3 L_{\mathrm{rem}} N \le \sum_e \int_{I_e}\mathrm{vol}\bigl(B_{r''}(p)\cap (E_{\mathrm{empty}}\setminus V_{\mathrm{exc}})\bigr)\,dp \le 8r''\,\mathrm{vol}(E_{\mathrm{empty}}),$$
so $\mathrm{vol}(E_{\mathrm{empty}}) \ge b_f v_o N$ with $b_f = L_{\mathrm{rem}}\frac{\pi}{6}(r'')^2 v_o^{-1}\delta_\infty(0,3)$ and $\delta_{\mathrm{cong}}(O) \le 1 - b_f/(1+b_f)$.

At $d_{\mathrm{end}} = 0.16$, $\rho_{\mathrm{exc}} = 0.055$ ($R = 0.193564 \le 1/\sqrt{2}$, $r_w = 0.138564$, ratio $7.994757 < 8 \implies M = 7$, $L_{\mathrm{rem}} = 3.54$):
- Using conservative GEK cutoffs ($\gamma_{o3}=0.182, \gamma_{o4}=0.339$): $b_{\mathrm{geom}} = 6.246151\times 10^{-5}$, **$\delta_o \ge 4.2884084363\times 10^{-11}$** (**$30.11\times$** GEK).
- Using Arb-certified exact cutoffs ($\gamma_{o3}=0.1827, \gamma_{o4}=0.3399$): $b_{\mathrm{geom}} = 6.274531\times 10^{-5}$, **$\delta_o \ge 4.3078931541\times 10^{-11}$** (**$30.24\times$** GEK).

*(Context: `arXiv:2612.34187v1`, 21 Dec 2026, Table 1 flags two **unrefereed** December 2026 $SE(3)$ harmonic-analysis LP preprints claiming $0.995449115$ (Xiang, `hexagon:2612.01282v1`) and $0.979959080$ (Houlberg, `teorth/optimizationproblems` PR `#1131`/`#1152`). Those preprints use a completely different global harmonic-analysis method, remain unrefereed, and are neither relied upon nor claimed beaten here. Our bound is a fully elementary, self-contained, 80-dps Arb-certified improvement over the peer-reviewed Gravel–Elser–Kallus (2011) bound $1 - 1.4245\times 10^{-12}$.)*

---

## Theorem 2 — Extended Local Radius ($6/125 > 1/25$), Explicit Moving-Frame Tolerance ($\epsilon_0 = 10^{-10}$), and Exact 2D Kernel

With $B = \frac{1}{3}\begin{pmatrix}2&-1&-3\\3&-2&1\\1&3&-2\end{pmatrix}$ ($|\det B|=38/27$), steps $s\in\{(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,0,1),(1,1,1)\}$, $d_s = Bs$, $n_s = \operatorname{sgn}(d_s)$, and $38w_s = (9,9,9,6,6,6,12)$ (`scripts/prove_theorem_2.py`, `data/results_t2.json`):

### 2a. Global Perturbation Radius $\delta = 6/125 = 0.048$ (Extending `#2790`)

Building directly on `#635` ($\delta = 10^{-4}$) and `#2790` ($\delta = 1/25 = 0.04$), keep the same physical-matrix system $H = H_0 + Z$ ($\|Z_s/w_s\|_F^2 \in \{76/9, 323/24, 133/48\}$, max norm $\sqrt{323/24} = 3.668560\ldots$, and $-\frac{1}{2}\operatorname{tr}(H_0^2) = \frac{4}{13}\|H_0\|_F^2$). Using three exact sharpenings in the body frame $Q_i^\top$ with $\delta = 6/125 = 0.048$ and $r = 49/1000 = 0.049$ ($\delta/r = 48/49 < 1$):

1. Exact $\|Q_i^\top Q_j - I\|_{\mathrm{op}} \le \sqrt{2}\,\delta$, giving $|p_i - p_j| \le \sqrt{6}\,\delta$ and $|D - d_s| \le (2 + \sqrt{2})\delta$.
2. Exact orthogonality of $Q_i^\top y$ to $w := n_s + Q_i^\top p_j$ ($|w_k| \ge 2 - \sqrt{6}\,\delta$, $|w| \le 2\sqrt{3}$), yielding $|Q_i^\top y|_\infty \le r\sqrt{1 - ((2-\sqrt{6}\,\delta)/(2\sqrt{3}))^2} = 0.839468\,r$.
3. Componentwise bound $|w_k| \le 2 + \sqrt{6}\,\delta$ (instead of $|w|_2 \le 7/2$) in $|t_* w|_\infty$, giving total midpoint error
   $$0.16346503937966 < \frac{1}{6} = 0.16666666666667$$
   (margin $0.003202$). For $h = 2\delta = 0.096$, using the AM–GM Hadamard bound $|\det H| \le \|H\|_F^3/(3\sqrt{3})$ and splitting at $\tau_0 = 1/80$ (also verified at $1/100$ with Hadamard):
   - $\tau \ge \tau_0$: $\det(I+H)-1 \ge \tau - \frac{1}{2}h^2 - h^3/(3\sqrt{3}) > \tau/2$ (margin $+2.22\times 10^{-4}$ at $\tau_0 = 1/100$).
   - $0 \le \tau \le 1/80$: $\det(I+H)-1 \ge 0.557488\,\tau + 0.270742\,\|H_0\|_F^2 > \tau/2 + \|H_0\|_F^2/4$.

Hence every packing $ABz + u_z + Q_z O$ with $\|A-I\|_F, \sup_z|u_z|, \sup_z\|Q_z-I\|_F \le 6/125$ has upper density at most $18/19$, with the same equality rigidity as `#635`/`#2790`. Note that the single-face midpoint check crosses $1/6$ at $\delta = 1/20 = 0.05$ (`0.169563 > 1/6`).

### 2b. First Explicit Certified $(\epsilon_0, c)$ for `#13230`'s Moving-Frame Theorem

Closing the gap explicitly noted in `#13230` (*"The local tolerance is unspecified"*), for any $\mathbb{Z}^3$-labelled packing $X_i + Q_i O$ ($Q_i\in SO(3)$) with $|X_{i+e} - X_i - Q_i Be|_2 + \|Q_{i+e}-Q_i\|_F \le \epsilon \le \epsilon_0$ on the three forward steps $e\in\{a,b,c'\}$:

- Exact cube-edge rotation Gram identity: for each pair of distinct normals $(n_a, n_b), (n_b, n_{c'}), (n_{c'}, n_a), (n_{111}, n_{c'})$, the eigenvalues of $n_1 n_1^\top + n_2 n_2^\top$ are $\{0, 2, 4\}$, proving $\|Q'-Q\|_F \le |(Q'-Q)n_1| + |(Q'-Q)n_2|$. Tracing disjoint edges inside $i+[0,1]^3$ yields exact $C_Q = 32\cdot(3/2) = 48$: $\max_{v\in\{0,1\}^3}\|Q_{i+v}-Q_i\|_F \le 48 L_i$.
- Exact SymPy cube operator identities ($\Delta_e = T_e - 1$, $M = \frac{1}{8}(2+\Delta_a)(2+\Delta_b)(2+\Delta_{c'})$):
  - $M - P_a = 0$, $M - P_{ab} = -\frac{1}{8}\Delta_a\Delta_b(2+\Delta_{c'})$, $M - P_{abc} = -\frac{1}{4}(\Delta_a\Delta_b + \Delta_b\Delta_{c'} + \Delta_{c'}\Delta_a) - \frac{3}{8}\Delta_a\Delta_b\Delta_{c'}$.
  - $\bar{J}_s - A_s\Delta_s X = 0$ identically for all three singles and all three pairs; $\bar{J}_{111} - \Delta_{111}X = -\frac{1}{4}\Delta_a\Delta_b\Delta_{c'}X_i$.
- Exact $21\times 21$ cube displacement Jacobian $J_{19}$ has rank $19$, nullity $2$ (precisely the homogeneous 2D kernel $H_0$), proving $\Delta_a\Delta_b\Delta_{c'}u$ lies strictly in the row space of $J_{19}$, giving explicit $C_{E111} = 178.6614$, $C_Z = 530.4963$, $C_{\mathrm{rem}} = 613.5768$, and $L_i/\epsilon \le 82.1919$.
- Minimum cube-edge weight is $9/152$ (vs $(3/38)/2 = 3/76$ lower bound).
- At explicit certified **$\epsilon_0 = 10^{-10}$** (continuous upper cutoff $8.5305\times 10^{-10}$), we obtain:
  - midpoint body-frame error $0.03125000075 < 1/6$,
  - injectivity Lipschitz perturbation $1.8583\times 10^{-9} < 1/2$,
  - cube defect coefficient **$c_1 = 0.058053090 > 9/304$** and homogeneous-kernel coefficient **$> 1/4$**,
  - explicit forward-edge rotation-defect constant **$c_{\mathrm{rot}} = c_1/192 = 0.00030235984$**.

### 2c. Exact Finite-Amplitude 2D Contact-Preserving Kernel

For $M(u,v) = I + uE_1 + vE_2$ spanning the 2D kernel $(Z_7, Z_8)$, SymPy proves:
$$\det M(u,v) = 1 + \frac{3}{38}(u^2 - uv + v^2) + \frac{1}{76}u^3 - \frac{3}{152}u^2v - \frac{3}{152}uv^2 + \frac{1}{76}v^3.$$
Along the `#635`/`#2790` ray $v = -u$, the cubic terms cancel identically to give $\det = 1 + 9u^2/38$, preserving all 7 contact signs up to $|u| = 2/3$ (with density $22500/23759$ at $u = \pm 1/25$ and $144/161$ at $u = 1/2$); however, non-contact short lattice vectors first hit $\|Md\|_1 = 2$ at $|u| = 4/9$ (so the true contact-preserving packing window along this ray ends at $|u| = 4/9$).

---

## Theorem 3 — Bravais-Lattice Landscape, ABAB Twisted Layers, and 3D Toric-Code Certification

From `scripts/prove_theorem_3.py` (`data/results_t3.json`):

| Lattice / Family | Exact $\det$ (tight) | Contacts | Exact density | Gap below $18/19$ |
|---|---:|---:|---:|---:|
| Minkowski (1904, optimal lattice) | $38/27$ | $14$ | $18/19$ ($0.947368$) | $0$ |
| Symmetric 3-fold candidate | $3/2$ | $16$ | $8/9$ ($0.888889$) | $0.058480$ |
| FCC (octet truss) | $2$ | $18$ | $2/3$ ($0.666667$) | $0.280702$ |
| Face-stacked trigonal $[111]$ | $2$ | $8$ | $2/3$ ($0.666667$) | $0.280702$ |
| Sheared trigonal | $56/27$ | $8$ | $9/14$ ($0.642857$) | $0.304511$ |
| BCC (axis-aligned) | $4$ | $6$ | $1/3$ ($0.333333$) | $0.614035$ |
| Simple cubic (axis-aligned) | $8$ | $6$ | $1/6$ ($0.166667$) | $0.780702$ |

- **ABAB $[111]$-stacked twisted double-lattice:** each 2D triangular layer has exact unit-cell area $\sqrt{3}$. Under both unshifted face-to-face stacking and 3-fold-hole-shifted stacking $s_{\mathrm{hole}} = (0, \sqrt{2/3}, 0)$, 44-axis SAT confirms minimum interlayer spacing $h_{\min}(\theta) = 2/\sqrt{3} = 1.1547005\ldots$ and constant density $2/3$ across all tested $\theta \in \{0^\circ, 10^\circ, \dots, 60^\circ\}$.
- **Minkowski 3D toric code (`arXiv:2611.37781v1`, 27 Nov 2026):** integer period matrix $P = 3B$ has $|\det P| = 38$, shortest nonzero $\ell_1$ vector $6$ ($d_Z = 6m$), exact qubit count $n = 3|\det(mP)| = 114m^3 = 19 d_Z^3/36$ (saturating the Minkowski bound for all $m\ge 1$), and shortest nonzero dual vector in $\operatorname{adj}(P^\top)\mathbb{Z}^3$ has $\ell_1$-norm exactly $19$ (matching $d_X = 19m^2$).
- **Exact rational 44-axis SAT controls (`cpp/verify_motif_exact.py`, `data/exact_motif_checks.json`):** Minkowski lattice ($14$ contacts, $18/19$), rational-quaternion rotated Minkowski ($18/19$), mixed-orientation pair ($5/3$ separated, $4/3$ overlapping), and $999/1000$ shrunk Minkowski strictly rejected.

---

## Dynamic Primary-Source Audit Summary

`scripts/audit_literature.py` (`data/audit_report.json`) splits 22 source checks into **12 `checked_by_calculation`** entries (**3 programmatically flagged**: `AUD-04`, `AUD-06`, `AUD-08`; zero hardcoded booleans) and **10 `manual_reading_only`** entries:

- **`AUD-04` (flagged):** GEK `arXiv:1008.2830` p. 15 bullet 4 prints `$r \le 0 \le 1$` (meant `$0 \le r \le 1$`), and $\zeta_o = \sqrt{3}/2$ is exact bounded-triangle distance rather than infinite-plane distance $\sqrt{2/3}$ ($5.72\%$ difference).
- **`AUD-06` (flagged):** `arXiv:2612.34187v1` (21 Dec 2026) Table 1 cites two unrefereed Dec 2026 $SE(3)$ LP preprints (`hexagon:2612.01282v1`: `0.995449115`; `teorth/optimizationproblems` PR `#1131`/`#1152`: `0.979959080`) that postdate the PC-841 card.
- **`AUD-08` (flagged):** `#13230` (29 Dec 2026) explicitly leaves $\epsilon_0$ unspecified; Theorem 2b closes this with explicit Arb-certified $\epsilon_0 = 10^{-10}$, $c_1 = 0.058053090$, $c_{\mathrm{rot}} = 0.00030235984$.
- Unflagged exact checks: `AUD-01` (`0909.0940` Eqs. A9–A10 `18/19`, 14 contacts), `AUD-02` (`1008.2830` Table 2), `AUD-03` (`1008.2830` `2.07e-6`, `1.42e-12`), `AUD-05` (`1008.2830` `gamma_o3=0.182, gamma_o4=0.339`), `AUD-07` (`#2790` `1/25` extended to `6/125`), `AUD-09` (`2304.07833` `4/6^10 = 6.6153e-8 > 6.6e-8`), `AUD-10` (`2611.37781` `n=114m^3, d_X=19m^2`), `AUD-11` (`2612.34187` `Delta_loc = 0.08774`), `AUD-12` (`#635/#2790` ray `1 + 9u^2/38`).

---

## Independent Zero-Warning ISO C++17 Cross-Check & Multi-Start SAT Search

Compiled with `g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck` (zero warnings, zero dependencies; `data/cpp_crosscheck.json`):

| Check | Python / SymPy / Arb | ISO C++17 | Difference |
|---|---:|---:|---:|
| GEK $\delta_o$ (`1008.2830` Sec. 6) | `1.4244788509449e-12` | `1.42447885094486e-12` | `< 1e-25` |
| Fubini $\delta_{\mathrm{new}}$ (cert. $\gamma$) | `4.3078931541399e-11` | `4.30789315454973e-11` | `4.1e-21` |
| Lemma 3.1 exact ($r = 0.12$, GL64) | `0.3452553412592767` | `0.345255341259277` | `3e-16` |
| Lemma 3.3 exact ($r = 0.182$, GL64) | `0.2322869278150622` | `0.232286940422307` | `1.26e-8` (sqrt endpoint) |
| Theorem 2a midpoint error ($\delta = 6/125$) | `0.16346503937966` | `0.163465039379655` | `< 1e-14` |
| Theorem 2c ray ($u = 1/2 \implies 144/161$) | `144/161` exact | `0` abs err | `0` |
| Minkowski 1-, 2-, 4-particle SAT error | `18/19` exact | `4.44089209850063e-16` | machine $\epsilon$ |

Deterministic SplitMix64 multi-start 44-axis SAT search (search evidence only, never a non-existence claim):

- `1,200` perturbed 2-particle Minkowski supercells (independent $SO(3)$ rotation): best $\phi = 0.860950 < 18/19$.
- `1,200` wide random 2-particle motifs (independent $SO(3)$ rotations): best $\phi = 0.468865 < 18/19$.
- `200` perturbed 4-particle Minkowski supercells (independent $SO(3)$ rotations): best $\phi = 0.754579 < 18/19$.
- Count strictly exceeding $18/19$: **`0`**.
