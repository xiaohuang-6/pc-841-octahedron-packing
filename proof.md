# Certified Partial Results for PC-841: Regular Octahedron Packing

**Problem:** [PC-841 · Can regular octahedra pack more densely than Minkowski's lattice?](https://openrsi.foundation/openrsi-physics/commons/p/PC-000841/)

**Status:** **Partial result** (the unrestricted conjecture $\delta_{\mathrm{cong}}(O) \stackrel{?}{=} 18/19$ remains strictly **open**).

We build explicitly on prior accepted OpenRSI-Physics submissions `#86` (problem proposal), `#635` (Xuemin Chi, local bound at radius $10^{-4}$), `#1526` (Qingyun Qian, exact homothetic periodic-motif verifier), `#2790` (Xinglang Zhang & Zhiqing Cui, radius $1/25$ and physical-matrix coordinates), and `#13230` (Yue Ma, moving-frame theorem with unspecified tolerance $\epsilon_0$). We do **not** claim known theorems (Minkowski 1904, Gravel–Elser–Kallus 2011, Betke–Henk 2000, Li–Zong 2025, Lian–Xue 2026, Zou 2026) as new.

---

## Theorem 1 — Complete Proofs of GEK Octahedron Analogues, Certified $\delta_\infty(2,1)$, and Fubini Ridge-Tube Universal Bound

> **Strongest public claimed upper bound (context):** The strongest public claimed (**unrefereed**) upper bound for congruent packings of regular octahedra in $\mathbb{R}^3$ is **`0.972854901`** (A. Houlberg, *A Zero-Inflation Upper Bound $\delta_{\mathrm{pack}}(O) \le 0.972854901$ for Congruent Packings of Regular Octahedra in $\mathbb{R}^3$*, Zenodo `v2.0.0`, 20 December 2026, DOI `10.5281/zenodo.25448100`, https://zenodo.org/records/25448100; metadata verified via DataCite API). Our elementary bound $1 - 4.3078931541399\times 10^{-11}$ is **much weaker** than `0.972854901` (and weaker than the earlier unrefereed bounds `0.979959080` and `0.995449115`), being an improvement only over the earlier peer-reviewed elementary Gravel–Elser–Kallus (2011) bound $1 - 1.424479\times 10^{-12}$. (Houlberg's subsequent 22 Dec 2026 Palomar record `0.950481232` applies to *translative* packings $\delta_T(O)$, not congruent packings.)

Normalize to the unit-edge regular octahedron $O_1 = \{x \in \mathbb{R}^3 : |x_1|+|x_2|+|x_3| \le 1/\sqrt{2}\}$. Let $h = 1/\sqrt{2}$. SymPy (`scripts/prove_theorem_1.py`, `data/results_t1.json`) certifies:

- Edge length $e_{\mathrm{len}} = 1$, $e_o = 12$ edges, $g_o = 6$ vertices, volume $v_o = \sqrt{2}/3$.
- Dihedral angle $\theta_o = \arccos(-1/3) = 2\arctan(\sqrt{2}) = 2\pi\alpha_o$, where $\alpha_o = \arctan(\sqrt{2})/\pi = 0.3040867239846964\ldots$ ($\theta_o \in (\pi/2, \pi)$ is obtuse: $\cos\theta_o = -1/3$, $\sin\theta_o = 2\sqrt{2}/3$, $\sin(2\theta_o) = -4\sqrt{2}/9$, $\sin(\pi\alpha_o) = \sqrt{2/3}$).
- Vertex solid angle (Girard's theorem for a spherical quadrilateral): $\Omega_v = 4\theta_o - 2\pi = 4\arcsin(1/3) = 1.3593476378\ldots\,\mathrm{sr}$, so $\Omega_v/(4\pi) = \arcsin(1/3)/\pi = 0.1081734480\ldots$.
- **Inscribed vertex cone height:** from $(0,0,h)$ to the equator $z=0$ is $h = 1/\sqrt{2}$ (distance to the four opposite faces is $\sqrt{2/3} > 1/\sqrt{2}$), so $O_1$ contains a full cone of solid angle $\Omega_v$ and radius $R$ at every vertex whenever $R \le 1/\sqrt{2}$.
- **Exact bounded-triangle clearance $\zeta_o = \sqrt{3}/2$ (all 8 faces, $0 \le r \le 1/2$):** for $p = ((1-r)h, rh, 0)$ on edge $v_x v_y$ ($0 \le r \le 1/2$):
  1. The two adjacent faces $F_{+++}, F_{++-}$ share edge $v_x v_y$.
  2. For the non-adjacent face $F_{+-+} = \{x-y+z=h,\; x\ge 0,\; y\le 0,\; z\ge 0\}$ (normal $n_F=(1,-1,1)/\sqrt{3}$, plane constant $c_F=1/\sqrt{6}$), the foot of $p$ on the infinite plane has $y = r/(3\sqrt{2}) > 0$ (outside $F_{+-+}$), so the closest point lies on $\partial F_{+-+}$. Checking all three edges: on $y=0, x+z=h$, $|p - ((1-t)h, 0, th)|^2 = (t-r/2)^2 + \frac{3}{4}r^2 \ge \frac{3}{4}r^2$ (attained at $t = r/2 \in [0, 1/4]$); on $z=0, x-y=h$, $|p - (h+q_y, q_y, 0)|^2 = r^2 + 2q_y^2 \ge r^2 > \frac{3}{4}r^2$; on $x=0, -y+z=h$ (with $q_y \le 0$), $|p-q|^2 \ge ((1-r)^2 + r^2)h^2 \ge \frac{1}{4} > \frac{3}{16} \ge \frac{3}{4}r^2$. By symmetry, $F_{+--}$ has the same exact distance $\frac{\sqrt{3}}{2}r$, and $F_{-++}, F_{-+-}$ have distance $\frac{\sqrt{3}}{2}(1-r) \ge \frac{\sqrt{3}}{2}r$.
  3. The two opposite faces $F_{--+}, F_{---}$ have plane distance $(p_x + p_y + h)/\sqrt{3} = 2h/\sqrt{3} = \sqrt{2/3} > \sqrt{3}/4 \ge \frac{\sqrt{3}}{2}r$.
  *(Note: infinite-plane distance to $F_{+-+}$ is $\sqrt{2/3}\,r$, $5.72\%$ smaller than the exact bounded-triangle distance $\zeta_o r = \frac{\sqrt{3}}{2}r$.)*
- **Non-adjacent edge separation:** parallel opposite edges of $O_1$ are at distance $\sqrt{2}\,h = 1$. For skew non-adjacent edges $p = ((1-a)h, ah, 0)$ and $q = (-(1-b)h, 0, bh)$ ($a,b\in[0,1]$), Cauchy–Schwarz gives $3((2-a-b)^2 + a^2 + b^2) \ge ((2-a-b)+a+b)^2 = 4$, so $|p-q|^2 \ge \frac{4}{3}h^2 = \frac{2}{3}$, i.e. $|p-q| \ge \sqrt{2/3} > 1/\sqrt{2}$.

### 1a. Complete Self-Contained Proofs of the Octahedron Analogues of GEK (2011)

In `arXiv:1008.2830` Sec. 6 (pp. 14–15), Gravel, Elser, and Kallus omit the octahedron proofs and state only the substituted parameters and Table 2. Because the octahedron dihedral angle $\theta_o = 2\pi\alpha_o = \arccos(-1/3) \in (\pi/2, \pi)$ is **obtuse** and each vertex meets **four** faces rather than three, we prove every octahedron analogue required by Theorem 1c directly for **all** $r \in [0, 1]$ (not merely at sampled radii); symbolic steps are asserted in `prove_gek_octahedron_lemmas_symbolic()` (`scripts/prove_theorem_1.py`):

- **Definitions & Lemma 2.1 analogue (Monotonicity):** Fix a unit ball $B$. A *$B$-cap* is $H \cap B$ for a closed half-space $H$; a *$B$-wedge* is $H_1 \cap H_2 \cap B$ whose boundary planes meet at dihedral angle $\theta_o = 2\pi\alpha_o$. Let $\mathcal{K}_o(c,w,r)$ be the set of families of at most $c$ $B$-caps and at most $w$ $B$-wedges with pairwise disjoint interiors, containing at least one *centered* $B$-wedge (edge through $0$), such that every cap and every wedge edge meets $\overline{B_r}$ (with $\mathcal{K}_o(c,w,\infty)$ dropping the $\overline{B_r}$ condition), and define $\delta_r^o(c,w) = \inf_{K\in\mathcal{K}_o(c,w,r)}(1 - \mathrm{vol}(K)/\mathrm{vol}(B))$. For any $B$-cap $C = H_1\cap B$, choose a half-space $H_2 \supset B$ whose boundary makes angle $\theta_o$ with $\partial H_1$ (possible since $B$ is bounded); then $C = H_1\cap H_2\cap B$ is a $B$-wedge. Adding zero-volume boundary-tangent wedges gives $\mathcal{K}_o(c,w,\infty) \subseteq \mathcal{K}_o(c',w',\infty)$ and hence $\delta_\infty^o(c,w) \ge \delta_\infty^o(c',w')$ whenever $w \le w'$ and $c+w \le c'+w'$.

- **Lemma 3.1 analogue (all $r \in [0, 1]$):** *Let $W = H_1\cap H_2\cap B$ be a $B$-wedge of angle $\theta_o = 2\pi\alpha_o$ with $0 \notin \mathrm{int}(W)$ and edge distance $d \le r \le 1$ from $0$. Then*
  $$\frac{\mathrm{vol}(W)}{\mathrm{vol}(B)} \le B_o(r) := \alpha_o + \frac{3r}{8}\sin(2\pi\alpha_o) + \frac{3r^2}{8\pi}\sin(4\pi\alpha_o).$$
  *Proof.* For a $B$-cap with $0 \notin \mathrm{int}(C)$, $\mathrm{vol}(C)/\mathrm{vol}(B) \le 1/2$ trivially. For a $B$-wedge, since $0 \notin \mathrm{int}(H_1\cap H_2)$, assume WLOG $0 \notin \mathrm{int}(H_1)$. Choose coordinates with the edge $E = \partial H_1\cap\partial H_2$ parallel to the $z$-axis, $H_1 = \{y \ge d_1\}$ ($d_1 \ge 0$), and $H_2 = \{(x-x_e)\sin\theta_o - (y-d_1)\cos\theta_o \ge 0\}$ (reflecting $x\mapsto -x$ if needed). Since $\theta_o \in (\pi/2,\pi)$, we have $-\cos\theta_o = 1/3 > 0$, so $H_2$ imposes a *lower* bound $y \ge y_2(x)$. Translating $(H_1,H_2)$ by $(0,-d_1)$ to $W' = H_1'\cap H_2'\cap B$ sends every slice point $(x,y,z) \in W$ (which has $d_1 \le y \le \sqrt{1-x^2-z^2}$) to $(x,y-d_1,z) \in W'$ (since $0 \le y-d_1 \le y \le \sqrt{1-x^2-z^2}$ and $y-d_1 \ge y_2(x)-d_1$), proving $\mathrm{vol}(W) \le \mathrm{vol}(W')$, with new edge distance $d' = |x_e| \le \sqrt{x_e^2+d_1^2} = d \le r$. If $x_e \ge 0$, then $W' \subseteq W_0 := \{y\ge 0,\; x\sin\theta_o - y\cos\theta_o \ge 0\}\cap B$, giving $\mathrm{vol}(W')/\mathrm{vol}(B) \le \alpha_o \le B_o(r)$. If $x_e = -d' < 0$, then $W_0 \subset W'$ and $J := W'\setminus W_0 = \{y\ge 0,\; -d'\sin\theta_o \le x\sin\theta_o - y\cos\theta_o < 0\}\cap B$. Under the orthogonal rotation $t = -(x\sin\theta_o - y\cos\theta_o) \in [0, d'\sin\theta_o]$, $v = x\cos\theta_o + y\sin\theta_o$, setting $c = -\cot\theta_o = 1/(2\sqrt{2}) > 0$, the condition $y = t\cos\theta_o + v\sin\theta_o \ge 0$ is $v \ge ct$. Since $d' \le 1$, we have $t \le \sin\theta_o = 1/\sqrt{1+c^2}$ so $ct \le \sqrt{1-t^2}$, and the slice area of $J$ at $t$ is
  $$A(t) = \int_{ct}^{\sqrt{1-t^2}} 2\sqrt{1-t^2-v^2}\,dv = (1-t^2)\arccos\!\left(\frac{ct}{\sqrt{1-t^2}}\right) - ct\sqrt{1-(1+c^2)t^2}.$$
  Using $\arccos(u) \le \frac{\pi}{2} - u$ for $u \in [0,1]$ and $1 - \sqrt{1-s} = s/(1+\sqrt{1-s}) \le s$ for $s \in [0,1]$, compare $A(t)$ against the linear envelope $L(t) := \frac{\pi}{2} - 2ct$:
  $$L(t) - A(t) \ge \frac{\pi}{2}t^2 - ct\bigl[(1-\sqrt{1-t^2}) + (1-\sqrt{1-(1+c^2)t^2})\bigr] \ge t^2\left(\frac{\pi}{2} - c(2+c^2)t\right).$$
  Because $1+c^2 = 9/8$ (so $2+c^2 = 17/8$) and $t \le \sin\theta_o = 2\sqrt{2}/3$, we get $c(2+c^2)t \le \frac{1}{2\sqrt{2}}\cdot\frac{17}{8}\cdot\frac{2\sqrt{2}}{3} = \frac{17}{24} < \frac{\pi}{2}$, hence $L(t) - A(t) \ge (\frac{\pi}{2} - \frac{17}{24})t^2 > 0$ for all $t \in (0, d'\sin\theta_o]$. Integrating gives
  $$\frac{\mathrm{vol}(J)}{\mathrm{vol}(B)} \le \frac{3}{4\pi}\int_0^{d'\sin\theta_o}\!\left(\frac{\pi}{2} - 2ct\right)dt = \frac{3d'}{8}\sin\theta_o + \frac{3(d')^2}{4\pi}\cos\theta_o\sin\theta_o = \frac{3d'}{8}\sin(2\pi\alpha_o) + \frac{3(d')^2}{8\pi}\sin(4\pi\alpha_o).$$
  Finally, $B_o'(d) = \frac{3}{8}\sin(2\pi\alpha_o) + \frac{3d}{4\pi}\sin(4\pi\alpha_o) = \sqrt{2}(\frac{1}{4} - \frac{d}{3\pi}) > 0$ on $[0, 1]$, so $B_o(d') \le B_o(r)$. $\square$

- **Corollary 3.2 analogue:** For any $K \in \mathcal{K}_o(c,w,r)$ ($0 \le r \le 1$, containing a centered wedge), no other cap or wedge contains $0$ in its interior. Applying Lemma 3.1 to the $w-1$ remaining wedges and $\mathrm{vol}(C)/\mathrm{vol}(B) \le 1/2$ to the $c$ caps gives
  $$\delta_r^o(c,w) \ge \psi_o(r) := 1 - \left(\alpha_o w + \frac{c}{2}\right) - (w-1)\left(\frac{3r}{8}\sin(2\pi\alpha_o) + \frac{3r^2}{8\pi}\sin(4\pi\alpha_o)\right).$$

- **Lemma 3.3 analogue (all $r \in [0, 1]$, direct Leibniz proof — no Gauss–Bonnet required):** *Let $W$ be a $B$-wedge of angle $\theta_o = 2\pi\alpha_o$ with $0 \notin \mathrm{int}(W)$ intersecting $\overline{B_r}$ ($0 \le r \le 1$). Then*
  $$\frac{\sigma(W\cap\partial B)}{\sigma(\partial B)} \ge \sigma_w(r) := \alpha_o - \frac{r}{2}\sin(\pi\alpha_o) + \frac{r^2}{4\pi}\sin(2\pi\alpha_o),$$
  *and any $B$-cap $C$ intersecting $\overline{B_r}$ satisfies $\sigma(C\cap\partial B)/\sigma(\partial B) \ge \frac{1}{2}(1-r)$.*
  *Proof.* The cap bound is Archimedes' hat-box theorem. For a wedge $W = H_1\cap H_2\cap B$ containing $q \in \overline{B_r}$, shrink to $W' = \{n_1\cdot x \le n_1\cdot q,\; n_2\cdot x \le n_2\cdot q\}\cap B \subseteq W$ (same normals, edge $E'$ through $q$, so distance $r_0 \le |q| \le r$ from $0$, and still $0 \notin \mathrm{int}(W')$). Align $E'$ parallel to the $z$-axis at $(-r_0, 0, z)$ and integrate the circular arc length $\ell(z)$ on $|(x,y)| = \rho := \sqrt{1-z^2}$: $\sigma(W'\cap\partial B) = \int_{-1}^1 \frac{\ell(z)}{\sqrt{1-z^2}}\,dz$. For each $|z| < \sqrt{1-r_0^2}$ (where $r_0 < \rho$), let the sector of opening angle $2\phi = 2\pi\alpha_o \in (0, \pi)$ from $(-r_0, 0)$ have bisector direction $\psi \in [0, \pi]$. A ray at angle $\alpha$ exits the circle at distance $t(\alpha) = r_0\cos\alpha + \sqrt{\rho^2 - r_0^2\sin^2\alpha}$ and polar angle $\theta(\alpha)$ satisfying (verified symbolically)
  $$\theta'(\alpha) = 1 + f(\alpha), \qquad f(\alpha) := \frac{r_0\cos\alpha}{\sqrt{\rho^2 - r_0^2\sin^2\alpha}}, \qquad f'(\alpha) = \frac{-r_0(\rho^2-r_0^2)\sin\alpha}{(\rho^2 - r_0^2\sin^2\alpha)^{3/2}}.$$
  Because $f(\alpha)$ is even, $2\pi$-periodic, and strictly increasing in $\cos\alpha$, and $\cos(\psi+\phi) - \cos(\psi-\phi) = -2\sin\psi\sin\phi < 0$ for all $\psi\in(0,\pi)$ and $\phi\in(0,\pi/2)$, we have $\ell'(\psi) = \rho(f(\psi+\phi) - f(\psi-\phi)) < 0$ on $(0,\pi)$. Thus $\ell(\psi)$ is uniquely minimized at $\psi = \pi$ (bisector pointing away from $0$; note that this configuration $W_\star$ also satisfies $0\notin\mathrm{int}(W_\star)$ and $\ell_\star(z) = 0$ for $|z| \ge \sqrt{1-r_0^2}$, where $\ell(z) \ge 0$ trivially). For $W_\star$ with $r_0 = r$, the slice arc half-angle for $|z| < \sqrt{1-r^2}$ is $w(z) = \arccos(r\sin(\pi\alpha_o)/\rho) - (\frac{\pi}{2}-\pi\alpha_o)$, giving fractional area
  $$a(r) = \frac{1}{\pi}\int_0^{\sqrt{1-r^2}}\!\left(\arccos\!\frac{r\sqrt{2/3}}{\sqrt{1-z^2}} - \left(\frac{\pi}{2}-\pi\alpha_o\right)\right)dz.$$
  The boundary term at $z=\sqrt{1-r^2}$ vanishes identically (since $\arccos\sqrt{2/3} = \frac{\pi}{2}-\pi\alpha_o$), so Leibniz differentiation gives, for $0 < r < 1$:
  $$a'(r) = -\frac{1}{\pi}\int_0^{\sqrt{1-r^2}} \frac{\sqrt{2/3}}{\sqrt{1-z^2-\frac{2}{3}r^2}}\,dz = -\frac{\sqrt{2}}{\pi\sqrt{3}}\arcsin\!\left(\frac{\sqrt{1-r^2}}{\sqrt{1-\frac{2}{3}r^2}}\right) = -\frac{\sqrt{6}}{3\pi}\arctan\!\left(\frac{\sqrt{3(1-r^2)}}{r}\right).$$
  Differentiating once more yields
  $$a''(r) = \frac{\sqrt{2}}{\pi\sqrt{1-r^2}\,(3-2r^2)}.$$
  Both $\sqrt{1-r^2}$ and $3-2r^2$ are positive and strictly decreasing on $[0,1)$, so $a''(r) \ge a''(0) = \frac{\sqrt{2}}{3\pi} = \frac{1}{2\pi}\sin(2\pi\alpha_o)$ on $[0,1)$. Together with $a(0) = \alpha_o$ and $\lim_{r\to 0^+} a'(r) = -\frac{1}{\sqrt{6}} = -\frac{1}{2}\sin(\pi\alpha_o)$, Taylor's theorem with integral remainder gives $a(r) = a(0) + ra'(0) + \int_0^r(r-t)a''(t)\,dt \ge \sigma_w(r)$ for all $r \in [0, 1]$. Moreover $\sigma_w'(r) = -\frac{1}{\sqrt{6}} + \frac{\sqrt{2}}{3\pi}r < 0$ on $[0,1]$, so $\sigma(W\cap\partial B)/\sigma(\partial B) \ge a(r_0) \ge \sigma_w(r_0) \ge \sigma_w(r)$. $\square$

- **Corollary 3.4 analogue:** For every $r \in [0, 1]$, the difference $\frac{1}{2}(1-r) - \sigma_w(r) = (\frac{1}{2}-\alpha_o) + (-\frac{1}{2}+\frac{1}{\sqrt{6}})r - \frac{\sqrt{2}}{6\pi}r^2$ has strictly negative $r$ and $r^2$ coefficients and value $0.0291352068 > 0$ at $r = 1$, so $\frac{1}{2}(1-r) > \sigma_w(r)$ on all of $[0, 1]$. If $q+1$ non-overlapping $B$-wedges/caps (at least one centered, hence all others satisfy $0\notin\mathrm{int}(W)$) intersect $\overline{B_r}$, their covered fraction of $\partial B$ is at least $\alpha_o + q\sigma_w(r)$. For $q=3$ (resp. $q=4$), 80-dps Arb bisection finds exact roots $\gamma_{o3}^{\mathrm{ex}} = 0.18278664\ldots > 0.182$ and $\gamma_{o4}^{\mathrm{ex}} = 0.33993571\ldots > 0.339$, so at most $3$ (resp. $4$) non-overlapping wedges/caps intersect $B_{\gamma_{o3}}$ (resp. $B_{\gamma_{o4}}$) (and by scale invariance, for any ball $B$ and concentric $B_{\gamma_{oq}r}$).

- **Lemma 3.5 analogue ($\eta_o = 2$, proved for the full octahedron $O_1$, all 8 faces):** *If a unit-edge regular octahedron $O_1$ has all 6 vertices at distance $\ge 2r$ from $p$ and $p \notin \mathrm{int}(O_1)$, then $O_1 \cap B_r(p)$ is empty, zero-volume tangent, a $B_r(p)$-cap, or a $B_r(p)$-wedge.*
  *Proof.* By $O_h$ symmetry of $O_1$, assume $p = (x,y,z)$ with $x \ge y \ge z \ge 0$; since $p \notin \mathrm{int}(O_1)$, $s := x+y+z-h \ge 0$ ($h = 1/\sqrt{2}$), and the nearest vertex is $v_x = (h,0,0)$.
  1. *The 4 opposite ($x$-negative) faces:* for any $q = (q_x, q_y, q_z)$ in $F_{-\pm\pm}$ ($q_x \le 0$), $(-q_x, |q_y|, |q_z|) \in F_{-++}$ is no farther from $p$ since $y, z \ge 0$, so $F_{-++} = \{q_x\le 0, q_y\ge 0, q_z\ge 0, -q_x+q_y+q_z=h\}$ is closest. Its minimizer $q^*$ must have $q_x^* = 0$: if $q_x < 0$ and $q_y > 0$, moving along $(1,-1,0)$ gives $\nabla(\frac{1}{2}|q-p|^2)\cdot(1,-1,0) = (q_x - q_y) - (x - y) < 0$; similarly along $(1,0,-1)$ if $q_z > 0$; and at $(-h,0,0)$, moving along $(1,1,0)$ gives $-(h+x+y) < 0$. Thus $q^*$ lies on edge $v_y v_z = \{q_x=0, q_y+q_z=h, q_y,q_z\ge 0\}$. Set $u = x-y \ge 0$, $v = y-z \ge 0$. If $v \le h$, the unconstrained minimizer $q_y = (h+v)/2 \in [h/2, h]$ lies on $v_y v_z$, and SymPy confirms
     $$4|p - q^*|^2 - |p - v_x|^2 = 4hu + 2hv + s^2 + 2u^2 + 2uv \ge 0$$
     (equality iff $u=v=s=0$, the face centroid $(h/3,h/3,h/3)$). If $v > h$, then $q^* = v_y = (0,h,0)$; setting $w = v - h > 0$, SymPy confirms
     $$4|p - v_y|^2 - |p - v_x|^2 = 3h^2 + 8hu + 6hw + 6hz + 3u^2 + 6uw + 6uz + 6w^2 + 12wz + 9z^2 > 0.$$
     Hence every $x$-negative face has distance $\ge \frac{1}{2}|p-v_x| \ge r$ from $p$, so $\mathrm{int}(B_r(p))$ misses all 4.
  2. *The 4 vertex-incident ($x$-positive) faces:* shift to $(X,Y,Z) = (h-x, y, z)$, so $Y \ge Z \ge 0$ and $s = Y+Z-X \ge 0$. Each finite face $F_{+\pm\pm}$ is contained in the corresponding infinite cone face $\tilde F_{+\pm\pm}$. Three elementary reflections/swaps order the cone distances: $q\in F_{++-}\mapsto (q_X,q_Y,-q_Z)\in F_{+++}$ changes $|p-q|^2$ by $4Zq_Z \le 0$; $q\in F_{+-+}\mapsto (q_X,q_Z,q_Y)\in F_{++-}$ changes $|p-q|^2$ by $-2(Y-Z)(q_Z-q_Y) \le 0$; $q\in F_{+--}\mapsto (q_X,-q_Y,q_Z)\in F_{+-+}$ changes $|p-q|^2$ by $4Yq_Y \le 0$. Thus $d(p,\tilde F_{+++}) \le d(p,\tilde F_{++-}) \le d(p,\tilde F_{+-+}) \le d(p,\tilde F_{+--})$. Rewriting $(x',y',z') = (Y,Z,-X)$ (so $x' \ge y' \ge 0$, $s = x'+y'+z' \ge 0$), the 3rd face $\tilde F_{+-+}$ is spanned by $e_2 = (0,1,-1)/\sqrt{2}$ and $e_3 = (-1,0,-1)/\sqrt{2}$. Its projection's $e_3$-barycentric coordinate is $-\frac{\sqrt{2}}{3}(2x'+y'+z') = -\frac{\sqrt{2}}{3}(s+x') \le 0$, and $p\cdot e_2 - p\cdot e_3 = (x'+y')/\sqrt{2} \ge 0$, so the closest point lies at $0$ (distance $|p-v_x| \ge \frac{1}{2}|p-v_x|$) or on ray $e_2$, where SymPy verifies
     $$4\,d(p,\tilde F_{+-+})^2 - |p-v_x|^2 = 2(x'-y')(x'+2y') + (x'-y')^2 + (s-(x'-y'))^2 \ge 0$$
     (equality iff $x'=y'$ and $s=0$, the face bisector at $30^\circ$ from adjacent edges, giving $\eta_o = 2$ exactly — note extended planes alone would give $\eta = 3$, not $2$).
  3. *Conclusion:* $\mathrm{int}(B_r(p))$ misses all 6 faces except possibly the two adjacent faces $F_{+++}, F_{++-}$ (sharing edge $v_x v_y$, dihedral angle $\theta_o$). If $O_1\cap\mathrm{int}(B_r(p)) = \emptyset$, the intersection has zero volume. Otherwise pick $q_0 \in \mathrm{int}(O_1)\cap\mathrm{int}(B_r(p))$; for any $q \in H_{+++}\cap H_{++-}\cap\mathrm{int}(B_r(p))$, the segment $[q_0,q] \subset H_{+++}\cap H_{++-}\cap\mathrm{int}(B_r(p))$ cannot exit $O_1$ through any of the other 6 faces, so $q \in O_1$. Taking closures gives $O_1\cap B_r(p) = H_{+++}\cap H_{++-}\cap B_r(p)$ (a wedge, or a cap if $\mathrm{int}(B_r(p))$ misses $F_{++-}$ too). $\square$

- **Lemma 4.1 analogue:** If $t_o := \alpha_o w + c/2 > 1$, let $\kappa_o(c,w) := \frac{2(c/2 + w\alpha_o - 1)}{c + (w-1)\sin(\pi\alpha_o)} \in (0,1)$. For any $r < \kappa_o(c,w)$, if all $c$ caps and $w$ wedges (one centered, others with $0\notin\mathrm{int}(W)$) intersected $\overline{B_r}$, Lemma 3.3 (dropping the nonnegative $+\frac{r^2}{4\pi}\sin(2\pi\alpha_o)$ term) would give covered fraction $\ge w\alpha_o - (w-1)\frac{r}{2}\sin(\pi\alpha_o) + \frac{c}{2}(1-r) > 1$, contradicting disjointness. Hence at least one cap or wedge misses $\overline{B_r}$, leaving a configuration in $\mathcal{K}_o(c-1,w,\infty)$ (if $c\ge 1$, since $\delta_\infty^o(c,w-1) \ge \delta_\infty^o(c-1,w)$ by Lemma 2.1) or $\mathcal{K}_o(0,w-1,\infty)$ (if $c=0$). Letting $r\uparrow\kappa_o(c,w)$ gives $\delta_\infty^o(c,w) \ge \kappa_o(c,w)^3 \delta_\infty^o(c',w')$.

- **Lemma 4.2 analogue (incl. obtuse-wedge disconnection proof & typo fix):** *For $0 < r \le 1$, $\delta_\infty^o(c,w) \ge \min(\delta_r^o(c,w), r^3\hat\rho)$ whenever $\hat\rho \le \min(\delta_\infty^o(c-1,w), \delta_\infty^o(c+1,w-1))$.*
  *Proof.* Take $K \in \mathcal{K}_o(c,w,\infty)$. If all caps and wedge edges meet $\overline{B_r}$, then $\delta_K \ge \delta_r^o(c,w)$. Otherwise, keep every $B_r\cap C$ for caps meeting $B_r$ and every $B_r\cap W$ for wedges whose edge meets $\mathrm{int}(B_r)$. For any non-centered wedge $W = H_1\cap H_2\cap B$ meeting $\mathrm{int}(B_r)$ whose edge $E = \partial H_1\cap\partial H_2$ misses $\mathrm{int}(B_r)$ (the centered wedge always has $0\in E\cap\mathrm{int}(B_r)$), project orthogonally along $E$ to a disk $D_r$ with $e \notin \mathrm{int}(D_r)$. The lines $L_1 = \partial H_1, L_2 = \partial H_2$ partition $\mathbb{R}^2$ into 4 open quadrants $Q_{++}$ ($W$), $Q_{+-}$, $Q_{-+}$, $Q_{--}$. The disk $\mathrm{int}(D_r)$ cannot meet all 4 (otherwise $\mathrm{conv}(p_1,q_1,p_2,q_2) \subset \mathrm{int}(D_r)$ would contain $e$, contradicting $e\notin\mathrm{int}(D_r)$), and since $0\notin\mathrm{int}(Q_{++})$, it hits either: (i) $Q_{++}$ and one adjacent quadrant (so $W\cap B_r$ is already a $B_r$-cap); (ii) $\{Q_{++}, Q_{+-}, Q_{--}\}$ or $\{Q_{++}, Q_{-+}, Q_{--}\}$ (missing $Q_{-+}$ or $Q_{+-}$, so $W\cap B_r = H_2\cap B_r$ or $H_1\cap B_r$ is again a $B_r$-cap with $0\notin\mathrm{int}$); or (iii) $\{Q_{-+}, Q_{++}, Q_{+-}\}$ (missing $Q_{--}$), so $\mathrm{int}(B_r)\setminus W$ has exactly two disconnected components, $Q_{-+}\cap\mathrm{int}(B_r)$ and $Q_{+-}\cap\mathrm{int}(B_r)$. Since $0\notin\mathrm{int}(W)$, $0$ lies in the closure of one (say $Q_{-+}\cap\mathrm{int}(B_r)$, so $0\notin\mathrm{int}(H_1)$). Replacing $W\cap B_r$ by the $B_r$-cap $C' = H_1\cap B_r$ absorbs only $Q_{+-}\cap B_r$; every other element $U\in K$ hitting $Q_{+-}\cap\mathrm{int}(B_r)$ has $U\cap\mathrm{int}(B_r)$ convex (hence connected) and disjoint from $\mathrm{int}(W)$, so $U\cap\mathrm{int}(B_r) \subset Q_{+-}\cap\mathrm{int}(B_r) \subset C'$ and deleting $U$ does not decrease occupied volume. This produces $K'$ with $\mathrm{vol}(K'\cap B_r) \ge \mathrm{vol}(K\cap B_r)$ and $K'/r \in \mathcal{K}_o(c-1,w,\infty)\cup\mathcal{K}_o(c+1,w-1,\infty)$ (by Lemma 2.1), proving the claim. For $t_o = \alpha_o w + c/2 < 1$ and $w \ge 2$, Corollary 3.2 gives $\psi_o'(r) = -(w-1)\sqrt{2}(\frac{1}{4} - \frac{r}{3\pi}) < 0$ for **all** $r \in [0, 1]$ (fixing the p. 15 bullet 4 printed typo `$r \le 0 \le 1$`, meant `$0 \le r \le 1$`), so $\tau_o = \min(1, s)$ with $s^3\hat\rho = \psi_o(s)$ is unique on $[0, 1]$ and yields $\delta_\infty^o(c,w) \ge \tau_o^3\hat\rho$. $\square$

- **Lemma 4.3 analogue:** $\delta_\infty^o(1,1) = \delta_\infty^o(0,2) = 1/2 - \alpha_o$. Any non-centered wedge or cap has at least one defining half-space avoiding $0$ in its interior (volume $\le \mathrm{vol}(B)/2$), and a hemisphere opposite the centered wedge attains equality.

- **Table 2 reproduction (`arXiv:1008.2830` Sec. 6, 80-dps Arb):** Applying Lemmas 4.1–4.3 inductively:
  - $(2,1)$: $t_o = 1 + \alpha_o = 1.304087$, $\pi_o = 0.304087$, $\hat\delta_\infty^o(2,1) = 5.508790\times 10^{-3}$ (printed `5.5...e-3`).
  - $(1,2)$: $t_o = 1/2 + 2\alpha_o = 1.108173$, $\pi_o = 0.119101$, $\hat\delta_\infty^o(1,2) = 3.309879\times 10^{-4}$ (printed `3.3...e-4`).
  - $(0,3)$: $t_o = 3\alpha_o = 0.912260$, $\pi_o = 0.127533$, $\hat\delta_\infty^o(0,3) = 6.865682\times 10^{-7}$ (printed `6.8...e-7`).
  - Pearl packing ($k=7, s=4$): $r(7) = 0.03306486\ldots$, $b_o/\delta_\infty^o(0,3) = 2.074781\times 10^{-6}$ (printed `2.07...e-6`), and $\delta_o^{\mathrm{GEK}} = 1.424479\times 10^{-12}$ (printed `1.42...e-12`).
  - *(Independent numerical cross-check:)* 80-dps `mpmath.quad` confirms Lemma 3.1 at sampled $r\in[0.01, 0.25]$ (slack $-1.05\times 10^{-7}$ to $-1.57\times 10^{-3}$) and Lemma 3.3 at sampled $r\in[0.05, 0.339]$ (margin $+9.13\times 10^{-8}$ to $+2.02\times 10^{-4}$), consistent with the all-$r\in[0,1]$ analytic proofs above.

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
- (C5) $2r'' \le \gamma_{o4} r'$ and $4r'' < d_{\mathrm{end}}$ (so every $I_e$ meeting $B_{r''}(x)$ meets $B_{2r''}(q_0)$, limiting multiplicity to at most $s = 4$ distinct octahedra and at most one trimmed segment per octahedron, since adjacent $J_e$ are separated by $\ge d_{\mathrm{end}}$ and non-adjacent edges by $\ge \sqrt{2/3} > d_{\mathrm{end}}$; hence $\sum_e |I_e\cap B_{r''}(x)| \le 8r''$);
- (C6) $R = \rho_{\mathrm{exc}} + r_w \le 1/\sqrt{2}$ with $r_w = \zeta_o d_{\mathrm{end}}$ (each $O_v$ contains a cone of solid angle $\Omega_v$ and radius $R$ inside $B_R(v)$; each distinct $O_e\neq O_v$ whose $J_e$ meets $B_{\rho_{\mathrm{exc}}}(v)$ at $p$ contains a full wedge of radius $r_w$ centered at $p$ inside $B_R(v)$, giving volume $\ge \alpha_o\frac{4\pi}{3}r_w^3$). Disjointness yields
  $$M \le \left\lfloor \frac{1 - \Omega_v/(4\pi)}{\alpha_o}\left(\frac{R}{r_w}\right)^3 \right\rfloor, \qquad L_{\mathrm{rem}} \ge 12(1 - 2d_{\mathrm{end}}) - 12M\rho_{\mathrm{exc}}.$$

Note $B_{r''}(p)\subset \mathbb{R}^3\setminus V_{\mathrm{exc}}$ for all $p\in I_e$ (endpoints of $e$ are at distance $\ge d_{\mathrm{end}} > 2\rho_{\mathrm{exc}} > \rho_{\mathrm{exc}}$; all other vertices are at distance $\ge \rho_{\mathrm{exc}} = \rho_v + r''$). Taking a packing of $N$ octahedra in a box $[0,L]^3$ of volume $V = L^3$, all interior octahedra inside $[2, L-2]^3$ have their balls $B_R(v), B_{r'}(p) \subset [0,L]^3$ while boundary octahedra contribute $O(L^2) = o(N)$. Applying Fubini's theorem to $E_{\mathrm{empty}}\setminus V_{\mathrm{exc}}$ yields:
$$\delta_\infty(0,3)\cdot\frac{4\pi}{3}(r'')^3 L_{\mathrm{rem}} N \le \sum_e \int_{I_e}\mathrm{vol}\bigl(B_{r''}(p)\cap (E_{\mathrm{empty}}\setminus V_{\mathrm{exc}})\bigr)\,dp \le 8r''\,\mathrm{vol}(E_{\mathrm{empty}}),$$
so $\mathrm{vol}(E_{\mathrm{empty}}) \ge b_f v_o N$ with $b_f = L_{\mathrm{rem}}\frac{\pi}{6}(r'')^2 v_o^{-1}\delta_\infty(0,3)$ and $\delta_{\mathrm{cong}}(O) \le 1 - b_f/(1+b_f)$ as $L\to\infty$.

At $d_{\mathrm{end}} = 0.16$, $\rho_{\mathrm{exc}} = 0.055$ ($R = 0.193564 \le 1/\sqrt{2}$, $r_w = 0.138564$, $4r'' = 0.01598 < d_{\mathrm{end}}$, ratio $7.994757 < 8 \implies M = 7$, $L_{\mathrm{rem}} = 3.54$):
- Using conservative GEK cutoffs ($\gamma_{o3}=0.182, \gamma_{o4}=0.339$): $b_{\mathrm{geom}} = 6.246151\times 10^{-5}$, **$\delta_o \ge 4.2884084363\times 10^{-11}$** (**$30.11\times$** GEK).
- Using Arb-certified exact cutoffs ($\gamma_{o3}=0.1827, \gamma_{o4}=0.3399$): $b_{\mathrm{geom}} = 6.274531\times 10^{-5}$, **$\delta_o \ge 4.3078931541\times 10^{-11}$** (**$30.24\times$** GEK).

*(Comparison with unrefereed Dec 2026 $SE(3)$ LP preprints: The strongest public claimed **unrefereed** upper bound for congruent octahedra is **`0.972854901`** — A. Houlberg, Zenodo `v2.0.0`, 20 December 2026, https://zenodo.org/records/25448100, DOI `10.5281/zenodo.25448100`, strictly tighter than the two preprints flagged in `arXiv:2612.34187v1` Table 1: Xiang `hexagon:2612.01282v1` at `0.995449115` and Houlberg `v1.0.0` / `teorth/optimizationproblems` PR `#1131`/`#1152` at `0.979959080`. Our elementary bound $1 - 4.3078931541399\times 10^{-11}$ is **much weaker** than `0.972854901`, being an improvement only over the earlier peer-reviewed elementary Gravel–Elser–Kallus (2011) bound $1 - 1.424479\times 10^{-12}$. Note also that Houlberg's subsequent 22 Dec 2026 Palomar record `0.950481232` applies only to *translative* packings $\delta_T(O)$, not congruent packings.)*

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
Along the `#635`/`#2790` ray $v = -u$, the cubic terms cancel identically to give $\det = 1 + 9u^2/38$, preserving all 7 contact signs (and exact $\ell_1$ norm $2$ for all 14 contacts) throughout $|u| \le 2/3$ (density $22500/23759$ at $u = \pm 1/25$, $144/161$ at $u = 1/2$, and $6/7$ at $u = \pm 2/3$). Because $\max_{i,j}|(B_{\mathrm{ray}}(u)^{-1})_{ij}| < 3/2$ uniformly for all $u \in [-2, 2]$ (certified in 80-dps Arb across endpoints and all exact critical points), any $z\in\mathbb{Z}^3$ with $\|B_{\mathrm{ray}}(u)z\|_1 \le 2$ satisfies $z \in \{-2,\dots,2\}^3$. Exhaustive exact-rational piecewise-linear analysis over all 110 non-contact vectors in $\{-2,\dots,2\}^3$ proves: (i) **no** non-contact lattice vector reaches $\|B_{\mathrm{ray}}(u)z\|_1 \le 2$ for $|u| \le 2/3$ (exact minimum **$7/3 > 2$**, attained at $u = -1/3$, $z = \pm(-2,0,-1)$), so the exact 14-contact packing window along $v = -u$ is **`[-2/3, 2/3]`**; and (ii) on all of $[-2, 2]$ the lattice remains overlap-free ($\min \|B_{\mathrm{ray}}(u)z\|_1 = 2$), with non-contact vectors $z = \pm(1,-1,0)$ first hitting $\ell_1 = 2$ on the segment $u \in [-2, -4/3]$ (i.e. first at $|u| = 4/3$; contact counts drop to `8` at $u = \pm 1$, `10` at $u = -4/3$, `6` at $u = -2$, and `4` at $u = 2$). *(Correction from Revision 2, `#issuecomment-8218369227`: the earlier `$|u|=4/9$` figure resulted from solving $\operatorname{sgn}(Bz)\cdot B_{\mathrm{ray}}(u)z = 2$ with signs frozen at $u=0$, which ceases to equal the $\ell_1$ norm once a coordinate changes sign; e.g. $z = (-2,0,-1)$ at $u = -4/9$ has $B_{\mathrm{ray}}(-4/9)z = (1/9,-19/9,-2/9)$, true $\ell_1 = 22/9 > 2$.)*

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
- **`AUD-06` (flagged):** `arXiv:2612.34187v1` Table 1 and Zenodo `25448100` (A. Houlberg, 20 Dec 2026, https://zenodo.org/records/25448100) record unrefereed Dec 2026 $SE(3)$ LP bounds postdating the PC-841 card — strongest public claimed (unrefereed) congruent upper bound is **`0.972854901`** (vs `0.979959080` v1 and Xiang `0.995449115`); $1 - 4.307893\times 10^{-11}$ is much weaker than `0.972854901`, improving only over the earlier elementary GEK (2011) bound.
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
