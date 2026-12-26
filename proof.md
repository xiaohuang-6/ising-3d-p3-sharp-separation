# Sharpened Explicit Critical Separation of Two Magnetic Ratios in the Three-Dimensional Ising Model

**Problem:** PC-90693 (3D Ising collection, block P3: Analytic understanding)

---

## 1. Statement of results, conventions, and prior art

### 1.1. Model and notation

Consider the nearest-neighbor ferromagnetic Ising model on the simple cubic lattice $\mathbb{Z}^3$ with spins $\sigma_x \in \{-1, +1\}$ and unit coupling, counting each unordered nearest-neighbor bond once. Write $e_1, e_2, e_3$ for the standard basis vectors of $\mathbb{Z}^3$, $|x| := \|x\|_\infty = \max_{1 \le i \le 3} |x_i|$, $\|x\|_1 := \sum_{i=1}^3 |x_i|$, and $x \sim y$ for $\|x - y\|_1 = 1$. For a finite subset $\Lambda \subset \mathbb{Z}^3$, set $E(\Lambda) := \{\{x, y\} \subset \Lambda : x \sim y\}$. For $\beta \ge 0$ and uniform field $h \in \mathbb{C}$, the free-boundary partition function is
$$
Z_\Lambda(\beta, h) := \sum_{\sigma \in \{-1, +1\}^\Lambda} \exp\!\left(\beta \sum_{\{x, y\} \in E(\Lambda)} \sigma_x \sigma_y + h \sum_{x \in \Lambda} \sigma_x\right),
$$
with finite-volume pressure $p_\Lambda(\beta, h) := |\Lambda|^{-1} \log Z_\Lambda(\beta, h)$ and Gibbs expectation $\langle \cdot \rangle_{\Lambda, \beta, h}$ for $h \in \mathbb{R}$. We write $\log$ and $\ln$ interchangeably for the natural logarithm. Set $Q^{(L)} := \{0, 1, \dots, L-1\}^3$ ($L \ge 1$) and $\Lambda_r := \{x \in \mathbb{Z}^3 : |x| \le r\} = \Lambda_{\lfloor r \rfloor}$ ($r \ge 0$). Taking the thermodynamic limit $L \to \infty$ first at fixed $\beta \in [0, \beta_c)$,
$$
p(\beta, h) := \lim_{L \to \infty} L^{-3} \log Z_{Q^{(L)}}(\beta, h) = \lim_{n \to \infty} p_{\Lambda_n}(\beta, h).
$$
Let $\langle \cdot \rangle_{\beta, h} := \lim_{n \to \infty} \langle \cdot \rangle_{\Lambda_n, \beta, h}$ ($h \ge 0$), $\langle \cdot \rangle_\beta^+ := \lim_{h \downarrow 0} \langle \cdot \rangle_{\beta, h}$, and $\beta_c := \inf\{\beta > 0 : \langle \sigma_0 \rangle_\beta^+ > 0\}$. Write $G_\beta(x) := \langle \sigma_0 \sigma_x \rangle_{\beta, 0}$, $G_\beta(x, y) := G_\beta(y - x)$, $g(n) := G_\beta(n e_1)$, $X_r(\beta) := \sum_{x \in \Lambda_r} G_\beta(x)$, $\chi(\beta) := \sum_{x \in \mathbb{Z}^3} G_\beta(x)$, and for $0 \le \beta < \beta_c$,
$$
\chi_j(\beta) := \left.\frac{\partial^j p(\beta, h)}{\partial h^j}\right|_{h = 0^+} \quad (j = 2, 4, 6),
\qquad
D_4(\beta) := -\chi_4(\beta),
\qquad
R(\beta) := \left(\frac{D_4(\beta)}{\chi_2(\beta)^2}\right)^{1/3}.
$$
Let $\theta(\beta) \in (0, \pi/2]$ be the modulus of the first imaginary Lee–Yang zero of $p(\beta, \cdot)$ (all three standard definitions coincide by Proposition 2.7). Define the two dimensionless magnetic ratios
$$
A(\beta) := \frac{\chi_2(\beta)\,\chi_6(\beta)}{\chi_4(\beta)^2},
\qquad
B(\beta) := \frac{\theta(\beta)^2\,(-\chi_4(\beta))}{6\,\chi_2(\beta)}.
$$
At $\beta = 0$, $p(0, h) = \log(2 \cosh h)$ yields $\chi_2(0) = 1$, $\chi_4(0) = -2$, $\chi_6(0) = 16$, $\theta(0) = \pi/2$, $A(0) = 4$, and $B(0) = \pi^2/12$. Both $A(\beta)$ and $B(\beta)$ are invariant under the rescaling $h \mapsto \beta h$ for every $\beta \in (0, \beta_c)$.

On $\mathbb{Z}^d$ ($d \in \{1, 2, 3\}$), fix $\widehat{f}(k) := \sum_{x \in \mathbb{Z}^d} f(x) e^{-i k \cdot x}$ and $f(x) = \int_{[-\pi, \pi]^d} \widehat{f}(k) e^{i k \cdot x}\,\frac{dk}{(2\pi)^d}$. Write $\langle u, v \rangle_G := \langle u, G_\beta * v \rangle_{\ell^2}$, $\|u\|_G := \langle u, u \rangle_G^{1/2}$, $(\Delta f)(x) := \sum_{j=1}^3 (f(x+e_j) + f(x-e_j) - 2 f(x))$, $E_1(t) := 2(1 - \cos t) = 4\sin^2(t/2)$, and $E(p) := \sum_{j=1}^3 E_1(p_j)$. Use the convention $0^0 = 1$.

### 1.2. Main results

All three theorems below use **only** the five peer-reviewed external premises listed in Section 1.3, with zero unrefereed-preprint premises, zero compactness or scaling-limit arguments, zero Monte Carlo inputs, and zero numerical bootstrap inputs.

**Theorem 1.1 (Sharpened explicit critical separation of both magnetic ratios).** *For the model of Section 1.1 on $\mathbb{Z}^3$, set $\varepsilon_* := 10^{-11{,}200{,}000}$. Then*
$$
\liminf_{\beta \uparrow \beta_c} \frac{\chi_2(\beta)\,\chi_6(\beta)}{\chi_4(\beta)^2} \ge 4 + \varepsilon_* > 4
\qquad\text{and}\qquad
\limsup_{\beta \uparrow \beta_c} \frac{\theta(\beta)^2\,(-\chi_4(\beta))}{6\,\chi_2(\beta)} \le \frac{\pi^2}{12} - \varepsilon_* < \frac{\pi^2}{12}.
$$
*More precisely, there exists an explicit finite threshold $\beta_0 \in [1/6, \beta_c)$ (determined by a finite lower bound on $\chi_2(\beta)$) such that for all $\beta \in [\beta_0, \beta_c)$, both $A(\beta) - 4 > 10^{-11{,}160{,}021} > \varepsilon_*$ and $\frac{\pi^2}{12} - B(\beta) > 10^{-11{,}160{,}021} > \varepsilon_*$.*

Compared with the strongest prior accepted `PC-90693` result (`#8203`, $\varepsilon_* = 10^{-3 \times 10^8}$ and $10^{-253{,}400{,}023}$), Theorem 1.1 shrinks $\log_{10}(1/\varepsilon_*)$ by a factor of $22.7\times$ ($26.8\times$ against $10^{-3 \times 10^8}$), enlarging the certified separation constant by more than $10^{242{,}200{,}000}\times$.

**Theorem 1.2 (Sharpened explicit subcritical box lemma).** *Put $D := 2^{42}$, $L_0 := 2^{41}$, $M := 2^{158}$, $\alpha := 49/32$, $r_0 := 2^{768{,}223}$, $C_{\mathrm{SS}} := 7050$, $\epsilon_0 := \frac{10^{-5}}{C_{\mathrm{SS}} M^2}$, $\epsilon' := \frac{\epsilon_0}{4 C_{\mathrm{SS}}}$, $c_{D4} := 10^{-2{,}780{,}000}$, $\kappa_R := (c_{D4} (\epsilon')^2)^{1/3}$, and $c_{\mathrm{box}} := 10^{-1{,}860{,}000}$. For every $\beta \in [1/6, \beta_c)$ with $\chi_2(\beta) > (2 r_0 + 1)^3 / \epsilon'$, let $s$ be the smallest dyadic integer with $X_s(\beta) \ge \epsilon' \chi_2(\beta)$. Then $s > r_0$, $R(\beta) \ge \kappa_R s$, and for every real $b \in (0, 1]$ with $b R(\beta) \ge 1$,*
$$
\frac{X_{b R(\beta)}(\beta)}{\chi_2(\beta)} \ge c_{\mathrm{box}}\,b^2.
$$
*In particular, $\lim_{\beta \uparrow \beta_c} R(\beta) = \infty$.*

**Theorem 1.3 (Sharpened quantitative Lee–Yang stability).** *Let $\beta \in [0, \beta_c)$ and $c \in (0, 1]$, and put $b := c / 350$. Assume $b R(\beta) \ge 100$ and $X_{b R(\beta)}(\beta) / \chi_2(\beta) \ge c b^2$. Then*
$$
A(\beta) - 4 > 1.3 \times 10^{-13}\,\frac{c^6}{\ln(1/c) + 6}
\qquad\text{and}\qquad
\frac{\pi^2}{12} - B(\beta) > 4 \times 10^{-14}\,\frac{c^6}{\ln(1/c) + 6}.
$$

Compared with `#8203` ($10^{-23} c^7$ at $b = c/6000$), Theorem 1.3 is strictly stronger for every $c \in (0, 1]$ (since $\frac{4 \times 10^{-14}}{6} > 10^{-23}$ at $c = 1$, and $\frac{c^6}{\ln(1/c)+6} \gg c^7$ as $c \downarrow 0$, gaining $> 10^{1{,}860{,}000}\times$ at $c = c_{\mathrm{box}}$).

### 1.3. External published premises (only these five)

1. **[DCT16]** Duminil-Copin and Tassion, *Comm. Math. Phys.* **343** (2016), 725–745; Correction: **359** (2018), 821–822 (`arXiv:1502.03050v3`): Theorem 2.1(2)–(3), $\beta_c = \tilde{\beta}_c$, exponential decay for $\beta < \beta_c$, and $\beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1 + \sqrt{2})$.
2. **[ADC21]** Aizenman and Duminil-Copin, *Ann. of Math.* **194** (2021), 163–235 (`arXiv:1912.07973v4`): Propositions 5.1 (Messager–Miracle-Solé monotonicity) and 5.2(1)–(3) (uniqueness and periodic-torus Fourier convergence for $\beta < \beta_c$) only. Printed typos in `[ADC21, (5.9), (5.20), (5.27)–(5.35)]` are bypassed/corrected via complete proofs in Section 3.
3. **[DSS23]** Ding, Song, and Sun, *Probab. Theory Relat. Fields* **186** (2023), 477–492 (`arXiv:2107.09243v3`): Corollary 1.3 ($\langle \sigma_u \sigma_v \rangle_g - \langle \sigma_u \rangle_g \langle \sigma_v \rangle_g \le \langle \sigma_u \sigma_v \rangle_0$ for any real external field $g$).
4. **[Ott20]** Ott, *Comm. Math. Phys.* **377** (2020), 675–696 (`arXiv:1905.12928v2`): Corollary 1.4 (analyticity of the periodic-torus pressure near $(\beta, 0)$ for $\beta < \beta_c$).
5. **[JN24]** Jiang and Newman, *Comm. Pure Appl. Math.* **77** (2024), 1224–1234 (`arXiv:2210.03602v2`): Theorem 2 only ($C^\infty$ regularity and compact-uniform convergence of $\partial_h^k p_{\Lambda_n}(\beta, h) \to \partial_h^k p(\beta, h)$ for $\beta < \beta_c$).

No unrefereed preprint (`[CJN26]`, `[Hua26]`, `[Nar26]`, `[Shm26]`, `[CX26]`) and no prior Physics Commons submission (`#4769`, `#5656`, `#5929`, `#8203`) is used as an unproved premise.

### 1.4. Per-statement prior-art comparison and new contributions

| Statement | Classification | Relation to closest prior accepted work (`#8203`, `#5929`, `#5656`, `#4769`) |
| --- | --- | --- |
| Theorems 1.1–1.2 | refinement | Tightens `#8203`'s $\varepsilon_* = 10^{-253{,}400{,}023}$ ($10^{-3\times 10^8}$) to $10^{-11{,}160{,}021}$ ($10^{-11{,}200{,}000}$), $c_{D4}$ from $10^{-54{,}200{,}000}$ to $10^{-2{,}780{,}000}$, $c_{\mathrm{box}}$ from $10^{-36{,}200{,}000}$ to $10^{-1{,}860{,}000}$, and $r_0$ from $2^{11{,}300{,}000}$ to $2^{768{,}223}$. |
| Theorem 1.3 | refinement | Eliminates `x + 5 < 6 e^{x/2}` and tightens $M_a(x) < 3.15$ (vs. $13$), improving `#8203`'s $10^{-23} c^7$ ($b = c/6000$) to $1.3\times 10^{-13} c^6/(\ln(1/c)+6)$ for $A - 4$ and $4\times 10^{-14} c^6/(\ln(1/c)+6)$ for $\pi^2/12 - B$ ($b = c/350$). |
| Section 2 (Lemmas 2.1–2.5, Props. 2.6–2.7) | independent re-derivation | Full self-contained foundation following `#8203` (random currents, switching, Lee–Yang factorization, Ursell monotonicity, thermodynamic limit). |
| Lemma 3.1 & Prop. 3.5 | refinement | Replaces $\beta_c < 1/2$ with $\beta_c \le \beta_c(\mathbb{Z}^2) = \frac{1}{2}\ln(1+\sqrt{2})$ yielding exact $\mathbb{Q}(\sqrt{2})$ floor $\widehat{G}_\beta(k) > 1/100$ (vs. $1/204$); two-panel Fejér and $m' = 3M$ split give $(37, 235, 7050, 220, 66000, 590)$ vs. $(64, 248, 8000, 240, 150000, 612)$. |
| Prop. 4.3 & Cor. 4.4 | refinement | Uses cubic Hermite cutoff $\phi_0(u) = 1 - 3u^2 + 2u^3$, $6R$ separation ($S = \{|x|=3R\}$), and $12^k R$ iteration, giving $C_P = 10^{18}$, $C_{\mathrm{lin}} = 10^{22}$, $c_A = 10^{-27}$ (vs. $6\times 10^{18}$, $2\times 10^{23}$, $10^{-28}$). |
| Section 5 (Props. 5.1–5.2) | independent re-derivation | Full self-contained $\mathbb{F}_2^2$ four-colour pairing and two-site transport inequalities (as in `#8203`, after `[Hua26]`). |
| Lemma 6.2(3) | **new sharpening** | Uses $G_\beta(i, l) \le \frac{3 C_{\mathrm{lin}} X}{4 \rho^2 N}$ from Cor. 4.4(2) to obtain $\xi_r \le 2\times 10^{34} \delta_*^{1/3}$ (vs. $O(\delta_*^{1/4})$). |
| Proposition 6.4 | **new sharpening** | Dyadic distance-shell partition $S_j$ with localized $Z_j = X^{-1}\sum_{w \in C' \cap S_j} \ell_C(w)$ and $\sigma_j = \min(10^{-11}, \sigma_0 / (p_j (1+J-j)^2))$, improving $\sigma^{-2}\kappa^{-2}\sqrt{\xi_r}$ ($\Omega_*^5$) to $4\times 10^{12} C_V^{3/2}(10^{22}\kappa^{-3/2} + 8000\sigma_0^{-2})\sqrt{\xi_r}$ ($\Omega_*^3$). |
| Proposition 6.6 | **new sharpening** | Uses $\|(L_f E)_{i,\cdot}\|_2 \le \frac{6 C_{\mathrm{lin}}}{\rho^{1/2}\sqrt{N}}$ and PSD polar bounds $\|E Q_t\|_{2\to 2} \le \frac{\sqrt{C_V}}{2\sqrt{t}}$, $\|E Q_t E\|_{2\to 2} \le \frac{1}{t}$ to cut $K_t$ from $10^{81} t^5$ to $10^{42} t^2$, $\|Q_t E\|_{\infty\to\infty}$ to $O(t^{1/2})$, and $t\alpha$ from $10^{156} t^{11}\sqrt{\xi_r}$ to $10^{78} t^5\sqrt{\xi_r}$. |
| Lemma 7.3(4) (`a_+` bound) | **new sharpening** | Partitions $B_L \setminus \Lambda_r$ into $V_0, R_k^{(i)}, S_j$ and sums dyadic Schur bounds to prove $\|f_+^{\mathrm{in}}\|_{G_{D_0}}^2 \le \frac{10^{36} L}{N X}$ (vs. $O(L^3)$). |
| Lemma 7.4 (`k=10` smoothing) | **new sharpening** | Replaces 1-fold box smoothing with $\rho_\eta = (U_a^{*10})^{\otimes 3}$ and splits $u_r(q)$ at $|q|_\infty = r^{1/4}$ via Lemmas 3.3–3.4, cutting $C_{\mathrm{pen}}/(\eta^6 t)$ to $C_{\mathrm{pen}}/(\eta^2 t)$. |
| Prop. 7.5 & Prop. 7.6 | refinement | Optimizes $\alpha = 49/32$, $D = 2^{42}$, $L_0 = 2^{41}$, $M = 2^{158}$, yielding $\delta_* = 10^{-693{,}651}$, $r_0 = 2^{768{,}223}$, $c_{D4} = 10^{-2{,}780{,}000}$. |
| Lemma 8.2(3) & Prop. 8.3 | refinement | Tightens $|K_0(d, x)| \le 14(x+4)e^{-2x} K_0(d, 0)$ for $x \ge 2$ and $M_a(x) \le 2 + \frac{91}{2} e^{-4} + \frac{1}{2} C_1^{(k)} e^{2x} \delta_k < 3.15$ when $C_1^{(k)} e^{2x}\delta_k \le 1/2$. |

### 1.5. Scope and limitations

We classify this submission honestly as a **partial result** advancing the explicit quantitative bounds of `PC-90693` strictly beyond `#8203`, `#5929`, `#5656`, and `#4769` (and complementing `#4747`). Existence of $\lim_{\beta\uparrow\beta_c} A(\beta)$ and $\lim_{\beta\uparrow\beta_c} B(\beta)$, their exact values, $O(1)$ rigorous separation constants, non-cubic lattices, and continuum CFT construction remain open. The companion script `src/verify_all.py` (4,394 exact checks, zero floats, zero `assert`, pure Python 3 stdlib) and zero-shared-code `src/independent_check.py` certify all rational/transcendental enclosures, polynomial/series identities, $\mathbb{F}_2^2$ sign algebra, finite-graph checks, and every inequality in the constant chain; they do not replace expert reading of the analytic arguments below.

---

## 2. Random currents, Lee–Yang zeros, Ursell monotonicity, and the thermodynamic limit

This section provides the complete self-contained probabilistic foundation (following the structure established in `#8203`, Section 2, so the proof depends on zero unrefereed preprints).

### 2.1. Random-current switching and correlation identities

On a finite simple graph $D = (V_D, E_D)$ with couplings $K = (K_e)_{e \in E_D} \in [0, \infty)^{E_D}$, write $\widetilde{Z}_D := 2^{-|V_D|} Z_{D, K, 0}$ ($\widetilde{Z}_\emptyset := 1$), $\langle \cdot \rangle_D := \langle \cdot \rangle_{D, K, 0}$, and $\sigma_A := \prod_{x \in A} \sigma_x$. A current $n : E_D \to \mathbb{Z}_{\ge 0}$ has weight $w(n) := \prod_{e \in E_D} K_e^{n_e} / n_e!$ and boundary $\partial n := \{x \in V_D : \sum_{e \ni x} n_e \text{ odd}\}$. Expanding $\exp(K_e \sigma_u \sigma_v)$ gives $\widetilde{Z}_D \langle \sigma_A \rangle_D = \sum_{\partial n = A} w(n)$. Given a total current $M : E_D \to \mathbb{Z}_{\ge 0}$, form the labelled multigraph $\mathcal{M}$ with $M_e$ copies of each edge $e$ and set $c_M^{(k)} := \widetilde{Z}_D^{-k} \prod_e K_e^{M_e}/M_e!$. For any bounded or nonnegative $F$,
$$
\widetilde{Z}_D^{-k} \sum_{\partial n^{(j)} = A_j} F(n^{(1)}, \dots, n^{(k)}) \prod_{j=1}^k w(n^{(j)}) = \sum_{\partial M = A_1 \triangle \cdots \triangle A_k} c_M^{(k)} \sum_{\substack{k\text{-colourings of }\mathcal{M}\\\partial n^{(j)} = A_j}} F(n^{(1)}, \dots, n^{(k)}). \tag{2.1}
$$
We write juxtaposition for symmetric difference $\triangle$ in source labels, and $\mathbb{P}_D^{A_1, \dots, A_k}$ for the product law of independent currents with sources $A_1, \dots, A_k$ (interpreted unnormalized via $\widetilde{Z}_D^{-k}$ when any $\langle \sigma_{A_j} \rangle_D = 0$).

**Lemma 2.1 (Switching and GKS inequalities).** *On any finite simple graph $D = (V_D, E_D)$ with $K_e \ge 0$:*
1. *For fixed $\mathcal{M}$ with $\partial M = C$ and any $A \subset V_D$, two-colourings $(n^{(1)}, n^{(2)})$ with $\partial n^{(1)} = A$ exist iff every component of $\mathcal{M}$ meets $A$ in even cardinality, in which case their count equals that for $(\emptyset, C)$.*
2. *(GKS I–II) For any $h \in [0, \infty)^{V_D}$ and $A, B \subset V_D$, $\langle \sigma_A \rangle_{D, K, h} \ge 0$ and $\langle \sigma_{A \triangle B} \rangle_{D, K, h} \ge \langle \sigma_A \rangle_{D, K, h} \langle \sigma_B \rangle_{D, K, h}$; thus $\langle \sigma_A \rangle_{D, K, h}$ is nondecreasing in all $K_e, h_v \ge 0$ and in enlarging $D$.*
3. *(Wired comparison) For $U \subsetneq V_D$ and even $A \subset U$, $\langle \sigma_A \rangle_{D[U], K, 0} \le \langle \sigma_A \rangle_{D, K, 0} \le \langle \sigma_A \rangle_{U, K}^+$.*

*Proof.* (1) Pair vertices of $A$ inside each component of $\mathcal{M}$, join each pair by a simple path of labelled edges, and take their symmetric difference $F_0$ ($\partial F_0 = A$); then $F \mapsto F \triangle F_0$ bijects $\{F : \partial F = \emptyset\}$ onto $\{F : \partial F = A\}$. (2) Zero field follows immediately from (2.1) and (1); nonnegative field reduces to zero field by adjoining a ghost vertex $\star$ with edge couplings $h_v \ge 0$ and setting $A' := A$ ($|A|$ even) or $A \cup \{\star\}$ ($|A|$ odd). Differentiating $\langle \sigma_A \rangle$ gives monotonicity in $K_e, h_v$. (3) Lower bound by (2); upper bound by adding coupling $\lambda \to \infty$ among all pairs in $V_D \setminus U$ and using spin-flip symmetry for even $|A|$. $\square$

On a finite zero-field graph $D$, define $G_D(i, j) := \langle \sigma_i \sigma_j \rangle_D$, $U_{4, D}(i, j, k, l) := \langle \sigma_i \sigma_j \sigma_k \sigma_l \rangle_D - G_D(i, j) G_D(k, l) - G_D(i, k) G_D(j, l) - G_D(i, l) G_D(j, k)$, and $J_D := -\frac{1}{2} U_{4, D}$, extended by zero off $V_H$ for any induced subgraph $H \subset D$. Write $x \leftrightarrow y$ for connectivity in $(V_D, \{n_1 + n_2 > 0\})$, and $C_{ij}$ for the component of $i$ under $\mathbb{P}_D^{ij, 0}$.

**Lemma 2.2 (One-visit, four-mark, expected-loss, and two-visit identities).** *For all $a, b, i, j, k, l \in V_D$ (arbitrary coincidences allowed), writing $G = G_D$, $J = J_D$, $C_* = C_{ab}$, $H = D[V_D \setminus C_*]$, and $d = G(i, l) - G_H(i, l)$:*
$$
G(i, j)\,\mathbb{P}_D^{ij, 0}(l \in C_{ij}) = G(i, l) G(l, j), \tag{2.2}
$$
$$
J(i, j, k, l) = G(i, j) G(k, l)\,\mathbb{P}_D^{ij, kl}(i, j, k, l \text{ in one component}) \ge 0, \tag{2.3}
$$
$$
G(a, b)\,\mathbb{E}_D^{ab, 0}[d] = J(a, b, i, l), \tag{2.4}
$$
$$
G(a, b)\,\mathbb{P}_D^{ab, 0}(i, l \in C_*) = G(i, l)\big(G(a, i) G(b, l) + G(a, l) G(b, i)\big) - G(a, b)\,\mathbb{E}_D^{ab, 0}[d^2]. \tag{2.5}
$$

*Proof.* (2.2) follows from Lemma 2.1(1) applied to $A = \{i\} \triangle \{l\}$, which meets every component of $\mathcal{M}$ evenly iff $l \in C_{ij}$. For (2.3), coincidence cases reduce to $J(i, i, k, l) = G(i, k) G(i, l)$ via (2.2) or trivial connectivity; for distinct marks, each $\mathcal{M}$ with $\partial M = \{i, j, k, l\}$ gives $\frac{1}{2}(3 N_0 - N_0) = N_0$ when all four share a component and $\frac{1}{2}(N_0 - N_0) = 0$ otherwise. For (2.4)–(2.5), the case $G(a, b) = 0$ vanishes on both sides; otherwise conditioning on $C_* = A$ factors the weight as
$$
G(a, b)\,\mathbb{P}_D^{ab, 0}(C_* = A) = \frac{T_{ab}(A)\,\widetilde{Z}_{D[V_D \setminus A]}^2}{\widetilde{Z}_D^2}, \tag{2.6}
$$
with conditional law $\mathbb{P}_H^{0, 0}$ on $H = D[V_D \setminus A]$. Multiplying by $G_H(i, l)$ and summing over $A \cap \{i, l\} = \emptyset$ gives $G(a, b)\mathbb{E}[G_H(i, l)] = G(a, b) G(i, l) - J(a, b, i, l)$ by (2.3), proving (2.4). Multiplying by $G_H(i, l)^2 = \mathbb{P}_H^{0,0}(i \leftrightarrow l)$ (by (2.2)) and adding $G(a, b)\mathbb{P}_D^{ab, 0}(i, l \in C_*)$ gives $G(a, b)\mathbb{P}_D^{ab, 0}(i \leftrightarrow l) = G(i, l)\langle \sigma_a \sigma_b \sigma_i \sigma_l \rangle_D$ by switching; expanding $G_H^2 = (G - d)^2$ and substituting (2.4) yields (2.5). $\square$

### 2.2. Pressure, critical-point bounds, and Lee–Yang / Ursell structure

**Lemma 2.3 (Pressure and critical point).**
1. *For every $\beta \ge 0$ and $h \in \mathbb{R}$, $p(\beta, h) = \lim_{L\to\infty} p_{Q^{(L)}}(\beta, h) = \lim_{n\to\infty} p_{\Lambda_n}(\beta, h) = \lim_{L\to\infty} p_{\mathbb{T}_L^3}(\beta, h)$ exists in $[\log 2, \log 2 + 3\beta + |h|]$.*
2. *On $\mathbb{Z}^3$, $\frac{1}{6} < \beta_c \le \beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1 + \sqrt{2}) < \frac{1}{2}$.*
3. *For every $\beta \in (0, \beta_c)$, there exists $c(\beta) > 0$ with $G_\beta(x) \le e^{-c(\beta)\|x\|_1}$ and $\chi(\beta) < \infty$; moreover $\chi(\beta)$ is nondecreasing and $\lim_{\beta\uparrow\beta_c} \chi(\beta) = \infty$.*

*Proof.* (1) Superadditivity of $\log Z_{Q^{(L)}}(\beta, |h|)$ by packing $q^3$ disjoint copies of $Q^{(m)}$ in $Q^{(L)}$ and deleting exterior edges (Lemma 2.1(2)) gives existence and equality with $\Lambda_n$; the $3L^2$ wrap-around edges of $\mathbb{T}_L^3$ alter $\log Z$ by at most $3\beta L^2$. (2) $\phi_{1/6}(\{0\}) = 6\tanh(1/6) < 1$ (exact rational check in `src/verify_all.py`) implies $\beta_c > 1/6$ by `[DCT16]`; restricting to $\Lambda_n^{(2)} \subset \Lambda_n$ and applying Lemma 2.1(2) gives $\beta_c \le \beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1+\sqrt{2})$ (`[DCT16, §2.2]`), and $1 + \sqrt{2} < e$ gives $\beta_c < 1/2$. (3) Exponential decay follows from `[DCT16, Thm. 2.1(2)–(3)]`, monotonicity from Lemma 2.1(2), and $\sum_x G_{\beta_c}(x) = \infty$ from $\phi_{\beta_c}(\Lambda_n) \ge 1$ for all $n \ge 1$, giving $\chi(\beta) \uparrow \infty$ by monotone convergence. $\square$

**Lemma 2.4 (Lee–Yang factorization; `[LY52]`, `[Asa70]`).** *For any nonempty finite simple graph $D = (V_D, E_D)$ with $K_e \ge 0$, there is a multiset $\{\theta_1, \dots, \theta_{|V_D|}\} \subset (0, \pi)$ invariant under $\theta \mapsto \pi - \theta$ such that, listing $\{\theta_m + \ell\pi : 1 \le m \le |V_D|, \ell \ge 0\}$ as $0 < \alpha_1 \le \alpha_2 \le \cdots$, we have $\alpha_1 \le \pi/2$,*
$$
\frac{Z(h)}{Z(0)} = \prod_{j=1}^\infty \left(1 + \frac{h^2}{\alpha_j^2}\right) \quad (h \in \mathbb{C}),
\qquad
\alpha_1^{-2k} \le \sum_{j=1}^\infty \alpha_j^{-2k} \le 2 |V_D| \alpha_1^{-2k} \quad (k \ge 1), \tag{2.7}
$$
*and for $|h| < \alpha_1$, $\log(Z(h)/Z(0)) = \sum_{k=1}^\infty \frac{(-1)^{k-1}}{k}\big(\sum_{j=1}^\infty \alpha_j^{-2k}\big) h^{2k}$.*

*Proof.* On each edge $e$, $q_e(w_1, w_2) = 1 + e^{-2K_e}(w_1 + w_2) + w_1 w_2 \ne 0$ on $\mathbb{D}^2$. Iterated Asano contraction merges the edge variables at each vertex into $z_v$, yielding $P((z_v)) = \sum_{S \subset V_D} (\prod_{v \in S} z_v) \prod_{e \in \partial S} e^{-2K_e} \ne 0$ on $\mathbb{D}^{V_D}$. Setting $z_v = z$ gives a palindromic polynomial $P_0(z)$ with all roots on $\{|z| = 1\} \setminus \{1\}$, written $e^{2i\theta_m}$ ($\theta_m \in (0, \pi)$), symmetric under $\theta \mapsto \pi - \theta$ (hence $\alpha_1 \le \pi/2$). The sum bound follows from $\sum_{\ell=0}^\infty (1 + \ell)^{-2} \le 2$. Writing $Z(h)/Z(0) = \prod_m \sin(\theta_m + ih)/\sin\theta_m$ and applying Euler's sine product gives $(Z(h)/Z(0))^2 = \Pi(h)^2$, hence $Z(h)/Z(0) = \Pi(h)$ as both equal $1$ at $h = 0$. Expanding $\log(1 + h^2/\alpha_j^2)$ via Fubini gives the power series. $\square$

For $x \in \mathbb{R}^{V_D}$ with $\|x\|_1 < \pi/2$, set $\phi_{D, K}(x) := \langle e^{i \sum_u x_u \sigma_u} \rangle_{D, K, 0} \ge \cos\|x\|_1 > 0$, $F_{D, K}(x) := -\ln \phi_{D, K}(x)$, and $H_{D, K, e}(x) := \partial_{K_e} F_{D, K}(x)$. Denote the $k$-th zero-field Ursell function by $u_k^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_k}) := \partial_{h_{j_1}}\cdots\partial_{h_{j_k}} \log Z_{D, K, h}|_{h=0}$ (odd orders vanish).

**Lemma 2.5 (Double-spin component expansion).** *For any finite simple graph $D$, $K \ge 0$, $u_0, v_0 \in V_D$, and $\|x\|_1 < \pi/2$,*
$$
\langle \sigma_{u_0}; \sigma_{v_0} \rangle_{D, K, ix} = \sum_{\{u_0, v_0\} \subset U \subset V_D} w_U^{u_0 v_0}\,\exp\!\big(2(F_{D, K}(x) - F_{D[U^c], K}(x))\big), \qquad w_U^{u_0 v_0} \ge 0, \tag{2.8}
$$
*where $U^c := V_D \setminus U$ and $w_U^{u_0 v_0}$ is independent of $x$.*

*Proof.* Change variables on two copies $(\sigma, \tau)$ to $(s_u, t_u) = ((\sigma_u + \tau_u)/2, (\sigma_u - \tau_u)/2) \in \Omega := \{(\pm 1, 0), (0, \pm 1)\}$. Expanding $\exp(2 K_{uv}(s_u s_v + t_u t_v))$ into currents $(n, m)$, the single-site sum $\sum_{(s, t) \in \Omega} s^k t^l e^{2ix_u s}$ vanishes unless $l$ is even and either $k = 0, l \ge 2$ (value $2$) or $l = 0$ (value $2\cos(2x_u)$). Thus $\partial m = \{u_0\} \triangle \{v_0\}$, and letting $U$ be the component of $u_0$ in $\{m_e > 0\}$, we have $v_0 \in U$ and $l_u \ge 2$ for every $u \in U$, forcing $n_e = 0$ on all edges touching $U$. Summing over $U^c$ reconstructs $Z_{D[U^c], K, ix}^2$, giving (2.8) via $Z_{D[U^c], ix}^2 / Z_{D, ix}^2 = (Z_{D[U^c], 0}^2 / Z_{D, 0}^2) e^{2(F_D(x) - F_{D[U^c]}(x))}$. $\square$

**Proposition 2.6 (Sign and monotonicity of even Ursell functions).** *For every finite simple graph $D$, $K \ge 0$, integer $k \ge 1$, vertices $j_1, \dots, j_{2k} \in V_D$, and edge $e \in E_D$,*
$$
(-1)^{k-1}\frac{\partial u_{2k}^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_{2k}})}{\partial K_e} \ge 0 \qquad\text{and}\qquad (-1)^{k-1} u_{2k}^{D, K}(\sigma_{j_1}, \dots, \sigma_{j_{2k}}) \ge 0. \tag{2.9}
$$

*Proof.* Say $f$ has property $T_n$ if all partial derivatives of $f$ at $0$ of total order $\le n$ are nonnegative ($T_n$ is closed under nonnegative sums, products, and $\exp$ when $f(0) = 0$). Since $(-1)^{k-1}\partial_{K_e} u_{2k}^{D, K} = \partial_{x_{j_1}}\cdots\partial_{x_{j_{2k}}} H_{D, K, e}(0)$, we induct on even $n \ge 0$ that every $H_{D, K, e}$ has $T_n$. For $n = 0$, $H(0) = 0$. Given $T_{n-2}$ ($n \ge 2$): (i) interpolating edges touching $U$ by $\lambda \in [0, 1]$ expresses $F_{D, K} - F_{D[U^c], K} = -\sum_{u \in U}\ln\cos x_u + \sum_{e \cap U \ne \emptyset} K_e \int_0^1 H_{D, K^\lambda, e}\,d\lambda$, which has $T_{n-2}$ (since $-\ln\cos t$ has nonnegative Taylor coefficients by Lemma 2.4 on one spin); (ii) Lemma 2.5 and $\partial_{x_u}\partial_{x_v} F = \langle \sigma_u; \sigma_v \rangle_{ix}$ give $T_n$ for $F_{D, K}$ (with $F(0) = \partial_u F(0) = 0$); (iii) differentiating (2.8) in $x_w$ shows $-i[2\langle \sigma_{u_0}; \sigma_{v_0}\rangle \langle \sigma_w\rangle + \langle \sigma_{u_0}; \sigma_{v_0}; \sigma_w\rangle] = 2\sum_{U \supset \{u_0, v_0\}} w_U^{u_0 v_0}(\partial_{x_w} F_{D[U^c]}) e^{2(F_D - F_{D[U^c]})}$ has $T_{n-1}$ (as $\partial_{x_w} F_{D[U^c]}$ vanishes at $0$ and has $T_{n-1}$, so the exponential is differentiated to order $\le n-2$). Symmetrizing in $(u, v)$ for $e = \{u, v\}$ gives $T_{n-1}$ for $\partial_{x_w} H_{D, K, e} = -i\langle \sigma_u \sigma_v; \sigma_w\rangle_{ix}$, hence $T_n$ for $H_{D, K, e}$. Integrating from $K = 0$ gives the second bound. $\square$

**Proposition 2.7 (Thermodynamic limit of cumulants and $\theta(\beta)$).** *For every $\beta \in [0, \beta_c)$, write $b_{2k}(\beta) := \sum_{v_1, \dots, v_{2k-1} \in \mathbb{Z}^3} u_{2k}^\beta(\sigma_0, \sigma_{v_1}, \dots, \sigma_{v_{2k-1}})$ and $M_\Lambda := \sum_{v \in \Lambda} \sigma_v$. Then:*
1. *For all $k \ge 1$, $|b_{2k}(\beta)| < \infty$, $L^{-3}|u_{2k}(M_{Q^{(L)}})| \le |b_{2k}(\beta)|$, and $\lim_{L\to\infty} L^{-3} u_{2k}(M_{Q^{(L)}}) = b_{2k}(\beta) = \partial_h^{2k} p(\beta, 0)$. In particular, $\chi_2(\beta) = \chi(\beta) \in [1, \infty)$ and $D_4(\beta) = 2\sum_{x, y, z} J_\beta(0, x, y, z) \ge 2\chi_2(\beta)^2 > 0$.*
2. *For finite $\emptyset \ne \Lambda' \subset \Lambda \subset \mathbb{Z}^3$, $\alpha_1(\Lambda, \beta) \le \alpha_1(\Lambda', \beta) \le \pi/2$.*
3. *Setting $r(\beta) := (\limsup_{k\to\infty} (|b_{2k}(\beta)|/(2k)!)^{1/(2k)})^{-1}$, we have $r(\beta) \in (0, \pi/2]$, $\alpha_1(Q^{(L)}, \beta) \downarrow r(\beta)$, $\alpha_1(\Lambda_n, \beta) \downarrow r(\beta)$, $p_L(\beta, h)$ converges compact-uniformly on $\{|h| < r(\beta)\}$ to the holomorphic extension of $p(\beta, \cdot)$, and $\pm i r(\beta)$ are genuine singularities.*
4. *The empirical measures $\mu_L := L^{-3}\sum_{j=1}^\infty \delta_{\alpha_j(Q^{(L)}, \beta)}$ converge vaguely on $(0, \infty)$ to a unique Radon measure $\mu_\beta$ with $\inf\operatorname{supp}(\mu_\beta) = r(\beta)$. Hence all three definitions of $\theta(\beta)$ coincide.*

*Proof.* (1) Monotonicity (Proposition 2.6) gives $L^{-3}|u_{2k}(M_{Q^{(L)}})| \le |b_{2k}(\beta)|$, and interior-cube packing plus monotone convergence gives $\liminf \ge |b_{2k}(\beta)|$. Along $L = 2n + 1$, `[JN24, Thm. 2]` gives convergence to $\partial_h^{2k} p(\beta, 0) \in \mathbb{R}$, so $|b_{2k}(\beta)| < \infty$; retaining $z = 0$ in $D_4 = 2\sum J_\beta(0, x, y, z)$ gives $D_4 \ge 2\chi_2^2$. (2) Follows from (2.7) and $|u_{2k}(M_{\Lambda'})| \le |u_{2k}(M_\Lambda)|$. (3) `[Ott20, Cor. 1.4]` and Lemma 2.3(1) yield $r(\beta) > 0$; (2.7) gives $\alpha_1(Q^{(L)}, \beta) \ge r(\beta)$ and $r(\beta)^{-1} \le \alpha_*^{-1}$ where $\alpha_* = \lim \alpha_1(Q^{(L)}, \beta)$, so $\alpha_* = r(\beta)$. Nonnegativity of $|b_{2k}(\beta)|/(2k)!$ gives singularities at $\pm i r(\beta)$ by Pringsheim's argument. (4) Apply Helly's selection theorem and Weierstrass approximation to $\sigma_L := L^{-3}\sum_j \alpha_j^{-2} \delta_{\alpha_j^{-2}}$ on $[0, r(\beta)^{-2}]$, push forward under $t \mapsto t^{-1/2}$, and identify $\sup\operatorname{supp}(\sigma_\beta) = \lim_{m\to\infty}(\int t^m\,d\sigma_\beta)^{1/m} = r(\beta)^{-2}$. $\square$

---

## 3. Exact $\mathbb{Q}(\sqrt{2})$ spectral floor, infrared, and sliding-scale bounds

Fix $\beta \in [1/6, \beta_c)$ throughout Sections 3–7. By Lemma 2.3(2)–(3), $G_\beta \in \ell^1(\mathbb{Z}^3)$ and $\beta < \beta_c \le \beta_c(\mathbb{Z}^2) = \frac{1}{2}\ln(1 + \sqrt{2})$.

**Lemma 3.1 (Pointwise decay and exact $\mathbb{Q}(\sqrt{2})$ spectral floor).** *For every $\beta \in [0, \beta_c)$:*
1. *For every integer $n \ge 1$ and $x \in \mathbb{Z}^3$ with $|x| \ge n$, $G_\beta(x) \le g(n) \le \frac{3}{4} X_n / n^3$.*
2. *For every $k \in [-\pi, \pi]^3$, $\widehat{G}_\beta(k) \ge \frac{1}{2}\operatorname{sech}^2(6\beta) > \frac{1}{100}$, and for every finite $F \subset \mathbb{Z}^3$, $G_{\beta, FF} \succeq \frac{1}{100} I_F$.*

*Proof.* (1) By `[ADC21, Prop. 5.1]`, $g$ is nonincreasing and $g(\|y\|_1) \le G_\beta(y) \le g(|y|)$. Since $|\{y \in \mathbb{Z}^3 : \|y\|_1 \le n\}| = (4n^3 + 6n^2 + 8n + 3)/3 > \frac{4}{3} n^3$, we get $X_n \ge \frac{4}{3} n^3 g(n)$. (2) Partitioning $\Lambda_L$ into bipartite sublattices $V_{\mathrm{ev}}, V_{\mathrm{od}}$ and conditioning on $\sigma_{V_{\mathrm{od}}}$, each spin in $V_{\mathrm{ev}}$ has variance $\operatorname{sech}^2(h_x) \ge \operatorname{sech}^2(6\beta)$; averaging the two parities gives $\sum_{x, y \in \Lambda_L} c_x \overline{c_y} \langle \sigma_x \sigma_y \rangle_{\Lambda_L, \beta, 0} \ge \frac{1}{2}\operatorname{sech}^2(6\beta) \sum_x |c_x|^2$. By Lemma 2.3(2), $6\beta < 6\beta_c(\mathbb{Z}^2) = 3\ln(1 + \sqrt{2})$. In $\mathbb{Q}(\sqrt{2})$, $(1 + \sqrt{2})^3 = 7 + 5\sqrt{2}$ and $(\sqrt{2} - 1)^3 = 5\sqrt{2} - 7$, so
$$
2\cosh^2\!\big(3\ln(1 + \sqrt{2})\big) = \frac{1}{2}\big((1 + \sqrt{2})^3 + (\sqrt{2} - 1)^3\big)^2 = \frac{1}{2}(10\sqrt{2})^2 = 100
$$
identically (verified in `src/verify_all.py`). Hence $\frac{1}{2}\operatorname{sech}^2(6\beta) > \frac{1}{100}$. Taking $c$ supported on $F$ and $c_x = |\Lambda_L|^{-1/2} e^{ik\cdot x}$ and letting $L \to \infty$ gives both claims. $\square$

**Lemma 3.2 (Gaussian domination and infrared bound; `[FSS76]`, `[FILS78]`).** *For every $\beta \in (0, \beta_c)$ and $p \in \mathbb{R}^3$, $E(p)\widehat{G}_\beta(p) \le 1/\beta$.*

*Proof.* On $\mathbb{T}_{2L}^3$ ($L \ge 2$), reflection positivity across coordinate planes splitting $\mathbb{T}_{2L}^3$ into halves $V_\pm$ shows $\mathcal{Z}(h) := \sum_\sigma \exp(-\frac{\beta}{2}\sum_{e=(x,y)}(\sigma_x - \sigma_y + h_e)^2) \le \mathcal{Z}(0)$ for all $h \in \mathbb{R}^{\vec{E}}$ (picking a maximizer $h^*$ with maximal number of zero entries, Cauchy–Schwarz $\mathcal{Z}(h)^2 \le \mathcal{Z}(h^+)\mathcal{Z}(h^-)$ contradicts $h^* \ne 0$). Setting $h_{(x, y)} = t(f(x) - f(y))$ for $f(x) = \cos(p \cdot x), \sin(p \cdot x)$ ($p \in \frac{\pi}{L}\mathbb{Z}^3$), expanding to $O(t^2)$, dividing by $(2L)^3 E(p)$, and letting $L \to \infty$ via `[ADC21, Prop. 5.2(3)]` yields $E(p)\widehat{G}_\beta(p) \le 1/\beta$ on $\pi\mathbb{Q}^3$, hence on $\mathbb{R}^3$ by continuity. $\square$

**Lemma 3.3 (Cartesian spectral representation).** *For every $\beta \in (0, \beta_c)$, put $m_0 := (e^{c(\beta)/2} - e^{-c(\beta)/2})^2 > 0$. For every $p_\perp \in [-\pi, \pi]^2$, there exist $c_0(p_\perp) \ge 0$ and a nonnegative Borel measure $\rho_{p_\perp}$ on $[m_0, \infty)$ with $\int m^{-1}\,d\rho_{p_\perp}(m) < \infty$ such that*
$$
\widehat{G}_\beta(p_1, p_\perp) = c_0(p_\perp) + \int_{[m_0, \infty)} \frac{d\rho_{p_\perp}(m)}{E_1(p_1) + m} \qquad (p_1 \in [-\pi, \pi]). \tag{3.1}
$$
*Consequently, in each coordinate $j \in \{1, 2, 3\}$, $\widehat{G}_\beta(p)$ is nonincreasing and $p_j^2 \widehat{G}_\beta(p)$ is nondecreasing in $|p_j| \in [0, \pi]$.*

*Proof.* On $\mathbb{T}_{M, \ell} = (\mathbb{Z}/M\mathbb{Z}) \times (\mathbb{Z}/\ell\mathbb{Z})^2$, the slice transfer matrix $T_\ell = D_\ell^{1/2} V_\ell D_\ell^{1/2}$ is symmetric, strictly positive definite, and entrywise positive. Letting $M \to \infty$ (Perron–Frobenius), then $\ell \to \infty$ (via Lemma 2.1(3) and `[ADC21, Prop. 5.2(2)]`), then averaging box size $\ell_0 \to \infty$ (Helly's theorem twice) yields $a_n(p_\perp) = \sum_{z_\perp} e^{ip_\perp\cdot z_\perp} G_\beta(n, z_\perp) = \int_{[0, e^{-c(\beta)}]} \lambda^n\,d\nu_{p_\perp}(\lambda)$ for all $n \ge 0$. Summing over $n \in \mathbb{Z}$ and substituting $m(\lambda) = \lambda^{-1} + \lambda - 2 \ge m_0$ gives (3.1). Since $E_1(p_1)$ and $p_1^2/E_1(p_1)$ are nondecreasing on $[0, \pi]$, both monotonicity claims follow. $\square$

**Lemma 3.4 (Diagonal Fourier monotonicity).** *For every $\beta \in (0, \beta_c)$ and $p \in [-\pi, \pi]^3$ with $\|p\|_1 \le \pi/2$,*
$$
\widehat{G}_\beta(p) \ge \widehat{G}_\beta(\|p\|_1, 0, 0) - \frac{1}{2\beta}. \tag{3.2}
$$
*In particular, for $\beta \in [1/6, \beta_c)$, $\widehat{G}_\beta(p) \ge \widehat{G}_\beta(\|p\|_1, 0, 0) - 3$.*

*Proof.* In rotated coordinates $u = x_1 + x_2$, $v = x_1 - x_2$ on the cylinder $\Gamma_{2N, \ell}$ ($u \equiv v \pmod 2$), the two-step transfer matrix $K = T T^*$ is positive semidefinite and entrywise positive. Passing $N \to \infty$, $\ell \to \infty$ (`[ADC21, Prop. 5.2(2)]`), and $\ell_0 \to \infty$ via Helly gives $\frac{1}{2}[\widehat{G}_\beta(s+\delta, s-\delta, p_3) + \widehat{G}_\beta(s+\delta+\pi, s-\delta+\pi, p_3)] = \int_{[0, e^{-c(\beta)}]} \frac{1-\lambda^2}{1 - 2\lambda\cos(2\delta) + \lambda^2}\,d\mu_{s, p_3}(\lambda)$, which is nonincreasing in $|\delta| \in [0, \pi/2]$. For $q_1, q_2 \ge 0$ with $q_1 + q_2 \le \pi/2$, comparing $\delta_1 = |q_1 - q_2|/2$ with $\delta_2 = s = (q_1 + q_2)/2$ and using Lemma 3.2 ($\widehat{G}_\beta(q_1+\pi, q_2+\pi, p_3) \le 1/(4\beta)$ as $E \ge 4$) yields $\widehat{G}_\beta(q_1, q_2, p_3) \ge \widehat{G}_\beta(q_1 + q_2, 0, p_3) - \frac{1}{4\beta}$. Applying this twice gives (3.2). $\square$

For an integer $m \ge 1$ and $q \in [-\pi m, \pi m]^3$, set $w_m(q) := \widehat{G}_\beta(q/m) / X_m$ and $u_m(q) := X_m / \widehat{G}_\beta(q/m)$.

**Proposition 3.5 (Tightened explicit sliding-scale infrared bound).** *Let $\beta \in [1/6, \beta_c)$ and put $C_1 := 37$, $C_A := 235$, $C_{\mathrm{SS}} := 7050$, $C_3 := 220$, and $C_3^{\mathrm{sm}} := 66000$.*
1. *For every integer $m \ge 1$, $\widehat{G}_\beta(1/m, 1/m, 1/m) \le 37 X_m$ and $A_m := \widehat{G}_\beta(\frac{\pi}{2m}, 0, 0) \le 235 X_m$.*
2. *For all integers $M \ge m \ge 1$, $X_M \le 30 (M/m)^2 A_m \le 7050 (M/m)^2 X_m$. For all reals $t \ge s \ge 1$, $X_t \le 28200 (t/s)^2 X_s$.*
3. *For every integer $m \ge 1$ and $|k|_\infty \le 1/m$, $\widehat{G}_\beta(k) \ge X_m / 66000$; if in addition $X_m \ge 660$, then $m \ge 2$ and $\widehat{G}_\beta(k) \ge X_m / 220$.*
4. *For every integer $m \ge 1$ with $X_m \ge 660$ and every $q \in [-\pi m, \pi m]^3$, $u_m(q) \le 220 \prod_{i=1}^3 (1 + q_i^2)$.*
5. *For every integer $m \ge 1$ and $q_2 \in [-\pi m, \pi m] \setminus \{0\}$, $w_m(0, q_2, 0) \le 590 / q_2^2$ if $|q_2| < \pi/2$, and $w_m(0, q_2, 0) \le 235$ if $|q_2| \ge \pi/2$.*

*Proof.* Let $D_m(t) = \frac{\sin^2(mt/2)}{m\sin^2(t/2)} = \sum_{|n|<m} (1 - |n|/m) e^{int}$ be the Fejér kernel ($0 \le D_m \le m$, probability density under $dt/(2\pi)$), so that
$$
\int_{[-\pi, \pi]^3} \widehat{G}_\beta(k) \prod_{i=1}^3 D_m(k_i)\,\frac{dk}{(2\pi)^3} = \sum_{x \in \mathbb{Z}^3} G_\beta(x) \prod_{i=1}^3 \left(1 - \frac{|x_i|}{m}\right)_+. \tag{3.3}
$$
(1) The right-hand side is at most $X_m$. For $t \in [0, 1/m]$, $u = mt/2 \in [0, 1/2]$ and $D_m(t) \ge m(\sin u / u)^2 \ge m(1 - u^2/6)^2$. Splitting $[0, 1/m]$ into $[0, 1/(2m)]$ ($u \le 1/4$) and $[1/(2m), 1/m]$ ($u \le 1/2$) gives
$$
\int_{-1/m}^{1/m} D_m(t)\,\frac{dt}{2\pi} \ge \frac{1}{\pi}\left[\frac{1}{2}\left(1 - \frac{1}{96}\right)^2 + \frac{1}{2}\left(1 - \frac{1}{24}\right)^2\right] =: I_1,
$$
and $37 I_1^3 \ge 1$ (exact rational check in `src/verify_all.py`), yielding $\widehat{G}_\beta(1/m, 1/m, 1/m) \le 37 X_m$ by Lemma 3.3. For $A_m$, restricting to $[-\pi/(6m), \pi/(6m)]$ ($u \le \pi/12$) gives $\int D_m(t)\frac{dt}{2\pi} \ge \frac{1}{6}(1 - (\pi/12)^2/6)^2 =: I_2$ with $232 I_2^3 \ge 1$; Lemma 3.4 and $X_m \ge 1$ give $A_m \le 232 X_m + 3 \le 235 X_m$.

(2) In (3.3) with $3M$ in place of $m$, every $x \in \Lambda_M$ has $1 - |x_i|/(3M) \ge 2/3$, so the right-hand side is at least $\frac{8}{27} X_M$. Set $R := \frac{3\pi}{10 M} \le \frac{\pi}{2m}$. For $k \ne 0$, putting $\rho = |k|_\infty$, Lemma 3.3 gives $\widehat{G}_\beta(k) \le \widehat{G}_\beta(\rho, 0, 0) \le A_m \max(1, (\frac{\pi}{2m\rho})^2)$. On $\{|k|_\infty \ge R\}$, $\widehat{G}_\beta(k) \le (5/3)^2 (M/m)^2 A_m = \frac{25}{9}(M/m)^2 A_m$. On $\{0 < |k|_\infty < R\}$, using $D_{3M} \le 3M$ and $\int_{|k|_\infty < R} |k|_\infty^{-2}\,dk = 24 R$ bounds the contribution by $\frac{\pi^2 A_m}{4 m^2}\frac{27 M^3}{8\pi^3}\cdot 24 \cdot \frac{3\pi}{10 M} = \frac{243}{40}(M/m)^2 A_m$. Since $\frac{27}{8}(\frac{25}{9} + \frac{243}{40}) < 30$ (exact rational check), $X_M \le 30 (M/m)^2 A_m \le 7050 (M/m)^2 X_m$. For reals $t \ge s \ge 1$, $\lfloor s \rfloor > s/2$ gives $X_t \le 28200 (t/s)^2 X_s$.

(3) If $X_m \ge 660$, then $m \ge 2$ (as $X_1 \le 27$), so $3/m \le 3/2 < \pi/2$ and Lemmas 3.3–3.4 plus part (2) ($A_m \ge X_m/30$) yield $\widehat{G}_\beta(k) \ge (\frac{\pi}{6})^2 \frac{X_m}{30} - 3 \ge (\frac{\pi^2}{1080} - \frac{3}{660}) X_m > X_m / 220$. If $X_m < 660$, Lemma 3.1(2) gives $\widehat{G}_\beta(k) > \frac{1}{100} > \frac{X_m}{66000}$.

(4) Follows from part (3) and coordinatewise monotonicity of $p_i^2 \widehat{G}_\beta(p)$ (Lemma 3.3) with $\tilde{q}_i = \min(|q_i|, 1)$. (5) Follows from part (2), $A_m \le 235 X_m$, and $235 \pi^2 / 4 < 590$. $\square$

---

## 4. Exact-prediction monotonicity and tightened subcritical growth

### 4.1. Linear prediction matrices and bond monotonicity

For a finite graph $D = (V_D, E_D)$ with couplings $K_e \ge 0$, a finite set $V$ (using zero extension of $G_D$ off $V_0 := V \cap V_D$), a nonempty subset $S \subset V$, the diagonal matrix $E_{xx} = \mathbf{1}_{x \in S}$, and a fixed scalar $X > 0$, define $P_t^D := (I_V + \frac{t}{X} G_D E)^{-1} G_D$ ($t \ge 0$), and when $V \subset V_D$ define $P_\infty^D := G_D - G_{D, \cdot S} (G_{D, SS})^{-1} G_{D, S \cdot}$. (For $G_\beta$ on $\mathbb{Z}^3$ at $\beta < \beta_c$ and finite nonempty $S$, Lemma 3.1(2) gives $G_{\beta, SS} \succ 0$, defining $P_{t, S}$ and $P_{\infty, S}$ identically.)

**Lemma 4.1 (Prediction formulas and bond monotonicity).**
1. *For every $t > 0$, the Woodbury identity $P_t^D = G_D - G_{D, \cdot S}(\frac{X}{t} I_S + G_{D, SS})^{-1} G_{D, S \cdot}$ holds (including under zero extension). Thus $P_t^D$ is symmetric, $0 \preceq P_t^D \preceq G_D$, $(I_V + \frac{t}{X} G_D E)^{-1} = I_V - \frac{t}{X} P_t^D E$, $P_t^D(I_V + \frac{t}{X} E G_D) = G_D$, and for all $f \in \mathbb{R}^V$,*
   $$
   P_t^D(f, f) = \min_{\operatorname{supp} b \subset S} \left[ G_D(f - b, f - b) + \frac{X}{t}\|b\|_2^2 \right], \tag{4.1}
   $$
   *with unique minimizer $b_t = \frac{t}{X} E P_t^D f$. If $V \subset V_D$, then $P_\infty^D(f, f) = \min_{\operatorname{supp} b \subset S} G_D(f - b, f - b)$ with unique minimizer $b_\infty$ equal on $S$ to $G_{D, SS}^{-1} G_{D, S \cdot} f$, and $0 \preceq P_\infty^D \preceq P_t^D \preceq G_D$. Both forms are invariant under enlarging $V$ while keeping $S \cup \operatorname{supp} f \subset V$.*
2. *Assume $V \subset V_D$, let $e = \{u, v\} \in E_D$, and put $M_e := \partial_{K_e} G_D$. Then for $f \in \mathbb{R}^V$ and $t > 0$, $\partial_{K_e} P_t^D(f, f) = M_e(W_t, W_t)$ with $W_t := f - \frac{t}{X} E P_t^D f$. If in addition $e \cap S \ne \emptyset$, then with $W := f - b_\infty$,*
   $$
   \partial_{K_e} P_\infty^D(f, f) = -2 J_D(u, v, W, W) \le 0. \tag{4.2}
   $$

*Proof.* (1) Multiplying the Woodbury expression on the left by $I_V + \frac{t}{X} G_D E$ gives $G_D$, establishing symmetry, the inverse identities, and $P_t^D(I_V + \frac{t}{X} E G_D) = G_D$. The unique critical point of the strictly convex objective $\Phi_t(b) = G_D(f - b, f - b) + \frac{X}{t}\|b\|_2^2$ satisfies $E G_D(f - b) = \frac{X}{t} b$, solved by $b_t = \frac{t}{X} E P_t^D f$ with value $P_t^D(f, f)$; similarly $b_\infty$ solves $(G_D(f - b))_S = 0$ with value $P_\infty^D(f, f) \le P_t^D(f, f) \le G_D(f, f)$. (2) Differentiating $\Phi_t(b_t)$ and $G_D(W, W)$ eliminates the $\partial_{K_e} b$ terms by first-order optimality. Expanding $M_e(x, y) = G_D(u, x) G_D(v, y) + G_D(u, y) G_D(v, x) - 2 J_D(u, v, x, y)$ gives $M_e(W, W) = 2 G_D(u, W) G_D(v, W) - 2 J_D(u, v, W, W)$. When $e \cap S \ne \emptyset$, at least one of $G_D(u, W), G_D(v, W)$ vanishes since $(G_D W)_S = 0$. Finally, $\varphi(s) := \langle \sigma_u; \sigma_v \rangle_{D, K, sW}$ (extending $W$ by $0$ off $V$) attains its global maximum at $s = 0$ by `[DSS23, Cor. 1.3]`, so $0 \ge \varphi''(0) = -2 J_D(u, v, W, W)$. $\square$

**Corollary 4.2 (Separation inequality).** *Let $\beta \in [0, \beta_c)$, let $S \subset \mathbb{Z}^3$ be finite and nonempty, and let $f, h : \mathbb{Z}^3 \to [0, \infty)$ be finitely supported with $S \cap (\operatorname{supp} f \cup \operatorname{supp} h) = \emptyset$ such that every nearest-neighbor path from $\operatorname{supp} f$ to $\operatorname{supp} h$ visits $S$. Then*
$$
2 G_\beta(f, h) \le \sup\left\{\frac{G_\beta(b, f + h)^2}{G_\beta(b, b)} : b \in \mathbb{R}^{\mathbb{Z}^3} \setminus \{0\},\; \operatorname{supp} b \subset S\right\}. \tag{4.3}
$$

*Proof.* Set $D_1 = \Lambda_n \supset S \cup \operatorname{supp} f \cup \operatorname{supp} h$ and obtain $D_0$ by setting to $0$ all couplings incident to $S$. By (4.2) and Lemma 2.1(2), with $p = f + h$, $P_\infty^{D_1}(p, p) \le P_\infty^{D_0}(p, p) \le G_{D_0}(p, p) = G_{D_0}(f, f) + G_{D_0}(h, h) \le G_{D_1}(f, f) + G_{D_1}(h, h)$. Subtracting from $G_{D_1}(p, p)$ gives $2 G_{D_1}(f, h) \le \langle (G_{D_1} p)_S, (G_{D_1, SS})^{-1} (G_{D_1} p)_S \rangle$; letting $n \to \infty$ (via Lemma 3.1(2)) and testing $b_* = G_{\beta, SS}^{-1}(G_\beta p)_S$ yields (4.3). $\square$

### 4.2. Tightened cube-boundary prediction and subcritical growth

For any integer $R \ge 1$, write $d_1 := X_1$, $d_{2^j} := X_{2^j} - X_{2^{j-1}} \ge 0$ ($j \ge 1$), and $\Sigma_R := \sum_{j=0}^{\lfloor \log_2 R \rfloor} d_{2^j} / 2^j \ge X_1 \ge 1$.

**Proposition 4.3 (Tightened cube-boundary prediction bound).** *Let $\beta \in [1/6, \beta_c)$ and put $C_P := 10^{18}$. For every integer $R \ge 1$,*
$$
g(12 R) \le \frac{C_P R^2 g(R)^2}{\Sigma_R}. \tag{4.4}
$$

*Proof.* Let $q_R(n) := R^{-2}(R - |n|)_+$ ($\|q_R\|_1 = 1$, $\operatorname{supp} q_R \subset [-(R-1), R-1]$, $\|q_R(\cdot \pm 1) - q_R\|_1 = 2/R$, $\|\Delta_1 q_R\|_1 = 4/R^2$). Set $f(x) := \prod_{i=1}^3 q_R(x_i)$, $h(x) := f(x - 6 R e_1)$, and $S := \{x \in \mathbb{Z}^3 : |x| = 3R\}$. Then $S$ separates $\operatorname{supp} f \subset \Lambda_{R-1}$ from $\operatorname{supp} h \subset 6 R e_1 + \Lambda_{R-1}$ and avoids both; for $x \in \operatorname{supp} f$ and $y \in \operatorname{supp} h$, $\|x - y\|_1 \le 6(R - 1) + 6 R < 12 R$, so $G_\beta(f, h) \ge g(12 R)$ by `[ADC21, Prop. 5.1]`.

Put $\psi := G_\beta * (f + h)$ and fix an integer $1 \le s \le R$. Use the $C^1$ cubic Hermite ramp $\phi_0(u) := 1 - 3 u^2 + 2 u^3$ on $[0, 1]$ (with $\phi_0(u) = 1$ for $u \le 0$, $0$ for $u \ge 1$), which satisfies $\phi_0'(0) = \phi_0'(1) = 0$, $|\phi_0'(u)| = 6u(1-u) \le 3/2$, and $|\phi_0''(u)| = |12u - 6| \le 6$ (so $\phi_0'$ is $6$-Lipschitz on $\mathbb{R}$). Define even $C^1$ cutoffs $\zeta_s(t) := \phi_0((|t| - 3R)/s)$ and $\gamma_s(t) := 1 - \phi_0((3R - |t|)/s)$ (noting $3R - s \ge 2R \ge 2 > 0$), and set $\theta_s(x) := \prod_{i=1}^3 \zeta_s(x_i) - \prod_{i=1}^3 \gamma_s(x_i)$. Then $0 \le \theta_s \le 1$, $\theta_s \equiv 1$ on $S$, $\theta_s = 0$ outside $\mathcal{A}_s := \{3R - s \le |x| \le 3R + s\}$, $|\theta_s(x \pm e_i) - \theta_s(x)| \le 3/s$, and $|\Delta_i \theta_s(x)| \le 12/s^2$. Since $2s + 1 \le 3s$ and $s \le R$,
$$
|\mathcal{A}_s| = (6R + 2s + 1)^3 - (6R - 2s - 1)^3 = 6(6R)^2(2s + 1) + 2(2s + 1)^3 \le (216 \cdot 3 + 2 \cdot 27) R^2 s = 702 R^2 s.
$$
For $x \in \mathcal{A}_s$ and $z \in \Lambda_R \cup (6 R e_1 + \Lambda_R)$, $|x - z| \ge R$, so $|\psi(x)| \le 2 g(R)$, $|\psi(x \pm e_i) - \psi(x)| \le \frac{4}{s} g(R)$, and $|\Delta_i \psi(x)| \le \frac{8}{s^2} g(R)$. By the discrete Leibniz identity, $|\Delta_i(\theta_s \psi)(x)| \le (12 \cdot 2 + 8 + 2 \cdot 3 \cdot 4) s^{-2} g(R) = 56 s^{-2} g(R)$ and $|(1 - s^2\Delta)(\theta_s \psi)(x)| \le (2 + 3 \cdot 56) g(R) = 170 g(R)$. Since $702 \cdot 170^2 < 2.1 \times 10^7$, $\|(1 - s^2\Delta)(\theta_s \psi)\|_2^2 < 2.1 \times 10^7 R^2 s g(R)^2$.

For any nonzero $b$ supported on $S$, Plancherel and Cauchy–Schwarz yield
$$
G_\beta(b, f + h)^2 \le 2.1 \times 10^7 R^2 s g(R)^2 \int_{[-\pi, \pi]^3} |\widehat{b}(k)|^2 (1 + s^2 E(k))^{-2}\,\frac{dk}{(2\pi)^3}. \tag{4.5}
$$
We verify $\sum_{j=0}^{\lfloor \log_2 R \rfloor} d_{2^j}(1 + 4^j E(k))^{-2} \le 7 \times 10^{10} \widehat{G}_\beta(k)$ for all $k \in [-\pi, \pi]^3$: at $k = 0$ the LHS is $X_{2^{\lfloor \log_2 R \rfloor}} \le X_R \le \widehat{G}_\beta(0)$; for $0 < |k|_\infty \le 1$, putting $m := \lfloor 1/|k|_\infty \rfloor \ge 1$ gives $E(k) \ge (\pi m)^{-2}$, so terms $2^j \le m$ telescope to $X_m$ and terms $2^j > m$ are bounded by $\frac{4}{3} C_{\mathrm{SS}} \pi^4 X_m$ (Prop. 3.5(2)), totaling $(1 + \frac{4}{3}\cdot 7050\pi^4)\cdot 66000\,\widehat{G}_\beta(k) < 7 \times 10^{10} \widehat{G}_\beta(k)$ (Prop. 3.5(3)); for $|k|_\infty > 1$, $E(k) > 4/\pi^2$ gives $7050 \cdot 27 \cdot \frac{\pi^4}{16}\cdot \frac{4}{3}\cdot 100\,\widehat{G}_\beta(k) < 7 \times 10^{10} \widehat{G}_\beta(k)$ (Lemma 3.1(2)). Multiplying (4.5) at $s = 2^j$ by $d_{2^j}/2^j$, summing over $j = 0, \dots, \lfloor \log_2 R \rfloor$, and applying Corollary 4.2 gives (4.4) with $C_P = 10^{18} \ge \frac{1}{2}(2.1 \times 10^7)(7 \times 10^{10})$. $\square$

**Corollary 4.4 (Tightened subcritical growth and two-point floor).** *Let $\beta \in [1/6, \beta_c)$ and put $C_{\mathrm{lin}} := 10^{22}$ and $c_A := 10^{-27}$. For any dyadic $R$ with $X_R \le 10^{-5} \chi(\beta)$:*
1. *$R^2 g(R) > (2 \times 10^{21})^{-1} \Sigma_R$; in particular $g(R) \ge (2 \times 10^{21})^{-1} X_R / R^3$.*
2. *For dyadic $r \in [1, R]$, $X_r / X_R \le \frac{C_{\mathrm{lin}}}{2} r / R$; for real $r \in [1, R]$, $X_r / X_R \le C_{\mathrm{lin}} r / R$. If $R \ge 660 C_{\mathrm{lin}}$, then $X_R \ge 660$.*
3. *If $s$ is dyadic with $X_{32 s} \le 10^{-5} \chi(\beta)$, then $g(32 s) \ge c_A X_s / s^3$.*

*Proof.* (1) Set $R_k := 12^k R$ ($k \ge 0$) and $u_k := C_P R_k^2 g(R_k) / \Sigma_R$. Since $\Sigma_{R_k} \ge \Sigma_R$, Proposition 4.3 gives $u_{k+1} \le 144 u_k^2$. If $u_0 \le 1/1728$, then $144 u_0 \le 1/12$, so $u_k \le u_0 12^{-(2^k - 1)}$ and $R_k^3 g(R_k) \le R^3 g(R) 12^{k - (2^k - 1)}$. Since $\sum_{k=0}^\infty 12^{k - (2^k - 1)} \le 1 + 1 + \frac{1}{11} < 3$ and $|\Lambda_{12 R_k}| \le 25^3 R_k^3$, Lemma 3.1(1) gives $\chi(\beta) \le (1 + 25^3 \cdot 3 \cdot \frac{3}{4}) X_R < 10^5 X_R$, contradiction. Thus $u_0 > 1/1728$, and $1728 C_P = 1.728 \times 10^{21} < 2 \times 10^{21}$. (2) For dyadic $r \le R$, $X_r / r \le \Sigma_R < 2 \times 10^{21} \cdot \frac{3}{4} X_R / R < 5 \times 10^{21} X_R / R = \frac{C_{\mathrm{lin}}}{2} X_R / R$; rounding real $r \in [1, R]$ up to the next dyadic integer multiplies by at most $2$. Taking $r = 1$ gives $X_R \ge R / C_{\mathrm{lin}} \ge 660$ when $R \ge 660 C_{\mathrm{lin}}$. (3) Apply (1) to $32 s$: $g(32 s) \ge (2 \times 10^{21} \cdot 32^3)^{-1} X_s / s^3 \ge 10^{-27} X_s / s^3$. $\square$

---


## 5. Four-current inequality and transport of two arguments

Fix a finite vertex set $V$ and a loopless labelled multigraph $\mathcal{M}$ on $V$ whose odd-degree set consists of four distinct marks $x_1, x_2, x_3, x_4$. For $4$-colourings of the labelled edges of $\mathcal{M}$ by $\{1, 2, 3, 4\}$: let $L$ count colourings with $\partial n^{(1)} = \{x_1, x_2, x_3, x_4\}$ and $\partial n^{(2)} = \partial n^{(3)} = \partial n^{(4)} = \emptyset$; for each pairing $\pi = \{P_1, P_2\}$ ($x_1 \in P_1$), let $R_\pi$ count colourings with $\partial n^{(1)} = P_1$, $\partial n^{(2)} = P_2$, $\partial n^{(3)} = \partial n^{(4)} = \emptyset$; and let $T_\pi$ count those in which all four marks lie in a single component of $n^{(1)} + n^{(2)}$.

**Proposition 5.1 (Four-colour pairing inequality).** *$T_\pi$ takes a common value $T$ for all three pairings, $R_\pi \ge T$, $L = \sum_\pi R_\pi - 2T$, $L^2 \le \sum_\pi R_\pi^2$, and $\sum_{\pi < \rho} (R_\pi - T)(R_\rho - T) \le T^2$. In particular, $R_\pi R_{\pi'} \le T(R_\pi + R_{\pi'})$ for any $\pi \ne \pi'$.*

*Proof.* Fixing the vacuum colours $3, 4$, Lemma 2.1(1) shows that on the remaining multigraph $\mathcal{M}'$ all three pairing splits are feasible iff all four marks share a component (contributing $N_0(\mathcal{M}')$ to each $T_\pi$), and otherwise precisely one pairing is feasible; summing yields $T_\pi = T$, $R_\pi \ge T$, and $L = \sum_\pi R_\pi - 2T$.

Relabel colours by $\mathbb{F} := \mathbb{F}_2^2$, put $q(p) := p_1 p_2$, $J_0(p_1, p_2) := (p_2, p_1)$, and $O_{i, p} := \frac{1}{2}(-1)^{q(i) + i \cdot p}$ (orthogonal: $\sum_i O_{i, p} O_{i, p'} = \delta_{p, p'}$). At each vertex $x \in V$, take i.i.d. uniform signs $s_p(x), t_p(x) \in \{\pm 1\}$ ($p \in \mathbb{F}$) and define $\phi_{h, i}(x) := \sum_{p \in \mathbb{F}} O_{i, p} s_p(x) t_{p+h}(x)$. Writing $s_p = (-1)^{a q(p) + u \cdot p + c}$ and $t_p = (-1)^{b q(p) + v \cdot p + d}$ with $(a, u, c, b, v, d)$ uniform and $\lambda = u + v$: when $a = b$, $\phi_{h, i} = 2\mathbf{1}_{i = \lambda + b J_0 h}(-1)^{(v + b\lambda)\cdot h + c + d + q(\lambda)}$; when $a \ne b$, $\phi_{h, i} = (-1)^{(J_0\lambda)\cdot i + (v+b\lambda)\cdot h + c + d + q(\lambda) + b(i\cdot h)}$ (all $256 \times 16 = 4096$ entries and conditional uniformity verified in `src/verify_all.py`). Hence every single-site monomial expectation $\mathbb{E}[\prod_{r=1}^m \phi_{h_r, i_r}]$ is nonnegative. Expanding
$$
0 \le \mathcal{I} := \mathbb{E}\!\left[\left(\prod_{i \in \mathbb{F}} \phi_{0, i}(x_i)\right) \prod_{e = \{x, y\} \in E(\mathcal{M})} \left(\sum_{h, i \in \mathbb{F}} \phi_{h, i}(x)\phi_{h, i}(y)\right)\right] = \frac{1}{4}\left(\sum_\pi R_\pi^2 - L^2\right)
$$
(using $\sum_p \prod_{i \in \mathbb{F}} O_{i, p} = -1/4$ and row orthogonality giving $+1/4$ for each pairing) yields $L^2 \le \sum_\pi R_\pi^2$. Substituting $R_\pi = T + B_\pi$ ($B_\pi \ge 0$) and $L = T + \sum_\pi B_\pi$ yields $\sum_{\pi < \rho} B_\pi B_\rho \le T^2$, and dropping the third term gives $R_\pi R_{\pi'} \le T(R_\pi + R_{\pi'})$. $\square$

**Proposition 5.2 (Two-site transport inequality).** *Let $(G, J)$ be $(G_D, J_D)$ on a finite simple zero-field ferromagnetic graph or $(G_\beta, J_\beta)$ on $\mathbb{Z}^3$ ($\beta \ge 0$). For nonnegative finitely supported $A_1, \dots, A_4$ and $b(u, v) \ge 0$, writing $a_i(u) := \sum_x A_i(x) G(x, u)$ and $H_{ij}(u, w) := a_i(u) a_j(w) + a_i(w) a_j(u)$,*
$$
\left(\sum_{u, v} b(u, v) a_1(u) a_4(v) J(A_2, u, A_3, v)\right)^2 \le J(A_1, A_2, A_3, A_4) \sum_{ij \mid kl} \sum_{u, v, w, z} b(u, v) b(w, z) G(u, w) G(v, z) H_{ij}(u, w) H_{kl}(v, z), \tag{5.1}
$$
*summed over $(i, j, k, l) \in \{(1, 2, 3, 4), (1, 3, 2, 4)\}$.*

*Proof.* First take distinct vertices $x_1, \dots, x_4$ on a finite graph $D$. On fixed $\mathcal{M}$ ($\partial M = \{x_1, x_2, x_3, x_4\}$), let $C_{uv}(M)$ count $4$-colourings with sources $(x_1 u, x_2 u, x_3 v, x_4 v)$ and $u \leftrightarrow v$ in $n^{(2)} + n^{(3)}$; swapping colours $2, 3$ along a canonical path in $n^{(2)} + n^{(3)}$ maps bijectively to $(x_1 u, x_2 v, x_3 u, x_4 v)$. By switching (Lemma 2.1(1)), $S_M := \sum_{u, v} b(u, v) C_{uv}(M) \le \sum_{\omega \in \Omega_j} Z(\omega)$ for $j \in \{0, 1\}$ (pairings $12\mid 34$ and $13\mid 24$), where $Z(\omega) = \sum_{u \in C_1(\omega), v \in C_2(\omega)} b(u, v)$. By Cauchy–Schwarz and $R_0 R_1 \le T(R_0 + R_1)$ (Proposition 5.1), $S_M^2 \le T \sum_{j=0, 1} \sum_{\omega \in \Omega_j} Z(\omega)^2$. Taking square roots, summing against $c_M^{(4)}$ with Cauchy–Schwarz, and applying (2.3) and (2.5) gives (5.1) for distinct marks. Coincidences reduce to distinct marks by attaching four unit-coupling leaves ($\tau = \tanh 1$, cancelling $\tau^8$); general $A_i$ follow by Cauchy–Schwarz; $\mathbb{Z}^3$ follows by taking $\Lambda_n \uparrow \mathbb{Z}^3$. $\square$

---

## 6. Sharpened quantitative cut-and-restore comparison

### 6.1. Bond response and repeated-label cancellation

On a finite simple graph $D = (V_D, E_D)$ with couplings $K \ge 0$, for $e = \{u_0, v_0\} \in E_D$ write $\vec{e} = \{(u_0, v_0), (v_0, u_0)\}$, $M_e := \partial_{K_e} G_D$, and under $\mathbb{P}_D^{ua, 0}$ put $C := C_{ua}$, $H := D[V_D \setminus C]$, $B := G_H$, and $D_C := G_D - B \ge 0$ (zero-extended, with $D_C(z, z) = \mathbf{1}_{z \in C}$).

**Lemma 6.1 (Bond response and repeated-label cancellation).** *For all $a, z, w, b \in V_D$ (arbitrary coincidences):*
$$
M_e(a, z) = \sum_{(u, v) \in \vec{e}} G_D(u, a)\,\mathbb{E}_D^{ua, 0}[B(v, z)] \ge 0, \tag{6.1}
$$
$$
\partial_{K_e} J_D(a, z, w, b) = \sum_{(u, v) \in \vec{e}} G_D(u, a)\,\mathbb{E}_D^{ua, 0}\!\big[J_H(v, z, w, b) + B(v, z) D_C(w, b) + B(v, w) D_C(b, z) + B(v, b) D_C(z, w)\big] \ge 0, \tag{6.2}
$$
$$
\sum_{(u, v) \in \vec{e}} G_D(u, a)\,\mathbb{E}_D^{ua, 0}\!\big[B(v, z) D_C(z, w) + B(v, w)\mathbf{1}_{z \in C}\big] = G_D(a, z)\,M_e(z, w). \tag{6.3}
$$
*Moreover, for any finite subgraph of $\mathbb{Z}^3$ with couplings in $[0, \beta]$ and possibly deleted vertices, $0 \le J_D \le J_\beta$ under zero extension.*

*Proof.* Put $\Phi_D(h') := \langle e^{\sum h'_i \sigma_i}\rangle_D > 0$, $\Phi_H(h') := \langle e^{\sum_{i \in V_H} h'_i \sigma_i}\rangle_H > 0$, and $m_H(v; h') := \partial_{h'_v}\log \Phi_H(h')$ (zero if $v \notin V_H$). For $h' \in [0, \infty)^{V_D}$, adjoin a ghost vertex $\star$ with couplings $h'_i$. Spin-flip symmetry and (2.3) give $\partial_{h'_a}\langle \sigma_{u_0}\sigma_{v_0}\rangle_{D, K, h'} = \sum_{(u, v) \in \vec{e}} [G_{D_\star}(u, a) G_{D_\star}(v, \star) - J_{D_\star}(u, a, v, \star)]$, which counts $(ua, v\star)$ current pairs on $D_\star$ with $C_{ua}$ disjoint from $C_{v\star}$ (hence avoiding $\star$ and $v$). Factoring on $C_{ua} = A$ via (2.6) gives
$$
\partial_{h'_a}\langle \sigma_{u_0}\sigma_{v_0}\rangle_{D, K, h'} = \sum_{(u, v) \in \vec{e}} G_D(u, a)\,\mathbb{E}_D^{ua, 0}\!\left[m_H(v; h')\left(\frac{\Phi_H(h')}{\Phi_D(h')}\right)^2\right], \tag{6.4}
$$
which extends to all $h' \in \mathbb{R}^{V_D}$ by real analyticity. At $h' = 0$, $m_H(v; \cdot)$ is odd with $\partial_{h'_z} m_H(v; 0) = B(v, z)$ and $\partial_{h'_z}\partial_{h'_w}\partial_{h'_b} m_H(v; 0) = -2 J_H(v, z, w, b)$, while $q_H := (\Phi_H/\Phi_D)^2$ is even with $q_H(0) = 1$ and $\partial_{h'_w}\partial_{h'_b} q_H(0) = -2 D_C(w, b)$. Applying $\partial_{h'_z}|_0$ and $-\frac{1}{2}\partial_{h'_z}\partial_{h'_w}\partial_{h'_b}|_0$ to (6.4) yields (6.1) and (6.2). Setting $(a, z, w, b) \mapsto (a, z, z, w)$ in (6.2), using $J(a, z, z, w) = G(a, z) G(z, w)$ and $B(v, z) B(z, w) + B(v, z) D_C(z, w) = B(v, z) G(z, w)$, and cancelling $M_e(a, z) G(z, w)$ via (6.1) yields (6.3). Finally, $0 \le J_D \le J_\beta$ follows from Proposition 2.6. $\square$

### 6.2. Cube cut, disconnection measure, and improved $\xi_r \le O(\delta_*^{1/3})$ bound

Fix $\beta \in [1/6, \beta_c)$ and a dyadic integer $r \ge 128$ with $X_r \le 10^{-5}\chi(\beta)$. Set $X := X_r$, $N := r^3$, $Q := \Lambda_r$, $V := \Lambda_{4r}$, $Y := \mathbf{1}_V$, $Y_5 := \mathbf{1}_{\Lambda_{5r}}$, $C_V := 10^6$, and $\delta_r := J_\beta(Y_5, Y_5, Y_5, Y_5) / (N X)^2 \ge 0$. For $h' \in [1/4, 1/2]$, put $S = S_{h'} := \{x \in \mathbb{Z}^3 : (1 - h')r < |x| < (1 + h')r\}$. Then $|Q| \le 27 N$, $|S| \le 125 N$, $|V| \le 729 N$, and for $x \in V$, $G_\beta(x, Y) \le X_{8r} \le 64 C_{\mathrm{SS}} X \le C_V X$ (since $64 \cdot 7050 = 451{,}200 \le 10^6$).

For any integer $n \ge 5r$, put $D_1 := \Lambda_n$ (coupling $\beta$), $E_{\mathrm{cut}} := \{\{u, v\} \in E(D_1) : u \in Q, v \in D_1 \setminus Q\}$ (both endpoints of every $e \in E_{\mathrm{cut}}$ lie in $S \subset V$ since $r \ge 128$), and let $D_\lambda$ ($\lambda \in [0, 1]$) multiply couplings on $E_{\mathrm{cut}}$ by $\lambda$. Write $G_\lambda := G_{D_\lambda}$ and $\Delta_{\mathrm{cut}} := G_1 - G_0 \ge 0$. Define the nonnegative Borel measure $\nu$ by
$$
\int F\,d\nu := \frac{\beta}{N X}\int_0^1 d\lambda \sum_{e \in E_{\mathrm{cut}}} \sum_{(u, v) \in \vec{e}} \sum_{a, z \in V} G_\lambda(u, a)\,\mathbb{E}_{D_\lambda}^{ua, 0}\!\left[B(v, z)\,\mathbb{E}_H^{vz, 0}[F(\lambda, e, (u, v), a, z, C, C')]\right], \tag{6.5}
$$
where $C = C_{ua}$, $H = D_\lambda[\Lambda_n \setminus C]$, $B = G_H$, $C' = C_{vz}$. By (2.6), $\nu$ is invariant under $(u, a, C) \leftrightarrow (v, z, C')$. Set $\ell_C(w) := D_C(w, Y)/X \in [0, C_V]$, $p_C(w) := B(w, Y)/X \in [0, C_V]$, and
$$
\xi_r := \max_{i \in V} X^{-3} \sum_{l \in V} G_\beta(i, l)\,J_\beta(i, l, Y, Y). \tag{6.6}
$$

**Lemma 6.2 (Properties of $\nu$ and sharpened $\delta_*^{1/3}$ bound on $\xi_r$).** *In the setting above:*
1. *For all $a_0, z_0 \in V$, $\nu(a = a_0, z = z_0) = \Delta_{\mathrm{cut}}(a_0, z_0)/(NX)$, $\nu(z = z_0) \le C_V/N$, and $\nu(1) \le 729 C_V$.*
2. *For every nonnegative kernel $\kappa_0 : V \times V \to [0, \infty)$ and $z_0, w \in V$,*
   $$
   \int \sum_{w' \in V} \kappa_0(z, w')\,\ell_C(w')\,d\nu \le \frac{1}{N X^2}\sum_{z', w' \in V} \kappa_0(z', w')\,J_\beta(Y, Y, z', w'), \tag{6.7}
   $$
   $$
   \int \mathbf{1}_{z = z_0}\,D_C(z_0, w)\,d\nu \le \frac{C_V}{N}\,\Delta_{\mathrm{cut}}(z_0, w). \tag{6.8}
   $$
3. *(Sharpened exponent) If $\delta_r \le \delta_*$ for some $\delta_* \in (0, 2^{-3}]$ with $\delta_*^{1/3} r \ge 2$, then*
   $$
   \xi_r \le 2 \times 10^{34}\,\delta_*^{1/3}. \tag{6.9}
   $$

*Proof.* (1) Integrate (6.1) over $\lambda \in [0, 1]$; sum over $a_0 \in V$ and then $z_0 \in V$. (2) Retain $B(v, z') D_C(w', b)$ in (6.2) and $B(v, z_0) D_C(z_0, w)$ in (6.3), sum over $a$ (and $b$ in (6.7)), integrate over $\lambda \in [0, 1]$, and apply $0 \le J_{D_0}$, $J_{D_1} \le J_\beta$, and $G_\lambda(Y, z_0) \le C_V X$.

(3) Fix $i \in V = \Lambda_{4r}$. Since $V + \tau \subset \Lambda_{5r}$ for every $\tau \in \Lambda_r$ and $|\Lambda_r| > 8 N$, translation invariance and $J_\beta \ge 0$ give $\sum_{l \in V} J_\beta(i, l, Y, Y) \le \frac{1}{8}\delta_r N X^2$. Put $\rho := \delta_*^{1/3} \in (0, 1/2]$, so $\rho r \ge 2$.
- *Near sum ($|l - i| \le \rho r$):* By (2.3), $J_\beta(i, l, Y, Y) \le G_\beta(i, Y) G_\beta(l, Y) \le C_V^2 X^2$, so Corollary 4.4(2) gives a contribution at most $C_V^2 X_{\rho r}/X \le C_V^2 C_{\mathrm{lin}} \rho$.
- *Far sum ($|l - i| > \rho r$):* Put $m := \lfloor \rho r \rfloor + 1$, so $\rho r < m \le r$ and $|l - i| \ge m$. By Lemma 3.1(1) and Corollary 4.4(2),
  $$
  G_\beta(i, l) \le g(m) \le \frac{3}{4}\,\frac{X_m}{m^3} \le \frac{3}{4}\,\frac{C_{\mathrm{lin}}(m/r) X}{m^3} = \frac{3 C_{\mathrm{lin}}}{4 r m^2} X \le \frac{3 C_{\mathrm{lin}}}{4 \rho^2}\,\frac{X}{N}.
  $$
  (Note the $\rho^{-2}$ decay, improving upon $\rho^{-3}$ in `#8203`.) Multiplying by $\frac{1}{8}\delta_r N X^2$ and dividing by $X^3$ gives at most $\frac{3}{32} C_{\mathrm{lin}} \delta_r / \rho^2 \le C_{\mathrm{lin}} \delta_*^{1/3}$.

Adding yields $\xi_r \le (C_V^2 C_{\mathrm{lin}} + C_{\mathrm{lin}})\delta_*^{1/3} \le 2 \times 10^{34}\delta_*^{1/3}$. $\square$

### 6.3. Intact-cube reflection and dyadic-shell endpoint-loss bound

**Lemma 6.3 (Intact-cube reflection bound).** *For $\beta \in [1/6, \beta_c)$, $z \in \mathbb{Z}^3$, integer $m \ge 1$, and $|w - z| \le m/2$,*
$$
0 \le G_\beta(z, w) - G_{z + \Lambda_m}(z, w) \le 48000\,\frac{X_m}{m^3}. \tag{6.10}
$$

*Proof.* Set $z = 0$. Whenever a box $R_{\mathrm{new}} = R_- \sqcup P \sqcup \vartheta(R_-)$ is formed by reflecting $R_-$ across a hyperplane $P$, conditioning on $\sigma_P$ makes spins on $R_-$ and $\vartheta(R_-)$ independent with signed boundary field on $R_-$, so `[DSS23, Cor. 1.3]` and reflection symmetry give $G_{R_{\mathrm{new}}}(0, w) - G_{R_-}(0, w) \le G_\beta(\vartheta w) \le g(|\vartheta w|)$. Doubling intervals $I_j = [-a_j, b_j]$ from $I_0 = [-m, m]$ alternately in $+$/$-$ directions ($L_j + 1 = 2^j(2m + 2)$, reflection distances $d_0 = d_1 = m + 1$, $d_j \ge (m+1) + 2^{j-1}(m+1)$ for $j \ge 2$) and enlarging coordinates $1, 2, 3$ in turn gives, by Lemma 3.1(1) and Proposition 3.5(2) ($C_{\mathrm{SS}} = 7050$),
$$
G_\beta(0, w) - G_{\Lambda_m}(0, w) \le 3\left(\frac{3}{4} + \frac{3}{4} + \frac{3}{4}\cdot 7050\sum_{j=2}^\infty 2^{-j}\right)\frac{X_m}{m^3} < 48000\,\frac{X_m}{m^3}. \quad \square
$$

**Proposition 6.4 (Dyadic-shell endpoint-loss bound; improves $\Omega_*^5 \to \Omega_*^3$).** *Put $\Omega_r := \int \mathbf{1}_{z \in S}\ell_C(z)\,d\nu$. Let $\kappa \in (0, 1/8]$ and $\sigma_0 \in (0, 10^{-11}]$, and set $J := \lceil \log_2(\frac{1}{2\kappa})\rceil$. Assume $\kappa r \ge 8 \times 10^{11}$ and $\sigma_0 r \ge 8(1 + J)^2$. Then*
$$
\Omega_r \le 100 C_V^2 \kappa + 1.2 \times 10^{13} C_V^2 \sigma_0 + 4 \times 10^{12} C_V^{3/2}\!\left(10^{22}\kappa^{-3/2} + 8000\,\sigma_0^{-2}\right)\sqrt{\xi_r}. \tag{6.11}
$$

*Proof.* Set $S_\kappa := \{z \in S : ||z| - r| > \kappa r\}$. Putting $m_0 := \lfloor \kappa r \rfloor$, we have $2 m_0 + 1 < 3\kappa r$ and $|S \setminus S_\kappa| \le (2r + 2m_0 + 1)^3 - (2r - 2m_0 - 1)^3 \le (72 + 54\kappa^2)\kappa N < 100 \kappa N$. By Lemma 6.2(1) and $\ell_C \le C_V$, $\int \mathbf{1}_{z \in S \setminus S_\kappa}\ell_C(z)\,d\nu \le 100 C_V^2 \kappa$.

Since $h' \le 1/2$, every $z \in S_\kappa$ satisfies $\kappa r < ||z| - r| < r/2$. Because $2^{J-1}\kappa < 1/2 \le 2^J \kappa < 1$, the dyadic shells
$$
S_j := \{z \in S : 2^{j-1}\kappa r < ||z| - r| \le 2^j \kappa r\} \qquad (1 \le j \le J)
$$
partition $S_\kappa$. Put $p_j := 2^j \kappa \in (0, 1)$ and $m_j := \lfloor \frac{1}{2} p_j r \rfloor$. Since $p_j r > \kappa r \ge 8$, we have $\frac{1}{4} p_j r < m_j < \frac{1}{2} r$. For every $z \in S_j$, $|z| + m_j < 2r < 4r$ (so $z + \Lambda_{m_j} \subset V$) and $z + \Lambda_{m_j}$ avoids all edges of $E_{\mathrm{cut}}$. Moreover $|S_j| \le 250 p_j N$ for every $1 \le j \le J$: if $p_j < 1/2$, then putting $a_j = \lfloor p_j r \rfloor$ gives $|S_j| \le (72 + 54/4) p_j N < 100 p_j N$; if $p_j \ge 1/2$, then $|S_j| \le |S| \le 125 N \le 250 p_j N$.

*Localized product-loss bound on $S_j$:* On $(\lambda, e, (u, v), a, C)$ with $B(v, Y) > 0$, let $\mathbb{E}_*$ average over $z \in V$ with probability $B(v, z)/B(v, Y)$ and $C' \sim \mathbb{P}_H^{vz, 0}$. Define the shell-localized variable $Z_j := X^{-1}\sum_{w \in C' \cap S_j} \ell_C(w)$. By (2.2), $\mathbb{E}_*[Z_j] = \mathbb{E}_*[\mathbf{1}_{z \in S_j}\ell_C(z) p_C(z)]$. By (2.5) (dropping the subtracted squared loss), $\ell_C \le C_V$, $B(y, Y)/X \le C_V$, and $B(w, y) \le G_\beta(w, y)$,
$$
\mathbb{E}_*[Z_j^2] \le \frac{2}{X^2 B(v, Y)}\sum_{w, y \in S_j} B(v, w)\ell_C(w) B(w, y)\ell_C(y) B(y, Y) \le 2 C_V^2\,\mathbb{E}_*\!\left[\mathbf{1}_{z \in S_j}\sum_{y \in S_j}\frac{G_\beta(z, y)}{X}\ell_C(y)\right].
$$
Integrating against $\nu$ and applying (6.7) with $\kappa_0(z', y) = \mathbf{1}_{z', y \in S_j} G_\beta(z', y)/X$ yields $\int Z_j^2\,d\nu \le 2 C_V^2 (|S_j|/N)\xi_r \le 500 C_V^2 p_j \xi_r$. By Cauchy–Schwarz and $\nu(1) \le 729 C_V$, since $\sqrt{729 \cdot 500} \le 604$,
$$
\int \mathbf{1}_{z \in S_j}\ell_C(z) p_C(z)\,d\nu = \int Z_j\,d\nu \le 604 C_V^{3/2} p_j^{1/2}\sqrt{\xi_r}. \tag{6.12}
$$

*Per-shell smoothing scale:* Set $\sigma_j := \min\!\big(10^{-11},\, \frac{\sigma_0}{p_j (1 + J - j)^2}\big)$ and $s_j := \lfloor \sigma_j m_j \rfloor$, $\tilde{\sigma}_j := s_j / m_j$. Our assumptions guarantee $\sigma_j m_j \ge 2$ (if $\sigma_j = 10^{-11}$, $\sigma_j m_j > \frac{1}{4}10^{-11}\kappa r \ge 2$; otherwise $\sigma_j m_j > \frac{\sigma_0 r}{4(1+J)^2} \ge 2$), so $\tilde{\sigma}_j \in (\sigma_j/2, \sigma_j] \subset (0, 10^{-11}]$ and $s_j < m_j/2$. For $z \in S_j$ and $w \in z + \Lambda_{s_j}$, Lemma 6.3 gives $\Delta_{\mathrm{cut}}(z, w) \le 48000 X_{m_j}/m_j^3$, so $\sum_{w \in z + \Lambda_{s_j}} \Delta_{\mathrm{cut}}(z, w) \le 27 \cdot 48000 \tilde{\sigma}_j^3 X_{m_j}$. Since $X_{s_j} \ge \frac{1}{C_{\mathrm{SS}}}\tilde{\sigma}_j^2 X_{m_j}$ (Prop. 3.5(2)) and $1296000 \cdot 10^{-11} < \frac{1}{2 C_{\mathrm{SS}}}$ (verified in `src/verify_all.py`),
$$
\sum_{w \in z + \Lambda_{s_j}} G_\lambda(z, w) \ge \frac{\tilde{\sigma}_j^2}{2 C_{\mathrm{SS}}} X_{m_j}.
$$
Writing $G_\lambda = B + D_C$, multiplying by $\mathbf{1}_{z \in S_j}\ell_C(z)/X$, integrating against $\nu$, using (6.12), (6.8), and $|S_j| \le 250 p_j N$, and dividing by $\frac{\tilde{\sigma}_j^2 X_{m_j}}{2 C_{\mathrm{SS}} X}$ (with $X_{m_j}/X \ge \frac{p_j^2}{16 C_{\mathrm{SS}}}$ and $\tilde{\sigma}_j > \sigma_j/2$) gives
$$
\int \mathbf{1}_{z \in S_j}\ell_C(z)\,d\nu \le 2 C_{\mathrm{SS}} \cdot 250 \cdot 27 \cdot 48000\,C_V^2 p_j \sigma_j + 64(2 C_{\mathrm{SS}}) C_{\mathrm{SS}} \cdot 604\,C_V^{3/2} \sigma_j^{-2} p_j^{-3/2}\sqrt{\xi_r}.
$$
The numerical prefactors are $< 6 \times 10^{12}$ and $< 4 \times 10^{12}$, respectively (checked in `src/verify_all.py`). For the first sum, $p_j \sigma_j \le \sigma_0 / (1 + J - j)^2$ and $\sum_{m=1}^\infty m^{-2} < 2$, yielding $\le 1.2 \times 10^{13} C_V^2 \sigma_0$. For the second sum: indices with $\sigma_j = 10^{-11}$ contribute $\le 10^{22}\kappa^{-3/2}\sum_{j=1}^\infty 2^{-3j/2} < 10^{22}\kappa^{-3/2}$; indices with $\sigma_j = \frac{\sigma_0}{p_j(1+J-j)^2}$ satisfy $\sigma_j^{-2} p_j^{-3/2} = \sigma_0^{-2} p_j^{1/2}(1+J-j)^4 < \sigma_0^{-2}(1+m)^4 2^{-m/2}$ ($m = J - j \ge 0$, since $p_j = p_J 2^{-m} < 2^{-m}$), and using $2^{-1/2} < 71/100$ gives $\sum_{m=0}^\infty (1+m)^4 2^{-m/2} < \frac{1+11x+11x^2+x^3}{(1-x)^5}\big|_{x=71/100} < 8000$ (exact rational check). Adding all terms proves (6.11). $\square$

### 6.4. Operator-norm resolvent bounds and $t^5$-erasure approximation

Let $D = (V_D, E_D)$ be obtained from a finite subgraph of $\mathbb{Z}^3$ by taking couplings in $[0, \beta]$ and deleting vertices. Write $B$ for the $V \times V$ compression of $G_D$ (zero-extended), $L_0 := B / X$, $Q_t := P_t^D / X = (I_V + t L_0 E)^{-1} L_0$, and $B_U$ for the compression of $G_{D[U]}$ ($U \subset V_D$).

**Lemma 6.5 (Static and single-jump erasure identities).** *For $U \subset V_D$ and $A \subset S$, let $\mathcal{C}(A)$ be the union of components of $n_1 + n_2 \sim \mathbb{P}_{D[U]}^{0, 0}$ meeting $A \cap U$. Then $\mathbb{E}_{D[U]}^{0,0}[B_{U\setminus\mathcal{C}(A)}(v, z)] = B_U(v, z)\mathbb{P}_{D[U]}^{vz,0}(C_{vz} \cap A = \emptyset)$ for all $v, z \in V$. For $l \in S$, writing $\Delta_l B_U := B_U - B_{U \setminus \mathcal{C}(\{l\})} \ge 0$, we have for all $i, j \in V$:*
$$
\mathbb{E}_{D[U]}^{0, 0}[(\Delta_l B_U)(i, j)] = B_U(i, l) B_U(l, j),
\qquad
\mathbb{E}_{D[U]}^{0, 0}[((\Delta_l B_U) Y)_i^2] \le B_U(i, l) J_{D[U]}(i, l, Y, Y). \tag{6.13}
$$

*Proof.* Factor on $W = \mathcal{C}(A)$ as in (2.6) for the first identity; apply (2.2) for the first part of (6.13). For the second, sum (2.4)–(2.5) over $a, b \in V \cap U$, equate with $(B_U Y)_i^2 - \mathbb{E}_l[(B^{(l)} Y)_i^2]$ (using (2.2) on $U \setminus \mathcal{C}(\{l\})$), and bound $d^2 \le B_U(i, l) d$. $\square$

**Proposition 6.6 (Sharpened resolvent bounds and $t^5$-erasure).** *In the setting of Section 6.2, let $t \ge 1$, put $K_t := 10^{42} t^2$ and $\rho_1 := (4 C_{\mathrm{lin}} t)^{-1}$, and assume $\rho_1 r \ge 2$. Then:*
1. *$\|E Q_t\|_{2 \to 2} \le \frac{\sqrt{C_V}}{2\sqrt{t}}$, $\|E Q_t E\|_{2 \to 2} \le \frac{1}{t}$, $1 + t\|E Q_t\|_{\infty\to\infty} \le K_t$, and $1 + t\|Q_t E\|_{\infty\to\infty} \le K_t$.*
2. *For any $\eta_Q \in (0, 1]$, put $\rho_2 := \eta_Q / (C_{\mathrm{lin}} K_t)$. If $\rho_2 r \ge 2$, there exists an entrywise nonnegative $V \times V$ matrix $R_t$ with $\|R_t\|_{\infty\to\infty} \le \eta_Q$ such that for all $i \in S$ and $l \in V$,*
   $$
   |Q_t(i, l)| \le R_t(i, l) + \frac{C_{\mathrm{lin}}^3 K_t^4}{\eta_Q^3 N}. \tag{6.14}
   $$
3. *For every $f \in \mathbb{R}^V$ with $|f| \le Y$ entrywise and every $v \in V$,*
   $$
   \left|\sum_{z \in V} B(v, z) f_z\,\mathbb{E}_D^{vz, 0}\!\left[e^{-t|C_{vz} \cap S|/X}\right] - (P_t^D f)_v\right| \le 10^{78} t^5\sqrt{\xi_r}\,B(v, Y). \tag{6.15}
   $$

*Proof.* (1) Since $L_0 = B/X \succeq 0$ is real symmetric with $\|L_0\|_{2\to 2} \le \|L_0\|_{\infty\to\infty} \le C_V$, let $L_0^{1/2}$ be its PSD square root and put $M := E L_0^{1/2}$ (so $M M^* = E L_0 E$, $\|M\|_{2\to 2} \le \sqrt{C_V}$). From $(I_V + t L_0 E) Q_t = L_0$, applying $E$ yields $(I_S + t M M^*)(E Q_t) = M L_0^{1/2}$. Using $(I_S + t M M^*)^{-1} M = M (I_V + t M^* M)^{-1}$ and $\sup_{\mu \ge 0} \frac{\sqrt{\mu}}{1 + t\mu} \le \frac{1}{2\sqrt{t}}$ gives $\|E Q_t\|_{2\to 2} \le \frac{\sqrt{C_V}}{2\sqrt{t}}$. Similarly $E Q_t E = (I_S + t L_{0, SS})^{-1} L_{0, SS}$ yields $\|E Q_t E\|_{2\to 2} \le \sup_{\mu \ge 0} \frac{\mu}{1 + t\mu} \le \frac{1}{t}$.

For any $\rho \in (0, 1/2]$ with $\rho r \ge 2$, split $L_0 = L_n + L_f$ with $L_n(i, j) = L_0(i, j)\mathbf{1}_{|i-j|\le \rho r}$. Then $\|L_n\|_{\infty\to\infty} \le X_{\rho r}/X \le C_{\mathrm{lin}} \rho$. For $|j - i| = m \in (\rho r, r]$, Lemma 3.1(1) and Corollary 4.4(2) give $L_0(i, j) \le \frac{3 C_{\mathrm{lin}}}{4 r m^2}$, and the shell $\{|j - i| = m\}$ has size $24 m^2 + 2 \le 26 m^2$; since $\sum_{m = \lfloor \rho r \rfloor + 1}^\infty m^{-2} \le \lfloor \rho r \rfloor^{-1} \le \frac{2}{\rho r}$, the near-far sum in $\|(L_f E)_{i,\cdot}\|_2^2$ is at most $\frac{26 \cdot 9 C_{\mathrm{lin}}^2}{8 \rho N}$. Sites with $|j - i| > r$ (at most $|S| \le 125 N$) have $L_0(i, j) \le \frac{3}{4 N}$, adding at most $\frac{125 \cdot 9}{16 N} \le \frac{125 \cdot 9}{32 \cdot 100}\frac{C_{\mathrm{lin}}^2}{\rho N}$ (since $\rho \le 1/2$, $C_{\mathrm{lin}} > 10$). As $\frac{26\cdot 9}{8} + \frac{125\cdot 9}{3200} < 36$,
$$
\|(L_f E)_{i, \cdot}\|_2 \le \frac{6 C_{\mathrm{lin}}}{\rho^{1/2}\sqrt{N}} \qquad (i \in V). \tag{6.16}
$$
Apply (6.16) at $\rho = \rho_1 = (4 C_{\mathrm{lin}} t)^{-1}$ (so $t\|L_n\|_{\infty\to\infty} \le 1/4$ and $\rho_1^{-1/2} = 2 C_{\mathrm{lin}}^{1/2} t^{1/2}$) to $Q_t = L_0 - t L_n E Q_t - t L_f E Q_t$:
- Restricting $i \in S$ and using $\sqrt{|V|} \le 27\sqrt{N}$ gives $\|(L_f E Q_t)_{i,\cdot}\|_1 \le 27\sqrt{N}\cdot\frac{\sqrt{C_V}}{2\sqrt{t}}\cdot\frac{6 C_{\mathrm{lin}}}{\rho_1^{1/2}\sqrt{N}}$, so $\|E Q_t\|_{\infty\to\infty} \le C_V + \frac{1}{4}\|E Q_t\|_{\infty\to\infty} + 162\sqrt{C_V} C_{\mathrm{lin}}^{3/2} t$, giving $\|E Q_t\|_{\infty\to\infty} \le 218 C_V C_{\mathrm{lin}}^{3/2} t$ and $1 + t\|E Q_t\|_{\infty\to\infty} \le 219 C_V C_{\mathrm{lin}}^{3/2} t^2 \le 10^{42} t^2 = K_t$.
- Multiplying by $E$ on the right and using $\sqrt{|S|} < 12\sqrt{N}$ and $\|E Q_t E\|_{2\to 2} \le 1/t$ gives $\|E Q_t E\|_{\infty\to\infty} \le \frac{4}{3}(C_V + 144 C_{\mathrm{lin}}^{3/2} t^{1/2}) \le 194 C_V C_{\mathrm{lin}}^{3/2} t^{1/2}$, and then for arbitrary $i \in V$, $\|Q_t E\|_{\infty\to\infty} \le C_V + \frac{1}{4}\|E Q_t E\|_{\infty\to\infty} + 144 C_{\mathrm{lin}}^{3/2} t^{1/2} \le 194 C_V C_{\mathrm{lin}}^{3/2} t^{1/2}$, so $1 + t\|Q_t E\|_{\infty\to\infty} \le K_t$.

(2) Split $L_0 = L_n + L_f$ at $\rho_2 = \eta_Q / (C_{\mathrm{lin}} K_t)$ and set $R_t := L_n + t L_n E |Q_t| \ge 0$. For $i \in S$, $\|R_t\|_{\infty\to\infty} \le \|L_n\|_{\infty\to\infty}(1 + t\|E Q_t\|_{\infty\to\infty}) \le C_{\mathrm{lin}}\rho_2 K_t = \eta_Q$. By symmetry of $Q_t$ and $L_f(i, j) \le \frac{3}{4\rho_2^3 N}$, $L_f(i, l) + t\sum_{j \in S} L_f(i, j)|Q_t(l, j)| \le \frac{3}{4\rho_2^3 N}(1 + t\|Q_t E\|_{\infty\to\infty}) \le \frac{3 K_t}{4\rho_2^3 N} < \frac{C_{\mathrm{lin}}^3 K_t^4}{\eta_Q^3 N}$.

(3) Attach rate-$1/X$ Poisson clocks to $l \in S$ independent of $(n_1, n_2) \sim \mathbb{P}_D^{0, 0}$; let $A_s \subset S$ be the sites ringing in $[0, s]$, $U_s := V_D \setminus \mathcal{C}(A_s)$, and $L_s := B_{U_s}/X$. Then $(U_s)$ is a finite-state CTMC with generator $(\mathcal{L}\Phi)(U) = X^{-1}\sum_{l \in S} \mathbb{E}_{D[U]}^{0,0}[\Phi(U\setminus\mathcal{C}(\{l\})) - \Phi(U)]$ and $\mathbb{E}[(B_t f)_v]$ equals the first term in (6.15). Set $b_s := f - (t - s) E Q_t f$ and $e_s(U) := L_U b_s - Q_t f$, so $e_0 = 0$, $b_t = f$, and $\|b_s\|_\infty \le 1 + t\|E Q_t\|_{\infty\to\infty} \le K_t$. By (6.13), $\partial_s e_s(U) + (\mathcal{L} e_s)(U) = -L_U E e_s(U)$ and $X^{-1}\sum_{l \in S} \mathbb{E}_{D[U]}^{0,0}[(\delta_l e_s(U))_i^2] \le K_t^2 \xi_r$. Hence $\frac{d}{ds}\mathbb{E}[e_s(i)^2] \le -2\mathbb{E}[e_s(i)(L_s E e_s)(i)] + K_t^2 \xi_r$. Summing over $i \in S$ and using $L_s \succeq 0$ gives $\mathbb{E}[\|E e_s\|_2^2] \le t |S| K_t^2 \xi_r$.

Put $\alpha := \max_{0 \le s \le t} \max_{i \in S}(\mathbb{E}[e_s(i)^2])^{1/2}$. Splitting $L_s = L_{s, n} + L_{s, f}$ at $\rho_1 r$ and using (6.16) gives $\mathbb{E}[|e_s(i)||(L_{s,n} E e_s)(i)|] \le \frac{\alpha^2}{4t}$ and
$$
\mathbb{E}[|e_s(i)||(L_{s,f} E e_s)(i)|] \le \frac{6 C_{\mathrm{lin}}}{\rho_1^{1/2}\sqrt{N}}\,\alpha\sqrt{t \cdot 125 N}\,K_t\sqrt{\xi_r} \le 136 C_{\mathrm{lin}}^{3/2} t K_t\sqrt{\xi_r}\,\alpha.
$$
Integrating $\frac{d}{ds}\mathbb{E}[e_s(i)^2]$ from $0$ to $s_0 \in [0, t]$ yields $\alpha^2 \le \frac{1}{2}\alpha^2 + 272 C_{\mathrm{lin}}^{3/2} t^2 K_t\sqrt{\xi_r}\,\alpha + t K_t^2 \xi_r$, whence (via $y^2 \le b_0 y + c_0 \implies y \le b_0 + \sqrt{c_0}$) $\alpha \le 546 C_{\mathrm{lin}}^{3/2} t^2 K_t\sqrt{\xi_r}$. Thus $t\alpha \le 546 \cdot 10^{33} \cdot 10^{42} t^5\sqrt{\xi_r} \le 10^{78} t^5\sqrt{\xi_r}$. Integrating $\frac{d}{ds}\mathbb{E}[e_s(v)] = -\mathbb{E}[(L_s E e_s)(v)]$ from $0$ to $t$ yields (6.15). $\square$

### 6.5. Quantitative noisy-prediction comparison across the cut

**Proposition 6.7 (Quantitative cut-and-restore bound).** *Let $t \ge 1$, $\eta_Q \in (0, 1]$, $K_t = 10^{42} t^2$, $\rho_1 = (4 C_{\mathrm{lin}} t)^{-1}$, $\rho_2 = \eta_Q / (C_{\mathrm{lin}} K_t)$, and assume $\rho_1 r \ge 2$, $\rho_2 r \ge 2$. For every $f \in \mathbb{R}^V$ with $0 \le f \le Y$, every $n \ge 5r$, and every $h' \in [1/4, 1/2]$,*
$$
\frac{P_t^{D_0}(f, f) - P_t^{D_1}(f, f)}{N X} \le \mathcal{E}_{10} := 2 t K_t^2 \Omega_r + 2 \cdot 729 C_V^2 t^2 K_t^2 \eta_Q + \frac{2 C_{\mathrm{lin}}^3 t^2 K_t^6}{\eta_Q^3}\delta_r + 2 \cdot 729 C_V \cdot 10^{78} K_t t^5\sqrt{\xi_r}. \tag{6.17}
$$

*Proof.* At each $\lambda \in [0, 1]$, put $W_t := f - t E Q_t f$ and $r_a(C) := f_a e^{-t|C \cap S|/X}$. By (4.1) (Lemma 4.1(2)), (6.1), and (6.5), $(P_t^{D_1}(f, f) - P_t^{D_0}(f, f))/(NX) = \int (W_t)_a (W_t)_z\,d\nu$. By symmetry of $\nu$, $\int [(W_t)_a(W_t)_z - r_a(C) r_z(C')]\,d\nu = \int [(W_t)_a + r_a(C)][(W_t)_z - r_z(C')]\,d\nu$, with $|(W_t)_a + r_a(C)| \le K_t + 1 \le 2 K_t$ by Proposition 6.6(1). Writing $W_t^H := f - t E Q_t^H f$, the resolvent identity $P_t - P_t^H = (I_V - \frac{t}{X} P_t^H E) D_C (I_V - \frac{t}{X} E P_t)$ gives $|(W_t - W_t^H)_z| \le t K_t\mathbf{1}_{z \in S}\ell_C(z) + t^2 K_t\sum_{w \in V} |Q_t^H(z, w)|\ell_C(w)$ for $z \in V$ (note $Q_t^H(z, w)$ is needed only for $z \in S$ since $W_t - W_t^H = -t E(I_V - t Q_t^H E)(D_C/X) W_t$). Applying Proposition 6.6(2) and (6.7) bounds the $W_t - W_t^H$ part by the first three terms of $\mathcal{E}_{10}$. Applying Proposition 6.6(3) to $H$ (noting $\sum_{z \in V} B(v, z)(W_t^H)_z = (P_t^H f)_v$) and using $\nu(1) \le 729 C_V$ bounds the $W_t^H - r_z$ part by the fourth term. Since $f \ge 0$ implies $\int r_a r_z\,d\nu \ge 0$, (6.17) follows. $\square$

---

## 7. Quantitative locality, slow-growth lemma, and proof of Theorem 1.2

### 7.1. One-dimensional Stieltjes reciprocal and tail bound

**Lemma 7.1 (Stieltjes reciprocal).** *Let $\beta \in (0, \beta_c)$ and $m_0 > 0$ be as in Lemma 3.3. For every $p_\perp \in [-\pi, \pi]^2$, there exist $A(p_\perp) > 0$, $B(p_\perp) \ge 0$, and a nonnegative Borel measure $\gamma_{p_\perp}$ on $[m_0, \infty)$ with $\int \tau^{-1}\,d\gamma_{p_\perp}(\tau) < \infty$ such that*
$$
\frac{1}{\widehat{G}_\beta(k_1, p_\perp)} = A(p_\perp) + B(p_\perp) E_1(k_1) + \int_{[m_0, \infty)} \frac{E_1(k_1)}{E_1(k_1) + \tau}\,d\gamma_{p_\perp}(\tau) \qquad (k_1 \in [-\pi, \pi]). \tag{7.1}
$$
*Moreover, for every $|n| \ge 2$,*
$$
c_n(p_\perp) := \int_{-\pi}^\pi \frac{e^{ink_1}}{\widehat{G}_\beta(k_1, p_\perp)}\,\frac{dk_1}{2\pi} = -\int_{[m_0, \infty)} K_\tau(n)\,d\gamma_{p_\perp}(\tau) \le 0, \qquad K_\tau(n) := \sqrt{\frac{\tau}{\tau + 4}}\,\lambda_\tau^{|n|}, \tag{7.2}
$$
*where $\lambda_\tau := \frac{2}{2 + \tau + \sqrt{\tau(\tau+4)}} = e^{-a_\tau} \in (0, 1)$ and $2\sinh(a_\tau/2) = \sqrt{\tau}$.*

*Proof.* Discretize $\tilde{\rho} = c_0\delta_0 + m^{-1}\rho_{p_\perp}$ on $[0, 1/m_0]$ into $F_{N_1}(z) = c_{0, N_1} + \sum_{r=1}^k \frac{w_r}{z + m_r}$ ($c_{0, N_1} > 0$, $m_0 \le m_1 < \cdots < m_k$). By the intermediate value theorem, the numerator of $F_{N_1}$ has $k$ simple interlacing roots $-\tau_k < -m_k < \cdots < -\tau_1 < -m_1 \le -m_0$, giving partial fractions $1/F_{N_1}(s) = 1/F_{N_1}(0) + \sum_{r=1}^k \frac{\alpha_r}{\tau_r}\frac{s}{s + \tau_r}$ ($\alpha_r = -1/F'_{N_1}(-\tau_r) > 0$). Passing $N_1 \to \infty$ via Helly's theorem on $[0, 1/m_0]$ yields (7.1). For $|n| \ge 2$, $A + B E_1$ integrates to $0$ and $\int_{-\pi}^\pi \frac{\tau}{E_1(k_1)+\tau} e^{ink_1}\frac{dk_1}{2\pi} = \sqrt{\frac{\tau}{\tau+4}}\lambda_\tau^{|n|}$, proving (7.2). $\square$

**Lemma 7.2 (Explicit 1D tail bound for $G_\beta^{-1}$).** *Let $\beta \in [1/6, \beta_c)$, integer $r \ge 128$ with $X := X_r \ge 660$, real $T \ge 4$, and $\phi : \mathbb{Z} \to \mathbb{C}$ with $\operatorname{supp}\phi \subset [-r/2, r/2]$ and $\|\phi\|_1 \le 2$. For any $p_\perp = (q_2/r, q_3/r) \in [-\pi, \pi]^2$, setting $h(n) := \int_{-\pi}^\pi \frac{\widehat{\phi}(k_1)}{\widehat{G}_\beta(k_1, p_\perp)} e^{ink_1}\frac{dk_1}{2\pi}$,*
$$
\left(\sum_{|n| > Tr} |h(n)|^2\right)^{1/2} \le \frac{13000}{T^{1/2} r^{1/2} X}\,(1 + q_2^2)(1 + q_3^2). \tag{7.3}
$$

*Proof.* Put $m_* := \lfloor \frac{7}{8} Tr \rfloor + 1 > \frac{7}{8} Tr \ge 448$ and $S(\tau) := (2\sum_{m=m_*}^\infty K_\tau(m)^2)^{1/2}$. By Minkowski and (7.2), $(\sum_{|n|>Tr} |h(n)|^2)^{1/2} \le 2\int S(\tau)\,d\gamma_{p_\perp}(\tau)$. With $s_0 := E_1(1/r) > \frac{1}{2r^2}$ (since $\sin(1/(2r)) \ge \frac{23}{48 r}$), we have $(s_0 + \tau)/s_0 \le 1 + 2r^2\tau$, and $(1 + 2r^2\tau) S(\tau) \le 13(Tr)^{-1/2}$ for all $\tau > 0$: for $0 < \tau \le 4$, $S(\tau) \le \frac{1}{2}\tau^{1/4}\lambda_\tau^{m_*-1/2}$ and $y := \sqrt{\tau} Tr/4$ gives $(1 + 2y^2) y^{1/2} e^{-y}(Tr)^{-1/2} \le 13(Tr)^{-1/2}$; for $\tau > 4$, $S(\tau) < 2\tau^{-m_*}$ gives $6r^2 2^{-2(m_*-1)}(Tr)^{1/2} < 1 < 13$. Evaluating (7.1) at $k_1 = 1/r$ and applying Proposition 3.5(4) ($u_r(1, q_2, q_3) \le 2 C_3(1+q_2^2)(1+q_3^2) = 440(1+q_2^2)(1+q_3^2)$) gives (7.3) since $2 \cdot 13 \cdot 440 = 11440 < 13000$. $\square$

### 7.2. Test functions, exterior-box tail, and improved $a_+ = 10^{36} L$ bound

Fix $\beta \in [1/6, \beta_c)$ and dyadic $r \ge 128$ with $X := X_r \ge 660$; put $N := r^3$, $m := r/32 \ge 4$, $U_a(n) := (2a+1)^{-1}\mathbf{1}_{|n|\le a}$, $\psi := U_m^{*5}$, $b_1 := \psi$, $d_1 := \psi(\cdot - 2r)$, $b_2 := \psi(\cdot + 4m) - \psi(\cdot - 4m)$, $b := b_1 \otimes b_2 \otimes b_2$, $d := d_1 \otimes b_2 \otimes b_2$, $v_b := G_\beta^{-1} b$, and $v_d := G_\beta^{-1} d$. For integer $L \ge 4$, put $B_L := ([-Lr, Lr]^2 \times [-L^4 r, L^4 r]) \cap \mathbb{Z}^3$ and $B_{L, k} := ([-Lr, Lr]^2 \times [-2^{k+1} L^4 r, 2^{k+1} L^4 r]) \cap \mathbb{Z}^3$.

**Lemma 7.3 (Test functions, $r_b$ tail, and sharpened $O(L)$ bound on $\|f_+^{\mathrm{in}}\|_{G_{D_0}}^2$).** *Put $C_{v, \infty} := 10^{17}$, $C_{v, \nabla} := 10^{19}$, $C_{v, 2}^2 := 2 \times 10^{29}$, $C_{v, G} := 10^9$, and $C_{rb} := 10^{17}$.*
1. *$b_1, d_1 \ge 0$, $\|b_1\|_1 = \|d_1\|_1 = 1$, $\|b_2\|_1 \le 2$, $\operatorname{supp} b \subset \{|x| < r/2\}$, $\operatorname{supp} d \subset \{x_1 \ge \frac{7}{4} r\}$, and $y - x \in [\frac{3}{2} r, \frac{5}{2} r]$ for all $x \in \operatorname{supp} b_1$, $y \in \operatorname{supp} d_1$.*
2. *$|\widehat{\psi}(q/r)| \le \min(1, (51/|q|)^5)$, $|\widehat{b}_2(q/r)|^2 w_r(0, q, 0) \le 1000|\widehat{\psi}(q/r)|^2$ on $[-\pi r, \pi r]$, and $|\widehat{b}_2(q/r)| \ge |q|/5$ on $[-1, 1]$.*
3. *$\|v_b\|_\infty \le \frac{C_{v, \infty}}{NX}$, $\max_j \|v_b(\cdot+e_j) - v_b\|_\infty \le \frac{C_{v, \nabla}}{rNX}$, $\|v_b\|_2^2 \le \frac{C_{v, 2}^2}{NX^2}$, and $\|v_d\|_G = \|v_b\|_G \le \frac{C_{v, G}}{\sqrt{NX}}$.*
4. *For every integer $L \ge 4$, $r_b := v_b\mathbf{1}_{\mathbb{Z}^3 \setminus B_L}$ satisfies $\|r_b\|_G \le \frac{C_{rb}}{\sqrt{LNX}}$. Moreover, for any subgraph $D_0$ of $\mathbb{Z}^3$ (with couplings in $[0, \beta]$) and any $h' \in [1/4, 1/2]$, $f_+^{\mathrm{in}} := v_b\mathbf{1}_{B_L \setminus \{|x| < (1+h')r\}}$ satisfies*
   $$
   G_{D_0}(f_+^{\mathrm{in}}, f_+^{\mathrm{in}}) \le \frac{10^{36} L}{N X}. \tag{7.4}
   $$

*Proof.* (1)–(3) Follow exactly as in `#8203, Lemma 7.3`, using Proposition 3.5(4)–(5) ($C_3 = 220$, $C_A = 235$, $590/16 < 1000$, $4 \cdot 235 = 940 < 1000$, $16\pi < 51$) and the exact integral bounds $I_0 < 4\times 10^4$, $I_1 < 3\times 10^6$, $I_2 < 5\times 10^7$ (all checked in `src/verify_all.py`).

(4) Decomposing $r_b = r_1 + r_2 + r_3$ into $\{|x_1| > Lr\}$, $\{|x_1| \le Lr, |x_2| > Lr\}$, and $\{|x_1|, |x_2| \le Lr, |x_3| > L^4 r\}$ (splitting $r_3$ into $2^k L^4 r < |x_3| \le 2^{k+1} L^4 r$, where $B_{L, k}$ has row sum $\le 7\times 10^5(k+1) L^3 X$ since $C_{\mathrm{SS}} = 7050 < 8000$) and applying Lemma 7.2 gives $\|r_b\|_G \le \frac{(64 + 32 + 16\cdot 1700)\cdot 13000 I_2}{\sqrt{LNX}} < \frac{C_{rb}}{\sqrt{LNX}}$.

For (7.4), since $0 \le G_{D_0} \le G_\beta$ entrywise and $G_{D_0} \succeq 0$ defines a seminorm $\|\cdot\|_{G_{D_0}}$, note $B_L \setminus \{|x| < (1+h')r\} \subset B_L \setminus \Lambda_r$. Put $K_1 := \lceil \log_2 L \rceil$ and $K_3 := \lceil 3\log_2 L \rceil$, and cover $B_L \setminus \Lambda_r$ by:
- $V_0 := \Lambda_{4r} \setminus \Lambda_r$ (row sum $\le C_V X$, $\|v_b\mathbf{1}_{V_0}\|_2^2 \le C_{v, 2}^2/(NX^2)$, so $\|v_b\mathbf{1}_{V_0}\|_{G_{D_0}} \le \sqrt{C_V} C_{v, 2}/\sqrt{NX} \le \frac{5\times 10^{17}}{\sqrt{NX}}$);
- $R_k^{(1)} := \{x \in B_L : 2^k r < |x_1| \le 2^{k+1} r,\, |x_2|, |x_3| \le 2^{k+1} r\}$, $R_k^{(2)} := \{x \in B_L : |x_1| \le 2^k r,\, 2^k r < |x_2| \le 2^{k+1} r,\, |x_3| \le 2^{k+1} r\}$, and $R_k^{(3)} := \{x \in B_L : |x_1|, |x_2| \le 2^{k+1} r,\, 2^k r < |x_3| \le 2^{k+1} r\}$ for $2 \le k \le K_1$: each lies in $\Lambda_{2^{k+1} r}$ (row sum $\le X_{2^{k+2} r} \le C_{\mathrm{SS}} 4^{k+2} X$), and Lemma 7.2 in coordinate $i$ at $T = 2^k \ge 4$ with 2D Plancherel gives $\|v_b\mathbf{1}_{R_k^{(i)}}\|_{2}^2 \le \frac{16 \cdot 13000^2 I_2^2}{2^k N X^2}$. By Schur's test, $\|v_b\mathbf{1}_{R_k^{(i)}}\|_{G_{D_0}} \le \frac{16\sqrt{C_{\mathrm{SS}}}\cdot 13000 I_2}{\sqrt{NX}} 2^{k/2}$. Since $2^{K_1} < 2L$, $\sum_{k=2}^{K_1} 2^{k/2} < 5\sqrt{L}$, so all three families together contribute $\le \frac{2\times 10^{16}\sqrt{L}}{\sqrt{NX}}$ (checked in `src/verify_all.py`);
- $S_j := \{x \in B_L : 2^j L r < |x_3| \le 2^{j+1} L r\}$ for $0 \le j \le K_3$: for $x \in S_j$, $S_j - x \subset [-2Lr, 2Lr]^2 \times [-2^{j+2} L r, 2^{j+2} L r]$. The slab $|z_3| \le 2Lr$ contributes $X_{2Lr} \le 4 C_{\mathrm{SS}} L^2 X$, and $2Lr < |z_3| \le 2^{j+2} L r$ contributes at most $2 \cdot 25 L^2 r^2 \cdot \frac{3}{4} C_{\mathrm{SS}} \frac{X}{r^2}\int_{2Lr}^{2^{j+2} Lr} u^{-1}\,du \le \frac{75}{2} C_{\mathrm{SS}}(j+1) L^2 X$ (since $\ln 2 < 1$), giving row sum $\le 4\times 10^5(j+1) L^2 X$ (note $L^2$, not $L^3$). Lemma 7.2 at $T = 2^j L \ge 4$ gives $\|v_b\mathbf{1}_{S_j}\|_2^2 \le \frac{4\cdot 13000^2 I_2^2}{2^j L N X^2}$, so Schur's test yields $\|v_b\mathbf{1}_{S_j}\|_{G_{D_0}} \le \frac{1300\cdot 13000 I_2\sqrt{L}}{\sqrt{NX}}\sqrt{j+1}\,2^{-j/2}$. Using $\sum_{j=0}^\infty (j+1)(3/4)^j = 16$, the $S_j$ sum contributes $\le \frac{2\times 10^{16}\sqrt{L}}{\sqrt{NX}}$.

By the triangle inequality (and $L \ge 4 \implies 5\times 10^{17}/\sqrt{L} \le 2.5\times 10^{17}$), $\|f_+^{\mathrm{in}}\|_{G_{D_0}} \le \frac{10^{18}\sqrt{L}}{\sqrt{NX}}$, proving (7.4). $\square$

### 7.3. Quantitative near-orthogonality ($k = 10$ smoothing) and slow-growth implication

Fix the following explicit parameters (every inequality checked in exact integer/rational arithmetic in `src/verify_all.py`):
$$
\begin{aligned}
\alpha &:= \frac{49}{32}, & D &:= 2^{42}, & L_0 &:= 2^{41}, & M &:= 2^{158}, \\
\eta_0 &:= 10^{-369}, & L &:= 10^{793}, & \zeta &:= 10^{-2351}, & \eta &:= 10^{-2402}, \\
t &:= 10^{7206}, & K_t &:= 10^{14454}, & \eta_Q &:= 10^{-45727}, & \mathcal{E}_{10}^* &:= 10^{-2389}, \\
\Omega_* &:= 10^{-38504}, & \kappa &:= 10^{-38520}, & \sigma_0 &:= 10^{-38530}, & \sqrt{\xi_*} &:= 10^{-115591}, \\
\xi_* &:= 10^{-231182}, & \delta_* &:= 10^{-693651}, & r_0 &:= 2^{768{,}223}.
\end{aligned}
$$
Note $K_t = 10^{42} t^2$, $2^{2136} > 10^{643}$ gives $r_0 > 10^{231{,}257}$, $K := 1/(4\eta) = 25 \times 10^{2400}$ is an integer, and $\delta_*^{1/3} = 10^{-231{,}217} \le 1/2$.

**Lemma 7.4 (Near-orthogonality with $k = 10$ smoothing).** *Let $\beta \in [1/6, \beta_c)$ and dyadic $r \ge r_0$ satisfy $X_r \le 10^{-5}\chi(\beta)$ and $\delta_r \le \delta_*$. Then $|\langle b, G_\beta^{-1} d\rangle_{\ell^2}| \le \frac{\eta_0}{N X}$.*

*Proof.* Since $r \ge r_0 > 10^{231{,}257}$, we have $r \ge 660 C_{\mathrm{lin}}$ (so $X \ge 660$), $\delta_*^{1/3} r \ge 2$, $\rho_1 r \ge 2$, $\rho_2 r \ge 2$, $\kappa r \ge 8\times 10^{11}$, $\sigma_0 r \ge 8(1 + J)^2$, $\eta r \ge 20$, $r \ge 10^{17}\eta^{-9}$, and $r \ge (60 C_3 C_{\mathrm{lin}})^2$ (all checked in `src/verify_all.py`).

*Step 1 ($\mathcal{E}_{10}$):* Lemma 6.2(3) gives $\xi_r \le 2\times 10^{34}\delta_*^{1/3} \le \xi_*$; Proposition 6.4 gives $\Omega_r \le \Omega_*$; Proposition 6.7 gives $\mathcal{E}_{10} \le \mathcal{E}_{10}^* = 10^{-2389}$ uniformly in $h' \in [1/4, 1/2]$ and $n \ge 5r$ (all four terms $\le \mathcal{E}_{10}^*/4$).

*Step 2 (Shell pigeonhole):* Define $\chi_-(x) := \min(1, \max(0, 4(r - |x|)/r))$, $f_- := \chi_- v_b$, $f_-^{(1)} := \max(f_-, 0)$, and $f_-^{(2)} := \max(-f_-, 0)$. Then $0 \le f_-^{(j)} \le \frac{C_{v,\infty}}{NX} Y$, $|f_-^{(j)}(x+e_i) - f_-^{(j)}(x)| \le \frac{2\times 10^{19}}{rNX}$, and $\sum_{j=1}^2 \|f_-^{(j)}\|_G^2 \le \frac{C_0}{NX}$ ($C_0 := 10^{42}$). Setting $h_k := \frac{1}{4} + k\eta$ ($0 \le k \le K$) and $\Phi(h) := \sum_{j=1}^2 P_{\infty, S_h}(f_-^{(j)}, f_-^{(j)})$, pigeonholing produces $h := h_k$, $h' := h_{k+1} = h + \eta \in (1/4, 1/2]$ with $\Phi(h) - \Phi(h') \le \frac{4 C_0 \eta}{NX}$.

*Step 3 ($10$-fold smoothing, reducing $\eta^{-6} \to \eta^{-2}$):* Set $a := \lfloor \eta r / 10 \rfloor \ge 2$ (so $10 a \le \eta r$ and $2a + 1 > \eta r / 10$) and $\rho_\eta := (U_a^{*10})^{\otimes 3}$. For $g_0 = f_-^{(j)}$ and the $P_{\infty, S_h}$-minimizer $w$ ($\operatorname{supp} w \subset S_h$, $\|w\|_G \le \|g_0\|_G$), $\tilde{w} := \rho_\eta * w$ has $\operatorname{supp}\tilde{w} \subset S_{h'}$. Since $|\widehat{\rho}_\eta| \le 1$ and $\max_{|y| \le 10 a} |g_0(x) - g_0(x - y)| \le \frac{3 C_{f,\nabla}\eta}{NX}$, we get $\|g_0 - \rho_\eta * g_0\|_G^2 \le \frac{C_{\mathrm{diff}}^2 \eta^2}{NX}$ ($C_{\mathrm{diff}} := 10^{24}$) and $\|g_0 - \tilde{w}\|_G^2 \le P_{\infty, S_h}(g_0, g_0) + \frac{C_{\mathrm{sm}}\eta}{NX}$ ($C_{\mathrm{sm}} := 2\times 10^{48}$).

For the $\ell^2$ penalty, Jordan's inequality gives $|\widehat{U}_a(q_i/r)| \le \min(1, \frac{10\pi}{\eta |q_i|}) \le \min(1, \frac{32}{\eta |q_i|})$ on $[-\pi r, \pi r]$. Split $q \in [-\pi r, \pi r]^3$ at $|q|_\infty = r^{1/4}$:
- *If $|q|_\infty \le r^{1/4}$:* Then $\|q\|_1 / r \le 3 r^{-3/4} \le \pi/2$ and $1 + \|q\|_1^2 \le 10 r^{1/2}$. By Lemma 3.3 and Proposition 3.5(3), $\widehat{G}_\beta(\|q\|_1/r, 0, 0) \ge \frac{X}{C_3(1 + \|q\|_1^2)} \ge \frac{X}{10 C_3 r^{1/2}}$. Since $X \ge r/C_{\mathrm{lin}}$ (Cor. 4.4(2)) and $r^{1/2} \ge 60 C_3 C_{\mathrm{lin}}$, we have $\frac{X}{10 C_3 r^{1/2}} \ge 6$, so Lemma 3.4 gives $\widehat{G}_\beta(q/r) \ge \frac{X}{2 C_3(1 + \|q\|_1^2)}$, i.e., $u_r(q) \le 2 C_3(1 + 9|q|_\infty^2)$. Taking the coordinate attaining $|q|_\infty$ gives
  $$
  u_r(q)|\widehat{\rho}_\eta(q/r)|^2 \le 2 C_3(1 + 9|q|_\infty^2)\min\!\left(1, \left(\frac{32}{\eta|q|_\infty}\right)^{20}\right) \le 2 C_3\left(1 + \frac{9 \cdot 32^2}{\eta^2}\right) \le \frac{2 \times 10^4 C_3}{\eta^2}.
  $$
- *If $|q|_\infty > r^{1/4}$:* Lemma 3.1(2) gives $u_r(q) \le 100 X \le 100(2r + 1)^3 \le 2000 r^3$, so taking the coordinate attaining $|q|_\infty$ yields
  $$
  u_r(q)|\widehat{\rho}_\eta(q/r)|^2 \le 2000 r^3 \left(\frac{32}{\eta r^{1/4}}\right)^{20} = \frac{2000 \cdot 32^{20}}{\eta^{20} r^2} \le \frac{10^{34}}{\eta^{20} r^2} \le \frac{1}{\eta^2}
  $$
  because $r \ge 10^{17}\eta^{-9}$.

By Plancherel, $\frac{X}{t}\|\tilde{w}\|_2^2 \le \frac{2\times 10^4 C_3}{\eta^2 t}\|g_0\|_G^2$. Putting $C_{\mathrm{pen}} := 5\times 10^{48} > 2\times 10^4 C_3 C_0$ and testing $\tilde{w}$ in (4.1) gives
$$
\sum_{j=1}^2\big(P_{t, S_{h'}}(f_-^{(j)}, f_-^{(j)}) - P_{\infty, S_{h'}}(f_-^{(j)}, f_-^{(j)})\big) \le \frac{(4 C_0 + 2 C_{\mathrm{sm}})\eta + C_{\mathrm{pen}}/(\eta^2 t)}{NX}.
$$

*Step 4 (Conclusion with $a_+ = 10^{36} L$):* Decompose $v_b = f_- + f_0 + f_+^{\mathrm{in}} + r_b$ where $f_0 = (1-\chi_-)v_b\mathbf{1}_S$, $f_+^{\mathrm{in}} = v_b\mathbf{1}_{B_L \setminus \{|x| < (1+h')r\}}$, and $r_b = v_b\mathbf{1}_{\mathbb{Z}^3 \setminus B_L}$. On $D_1 = \Lambda_n$ ($n > L^4 r + 5r$) and $D_0 = D_1 \setminus E_{\mathrm{cut}}$, put $A_n := P_\infty^{D_0} - P_\infty^{D_1} \succeq 0$ (Lemma 4.1(2)). Block-diagonality of $D_0$ gives $P_\infty^{D_0}(f_-, f_+^{\mathrm{in}}) = 0$, so $|P_\infty^{D_1}(f_-, f_+^{\mathrm{in}})| \le \sqrt{A_n(f_-, f_-) A_n(f_+^{\mathrm{in}}, f_+^{\mathrm{in}})}$. By Lemma 7.3(4), $A_n(f_+^{\mathrm{in}}, f_+^{\mathrm{in}}) \le G_{D_0}(f_+^{\mathrm{in}}, f_+^{\mathrm{in}}) \le \frac{a_+}{NX}$ with $a_+ := 10^{36} L$. By Step 1, Step 3, and Proposition 6.7,
$$
\limsup_{n\to\infty} A_n(f_-, f_-) \le \frac{1}{NX}\!\left[2(4 C_0 + 2 C_{\mathrm{sm}})\eta + \frac{2 C_{\mathrm{pen}}}{\eta^2 t} + 4 C_{v,\infty}^2 \mathcal{E}_{10}^*\right] \le \frac{\zeta/4 + \zeta/4 + \zeta/2}{NX} = \frac{\zeta}{NX}.
$$
Hence $|P_{\infty, S}(f_-, f_+^{\mathrm{in}})| \le \frac{\sqrt{\zeta a_+}}{NX}$. Using $\Pi_S v_b = 0$, $0 = \langle v_b, f_+^{\mathrm{in}}\rangle_G$, and $\langle \Pi_S^\perp f_-, v_d\rangle_G = 0$ exactly as in `#8203, Lemma 7.4`, we get
$$
|\langle b, G_\beta^{-1} d\rangle_{\ell^2}| \le \|v_d\|_G\big(2\|r_b\|_G + \sqrt{|P_{\infty, S}(f_-, f_+^{\mathrm{in}})|}\big) \le \frac{1}{NX}\!\left(\frac{2 C_{v, G} C_{rb}}{\sqrt{L}} + C_{v, G}(\zeta a_+)^{1/4}\right) \le \frac{\eta_0/2 + \eta_0/2}{NX} = \frac{\eta_0}{NX}. \quad \square
$$

**Proposition 7.5 (Explicit slow-growth implication).** *Let $\beta \in [1/6, \beta_c)$ and dyadic $r \ge r_0$ satisfy $X_{M r} \le 10^{-5}\chi(\beta)$. If $\delta_r \le \delta_*$, then $X_{D r} > D^\alpha X_r$ ($D = 2^{42}$, $M = 2^{158}$, $\alpha = 49/32$).*

*Proof.* Define $J_*(p_\perp) := -r X\int_{-\pi}^\pi \frac{\widehat{b}_1(k_1)\overline{\widehat{d}_1(k_1)}}{\widehat{G}_\beta(k_1, p_\perp)}\frac{dk_1}{2\pi} = r X\sum_{x, y} b_1(x) d_1(y)(-c_{y-x}(p_\perp)) \ge 0$ (continuous and even). With $\tau_0 := s(\frac{1}{2M}) = 4 r^2\sin^2(\frac{1}{4Mr}) > \frac{1}{9 M^2}$ and $e^{-5\sqrt{10}/2} > e^{-8.01} > \frac{1}{3000}$, Lemma 7.1 gives $J_*(p_\perp) \ge \frac{1}{27000 M}\tilde{\gamma}_{p_\perp}([\tau_0, 10])$. By Lemma 7.4 and Lemma 7.3(2), $\int_{[0, 1]^2} q_2^2 q_3^2 J_*(q_2/r, q_3/r)\,dq_2 dq_3 \le 625\pi^2\eta_0 < 6250\eta_0$. Averaging $J_*(q_2^*/r, q_3^*/r) + J_*(q_1'/r, q_3^*/r) + J_*(q_1'/r, q_2'/r)$ over $I_{L_0}^2 \times I_M^2$ ($I_A := [\frac{1}{2A}, \frac{1}{A}]$) finds a point where all three satisfy $\tilde{\gamma}_{p_\perp}([\tau_0, 10]) \le 4\times 10^{10} M^7 \eta_0 =: \Gamma_*$.

Splitting (7.1) at $\tau_0$ and $10$ yields $f(q^*) \le 2 f(q') + 2 L_0^{-2} f(1) + \tilde{\gamma}_{p_\perp}([\tau_0, 10])$. With $q_1^* := 1/L_0$, $q_3' := 1/(2M)$, and $u_r(1, a_2, a_3) \le u_r(1, 1, 1) \le C_3 = 220$ (Prop. 3.5(4)), three coordinate steps give
$$
u_r(q_1^*, q_2^*, q_3^*) \le 8\,u_r(q_1', q_2', q_3') + \frac{14 C_3}{L_0^2} + 7\Gamma_*.
$$
By Lemma 3.3, Proposition 3.5(3), and Corollary 4.4(2) (dyadic constant $C_{\mathrm{lin}}/2 = 5\times 10^{21}$), $u_r(q_1', q_2', q_3') \le C_3 X_r / X_{Mr} \le C_3(C_{\mathrm{lin}}/2)/M$. Since $8 C_3(C_{\mathrm{lin}}/2)/M \le 320/L_0^2$ and $7\Gamma_* = 2.8\times 10^{11} M^7 \eta_0 \le 320/L_0^2$ (verified in `src/verify_all.py`), we get $u_r(\frac{1}{D}, \frac{1}{D}, \frac{1}{D}) \le \frac{14 C_3 + 640}{L_0^2} = \frac{3720}{L_0^2} = \frac{14880}{D^2}$. By Proposition 3.5(1) ($C_1 = 37$),
$$
X_{Dr} \ge \frac{D^2}{37 \cdot 14880} X_r > D^{49/32} X_r,
$$
because $D^{15} = 2^{630} > (37 \cdot 14880)^{32}$ (exact integer check in `src/verify_all.py`). $\square$

### 7.4. Scale propagation and proof of Theorem 1.2

**Proposition 7.6 (Scale propagation for $D_4$).** *Let $\beta \in [1/6, \beta_c)$ and dyadic $s = 2^K \ge r_0$ satisfy $X_{Ms} \le 10^{-5}\chi(\beta)$. Then $D_4(\beta) \ge c_{D4} s^3 X_s^2$ with $c_{D4} := 10^{-2{,}780{,}000}$.*

*Proof.* Put $g_s := X_s/s^3$ and $s_j := s/D^j$ ($0 \le j \le J := \max\{j : s/D^j \ge r_0\}$). By Corollary 4.4(3), $g(32 s) \ge c_A g_s$ ($c_A = 10^{-27}$), and Proposition 2.7(1) gives $J_\beta(\mathbf{1}_\Lambda, \mathbf{1}_\Lambda, \mathbf{1}_\Lambda, \mathbf{1}_\Lambda) \le \frac{|\Lambda|}{2} D_4(\beta)$.
- *Case 0 ($X_{Ds} \le D^\alpha X_s$):* Proposition 7.5 gives $\delta_s > \delta_*$, so $D_4(\beta) \ge \frac{2}{1331}\delta_* s^3 X_s^2 \ge c_{D4} s^3 X_s^2$.
- *Case 1 ($X_{Ds} > D^\alpha X_s$, smallest $j_* \in \{1, \dots, J\}$ with $X_{D s_{j_*}} \le D^\alpha X_{s_{j_*}}$):* Put $r := s_{j_*}$ ($\delta_r > \delta_*$ by Prop. 7.5). Since $2\alpha - 3 = 1/16$, $X_{t_0}^2/t_0^3 \le D^{2\alpha}(t_0/s)^{1/16} s^3 g_s^2$ for all $t_0 \in [r, s]$. Setting $A := \mathbf{1}_{\Lambda_s}/|\Lambda_s|$, $W := 10 s e_1 + \Lambda_s$, and $U_m := \mathbf{1}_{m + \Lambda_{5r}}/|\Lambda_{5r}|$, two applications of Proposition 5.2 (using $G_\beta(U_m, u) \le 800 g_r$ and $G_\beta(U_m, U_{m'}) \le 7200 g_r$ since $C_{\mathrm{SS}} = 7050 < 8000$, and $\sum_{\ell=0}^\infty 2^{-\ell/16} = (1 - 2^{-1/16})^{-1} < 25$ since $(24/25)^{16} > 1/2$, giving $41^3 \cdot 7200^2 + 411 \cdot 25 < 5 \times 10^{12}$, verified in `src/verify_all.py`) yield $J_\beta(A, U_m, A, U_m) \ge c_1 g_s^2$ with $c_1 := 10^{-38} c_A^4 \delta_*^2$ and
  $$
  D_4(\beta) \ge \frac{1024}{5 \times 10^{12}}\,\frac{c_A^4 c_1^2}{D^{2\alpha}}\,s^3 X_s^2 > \frac{c_A^4 c_1^2}{10^{12} D^{2\alpha}}\,s^3 X_s^2 \ge c_{D4}\,s^3 X_s^2
  $$
  (note $c_A^4 c_1^2 / (10^{12} D^{49/16}) > 10^{-2{,}775{,}060} \gg 10^{-2{,}780{,}000}$!).
- *Case 2 ($X_{D s_j} > D^\alpha X_{s_j}$ for all $0 \le j \le J$):* Here $r_0 \le s_J < D r_0$ and $X_{t_0}^2/t_0^3 \le (D r_0)^{2\alpha}(t_0/s)^{1/16} s^3 g_s^2$ on $[1, s]$. One application of Proposition 5.2 with $b(u, v) = \mathbf{1}_W(u)\mathbf{1}_{u=v}$ yields (with $\sum_{\ell=0}^\infty 2^{-\ell/16} < 25$, giving $1 + 71 \cdot 25 = 1776 < 2000$ and $1024/2000 > 1/2$) $D_4(\beta) \ge \frac{c_A^8}{2(D r_0)^{2\alpha}} s^3 X_s^2 \ge c_{D4} s^3 X_s^2$ (since $(D r_0)^{49/16} < 10^{708{,}500} \ll 10^{2{,}779{,}780}$!). $\square$

*Proof of Theorem 1.2.* Let $s$ be the smallest dyadic integer with $X_s \ge \epsilon' \chi_2(\beta)$. Since $X_{r_0} \le (2r_0+1)^3 < \epsilon' \chi_2$, we have $s > r_0$, $X_{s/2} < \epsilon' \chi_2$, and Proposition 3.5(2) gives $X_s \le 4 C_{\mathrm{SS}} X_{s/2} < \epsilon_0 \chi_2$ and $X_{Ms} \le C_{\mathrm{SS}} M^2 X_s < 10^{-5}\chi_2$. Proposition 7.6 yields $D_4 \ge c_{D4} s^3 X_s^2 \ge c_{D4}(\epsilon')^2 s^3 \chi_2^2$, hence $R \ge \kappa_R s$. For $b \in (0, 1]$ with $b R \ge 1$: if $b R \ge s$, $X_{bR}/\chi_2 \ge \epsilon' \ge c_{\mathrm{box}} b^2$; if $1 \le b R < s$, Proposition 3.5(2) gives $X_{bR}/\chi_2 \ge \frac{b^2 R^2}{4 C_{\mathrm{SS}} s^2}\epsilon' \ge \frac{\kappa_R^2 \epsilon'}{4 C_{\mathrm{SS}}} b^2 \ge c_{\mathrm{box}} b^2$ (since $(4 C_{\mathrm{SS}} c_{\mathrm{box}})^3 \le c_{D4}^2 (\epsilon')^7$, checked in `src/verify_all.py`). Divergence $R(\beta) \to \infty$ follows from $\chi_2(\beta) \to \infty$ (Lemma 2.3(3)). $\square$

---

## 8. Sharpened Lee–Yang stability and proofs of Theorems 1.3 and 1.1

### 8.1. Generating kernel and sharpened single-zero bounds

Set $Q_0(s) := 1$, $Q_4(s) := (2 + s)/6$, $Q_6(s) := (16 + 16 s + s^2)/120$, $H_0(t) := \frac{t^2}{4\sinh^2(\pi t/2)}$ ($H_0(0) := \pi^{-2}$), $H_j(t) := Q_j(-t^2) H_0(t)$, and $W_j(z) := \int_{\mathbb{R}} H_j(t) e^{izt}\,\frac{dt}{2\pi}$ ($|\operatorname{Im} z| < \pi$).

**Lemma 8.1 (Kernel formulas, shift bound, and domination).**
1. *For $\operatorname{Re} z > 0$, $W_0(z) = \frac{4}{\pi^2}\sum_{n=1}^\infty (z n^2 - n) e^{-2nz}$; writing $v = \coth z$, $\pi^2 W_0 = (v^2-1)(zv-1)$, $3\pi^2 W_4 = (v^2-1)[z(6v^3-3v)-(6v^2-1)]$, and $5\pi^2 W_6 = (v^2-1)[zv(15v^4-12v^2+1)-v^2(15v^2-7)]$.*
2. *For all $x, u \in \mathbb{R}$, $W_0(u) = \frac{1}{4\pi^2}(\operatorname{sech}^2 * \operatorname{sech}^2)(u) > 0$ and $W_0(x - u) \le e^{2|x|} W_0(u)$.*
3. *For all $x \in \mathbb{R}$, $W_4(x) \ge \frac{1}{5} W_0(x) > 0$ and $W_6(x) \ge \frac{8}{175} W_0(x) > 0$.*

*Proof.* (1) Residue calculus on $[-R_1, R_1] \times [0, 2m+1]$ gives the series; summing with $q = e^{-2z}$ gives $\pi^2 W_0$; applying $Q_4(\partial_z^2), Q_6(\partial_z^2)$ gives $W_4, W_6$ (verified over $\mathbb{Q}[z, v]$ in `src/verify_all.py`). (2) $\int_{\mathbb{R}} \operatorname{sech}^2(u) e^{-itu}\,du = \frac{\pi t}{\sinh(\pi t/2)}$ gives $W_0 = \frac{1}{4\pi^2}(\operatorname{sech}^2 * \operatorname{sech}^2)$, and $\cosh(w-x) \ge e^{-|x|}\cosh w$ gives the shift bound. (3) Substituting $s = \tanh x$ gives $\pi^2 W_0 = (1-s^2)\sum_{m=0}^\infty \frac{s^{2m}}{2m+3}$, $\pi^2 W_4 = (1-s^2)\sum_{m=0}^\infty \frac{2m+1}{2m+5}\frac{s^{2m}}{2m+3}$, and $\pi^2 W_6 = (1-s^2)\sum_{m=0}^\infty \frac{8(2m+1)(m+1)}{5(2m+5)(2m+7)}\frac{s^{2m}}{2m+3}$; the identities $5(2m+1)-(2m+5) = 8m \ge 0$ and $35(2m+1)(m+1)-(2m+5)(2m+7) = 66m^2 + 81m \ge 0$ conclude (3) (verified in `src/verify_all.py`). $\square$

For $y > 0$, set $K_y(u) := \frac{1}{2}\ln\frac{(u^2+(y-\pi)^2)(u^2+(y+\pi)^2)}{(u^2+y^2)^2}$, $P_4(y) := \frac{1}{3y^2} - \frac{1}{y^4}$, and $P_6(y) := \frac{1}{y^6} - \frac{4}{5y^4} + \frac{2}{15y^2}$.

**Lemma 8.2 (Single-zero identities and sharpened tail bound for $x \ge 2$).**
1. *For $y \ge 2\pi$, $|K_y(u)| \le 4\pi^2/y^2$; for all $y > 0$, $K_y$ is integrable against $W_0(x - \cdot), W_4, W_6$.*
2. *Setting $F_j(y) := P_j(y) - \int_{\mathbb{R}} W_j(u)(-K_y(u))\,du$, we have $F_j(y) = 0$ ($y \ge \pi$), $F_4(y) \ge 0$ ($y \ge \pi/2$), and $F_6(y) \ge 0$ ($y > 0$).*
3. *For $y > 0$ and $x \in \mathbb{R}$, $\frac{2(y^2 - x^2)}{(x^2 + y^2)^2} = 2\int_{\mathbb{R}} W_0(x - u)(-K_y(u))\,du + \mathbf{1}_{0 < y < \pi} K_0(\pi - y, x)$, where $K_0(d, x) := 4\pi\int_0^d \operatorname{Re} W_0(x + iu)\,du$. For all $d \in (0, \pi)$ and all $x \ge 2$,*
   $$
   K_0(d, 0) = \frac{2d - \sin(2d)}{\pi\sin^2 d} > \frac{4}{3\pi} d > 0,
   \qquad
   |K_0(d, x)| \le 14(x + 4) e^{-2x} K_0(d, 0). \tag{8.1}
   $$

*Proof.* (1)–(2) Follow from Taylor's theorem on $\phi(s) = \frac{1}{2}\ln(u^2 + s^2)$, the Laplace representation $-K_y(u) = \int_0^\infty (e^{-|y-\pi|t} + e^{-(y+\pi)t} - 2e^{-yt})\cos(tu)\frac{dt}{t}$, and the exact antiderivatives $G_0, G_4, G_6$ (with $G_j'(d) = 2\pi W_j(id)$ and $h_4', h_6' > 0$ verified over $\mathbb{Q}[d, b_0]$ and $\mathbb{Q}[z]$ in `src/verify_all.py`).

(3) For $x \ge 2$, $u \in (0, \pi)$, and $z = x + iu$: for $n = 1$, $|z - 1| \le (x - 1) + \pi < x + 4$; for $n \ge 2$, $|zn^2 - n| \le (x + \pi + 1/2) n^2 < (x + 4) n^2$ (as $\pi < 3.15$). Since $e^{-2x} \le e^{-4} < 1/54$, we have $\sum_{n=1}^\infty n^2 54^{-(n-1)} = \frac{55 \cdot 54^2}{53^3} < \frac{11}{10}$ (exact rational check). By Lemma 8.1(1), $|W_0(x + iu)| \le \frac{22}{5\pi^2}(x + 4) e^{-2x}$. Integrating over $u \in (0, d)$ and multiplying by $4\pi$ yields $|K_0(d, x)| \le \frac{88}{5\pi} d(x+4) e^{-2x} = \frac{66}{5}(x+4) e^{-2x}\cdot\frac{4}{3\pi} d < 14(x+4) e^{-2x} K_0(d, 0)$. $\square$

### 8.2. Proofs of Theorems 1.3 and 1.1

Set $a_4 := \frac{2\theta}{\pi}$, $\delta_4 := \frac{2}{\pi^2}(\frac{\pi^2}{12} - B)$, $C_1^{(4)} := 10$, $a_6 := \sqrt{2\chi/D_4}$, $\delta_6 := \frac{A - 4}{60}$, $C_1^{(6)} := \frac{175}{4}$, and $M_a(x) := \frac{p'(ax)}{\chi a}$.

**Proposition 8.3 (Sharpened magnetization stability for $x \ge 2$).** *For $\beta \in [0, \beta_c)$, $\delta_4, \delta_6 \ge 0$ (hence $a_4 \le a_6$ and $\chi a_k^2 \le 2/R(\beta)^3$), and for $k \in \{4, 6\}$ and all $x \ge 2$,*
$$
M_{a_k}'(x) \le 14(x + 4) e^{-2x} + C_1^{(k)} e^{2x}\delta_k,
\qquad
0 \le M_{a_k}(x) \le 2 + \frac{91}{2} e^{-4} + \frac{C_1^{(k)}}{2} e^{2x}\delta_k. \tag{8.2}
$$

*Proof.* On $\Lambda_n$ ($V_n = |\Lambda_n|$, $y_j = \alpha_j / a_k$), put $g_n(u) := (V_n\chi_n a_k^2)^{-1}\ln(Z_n(a_k u)/|Z_n(a_k(u+i\pi))|) \ge 0$. By Lemma 8.2(2) and Lemma 8.1(3), $2\int_{\mathbb{R}} W_0(u) g_n(u)\,du \le C_1^{(k)}\delta_{k, n}$ (with $y_j \ge \pi/2$ for $k = 4$ by Prop. 2.7(3)). By Lemma 8.2(3), $M_{a_k, n}'(0) = 1$, and (8.1), for every $x \ge 2$,
$$
M_{a_k, n}'(x) \le 14(x + 4) e^{-2x} + C_1^{(k)} e^{2x}\delta_{k, n}.
$$
Since $M_{a_k, n}'(t) \le (V_n\chi_n a_k^2)^{-1}\sum_j 2/y_j^2 = 1$ for all $t \in \mathbb{R}$, we have $M_{a_k, n}(2) \le 2$. Integrating from $2$ to $x$ and using $\int_2^\infty 14(t + 4) e^{-2t}\,dt = 14(3 + \frac{1}{4}) e^{-4} = \frac{91}{2} e^{-4}$ gives $0 \le M_{a_k, n}(x) \le 2 + \frac{91}{2} e^{-4} + \frac{1}{2} C_1^{(k)} e^{2x}\delta_{k, n}$. Letting $n \to \infty$ via `[JN24, Thm. 2]` yields (8.2). $\square$

**Lemma 8.4 (Real-field susceptibility lower bound).** *For all $\beta \in [0, \beta_c)$, $h > 0$, and real $r \ge 0$, $\partial_h^2 p(\beta, h) \ge X_r(\beta) - |\Lambda_r|(\partial_h p(\beta, h))^2$.*

*Proof.* Put $m = \lfloor r \rfloor$ and $m_\beta(h) = \langle \sigma_0 \rangle_{\beta, h} = \partial_h p(\beta, h)$. In $\partial_h^2 p_{\Lambda_n}(\beta, h)$, every pair covariance is nonnegative (Lemma 2.1(2)); keeping only $y - x \in \Lambda_m$ and using $\langle \sigma_x \sigma_y \rangle_{\Lambda_n, \beta, h} \ge \langle \sigma_x \sigma_y \rangle_{\Lambda_n, \beta, 0}$ and $\langle \sigma_x \rangle_{\Lambda_n, \beta, h} \le m_\beta(h)$, then passing $n \to \infty$ via `[JN24, Thm. 2]` and $k \to \infty$, proves Lemma 8.4. $\square$

*Proof of Theorem 1.3.* Fix $\beta \in [0, \beta_c)$, $c \in (0, 1]$, and $b := c / 350$, assuming $b R \ge 100$ and $X_{bR}/\chi \ge c b^2$. Set $\gamma := 4\times 10^{-6} c^3$, $L_c := \ln(28/\gamma) = 3\ln(1/c) + \ln(7\times 10^6)$, and $x := \frac{1}{2}(L_c + \ln L_c)$. Since $e^{16} > 7\times 10^6$ and $L_c \ge \ln(7\times 10^6) > 15 > 12$, we have $L_c < 3(\ln(1/c) + 6)$ and $x > 2$. Moreover $x + 4 < L_c$ (as $L_c - \ln L_c - 8 > 0$ at $L_c = 12$ since $e^4 > 54 > 12$, and the derivative $1 - 1/L_c > 0$). Hence
$$
14(x + 4) e^{-2x} < 14 L_c \cdot \frac{\gamma}{28 L_c} = \frac{\gamma}{2}.
$$
Fix $k \in \{4, 6\}$, put $a = a_k$, $C_1 = C_1^{(k)}$, and suppose for contradiction that $C_1 e^{2x}\delta_k \le \gamma/2$. By Proposition 8.3 and $e^4 > 54$, $0 \le M_a(x) \le 2 + \frac{91}{108} + \frac{\gamma}{4} < 3.15$. By Lemma 8.4, $\chi a^2 \le 2/R^3$, $2(201/100)^3 < 17$, and $17 \cdot 3.15^2 < 170$,
$$
M_a'(x) \ge c b^2 - 17 b^3 M_a(x)^2 \ge c b^2 - 170 b^3 = \left(\frac{1}{350^2} - \frac{170}{350^3}\right) c^3 > 4\times 10^{-6} c^3 = \gamma,
$$
contradicting $M_a'(x) < \gamma/2 + \gamma/2 = \gamma$ from (8.2). Therefore $C_1 e^{2x}\delta_k > \gamma/2$, so
$$
\delta_k > \frac{\gamma}{2 C_1} e^{-2x} = \frac{\gamma^2}{56 C_1 L_c} > \frac{16\times 10^{-12} c^6}{168 C_1(\ln(1/c) + 6)}.
$$
For $k = 6$ ($C_1 = 175/4$, $A - 4 = 60\delta_6$), $A - 4 > \frac{3840}{29400}\cdot 10^{-12}\frac{c^6}{\ln(1/c)+6} > 1.3\times 10^{-13}\frac{c^6}{\ln(1/c)+6}$. For $k = 4$ ($C_1 = 10$, $\frac{\pi^2}{12} - B = \frac{\pi^2}{2}\delta_4$), $\frac{\pi^2}{12} - B > \frac{8\pi^2}{1680}\cdot 10^{-12}\frac{c^6}{\ln(1/c)+6} > 4\times 10^{-14}\frac{c^6}{\ln(1/c)+6}$ (both verified in exact rational arithmetic in `src/verify_all.py`). $\square$

*Proof of Theorem 1.1.* Set $c_{\mathrm{box}} = 10^{-1{,}860{,}000}$ and $b = c_{\mathrm{box}}/350$. Let $s_*$ be the smallest dyadic integer $\ge \max(r_0, 100/(b\kappa_R))$. By Lemma 2.3(2)–(3), there exists $\beta_0 \in [1/6, \beta_c)$ such that $\chi_2(\beta) > (2 s_* + 1)^3/\epsilon'$ for all $\beta \in [\beta_0, \beta_c)$. Then Theorem 1.2 gives $b R(\beta) \ge 100$ and $X_{b R(\beta)}(\beta)/\chi_2(\beta) \ge c_{\mathrm{box}} b^2$. Theorem 1.3 yields, for every $\beta \in [\beta_0, \beta_c)$,
$$
\min\!\left(A(\beta) - 4,\; \frac{\pi^2}{12} - B(\beta)\right) > 4\times 10^{-14}\,\frac{c_{\mathrm{box}}^6}{\ln(1/c_{\mathrm{box}}) + 6} > 10^{-11{,}160{,}021} > 10^{-11{,}200{,}000} = \varepsilon_*
$$
(verified in exact arithmetic in `src/verify_all.py` using $\ln 10 < 231/100$). Taking $\liminf_{\beta\uparrow\beta_c}$ and $\limsup_{\beta\uparrow\beta_c}$ completes the proof. $\square$

---

## References

### A. Peer-reviewed published premises

- **[ADC21]** M. Aizenman and H. Duminil-Copin, *Marginal triviality of the scaling limits of critical 4D Ising and $\lambda\phi_4^4$ models*, Ann. of Math. **194**(1), 163–235 (2021), doi:10.4007/annals.2021.194.1.3 (`arXiv:1912.07973v4`).
- **[DCT16]** H. Duminil-Copin and V. Tassion, *A New Proof of the Sharpness of the Phase Transition for Bernoulli Percolation and the Ising Model*, Comm. Math. Phys. **343**(2), 725–745 (2016), doi:10.1007/s00220-015-2480-z; Correction: **359**(2), 821–822 (2018), doi:10.1007/s00220-018-3118-8 (`arXiv:1502.03050v3`).
- **[DSS23]** J. Ding, J. Song, and R. Sun, *A new correlation inequality for Ising models with external fields*, Probab. Theory Relat. Fields **186**(1–2), 477–492 (2023), doi:10.1007/s00440-022-01132-1 (`arXiv:2107.09243v3`).
- **[JN24]** J. Jiang and C. M. Newman, *Thermodynamic limit of the first Lee-Yang zero*, Comm. Pure Appl. Math. **77**(2), 1224–1234 (2024; online 2023), doi:10.1002/cpa.22159 (`arXiv:2210.03602v2`).
- **[Ott20]** S. Ott, *Weak Mixing and Analyticity of the Pressure in the Ising Model*, Comm. Math. Phys. **377**(1), 675–696 (2020), doi:10.1007/s00220-019-03606-1 (`arXiv:1905.12928v2`).

### B. Accepted Physics Commons submissions and non-premise works (credited only)

- **Physics Commons `#8203`** (X. Bai, Grade B, 2026-12-26), `https://github.com/wwwbxy123/physics-commons-solutions/tree/27acbb78035cad75c4a8c3f734ae4623b0ce44dd/pc-90693`.
- **Physics Commons `#5929`** (J. Damböck, Grade B, 2026-12-25), `https://github.com/JD-AI-Research-Labs/physics-commons-pc90693/tree/ea807a2b49dbeaccbe9511db464a37ad2c0c9dfd`.
- **Physics Commons `#5656`** (Q. Qian, Grade B, 2026-12-24), `https://github.com/QingyunQian/OpenProblemHunter/tree/f9ff152a0fbf4eb06abd7df01ceec096903cc90a/problems/PC-090693-result`.
- **Physics Commons `#4769`** (H.-M. Yu, Grade B, 2026-12-22), `https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/Ising3D-Track1-chi6-leeyang/proof.md`.
- **Physics Commons `#4747`** (H.-M. Yu, Grade B, 2026-12-22), `https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/Ising3D-Track1-analytic/proof.md`.
- **Classic / context references:** `[LY52]` Lee & Yang (1952), doi:10.1103/PhysRev.87.410; `[Asa70]` Asano (1970); `[Leb72]` Lebowitz (1972), doi:10.1007/bf01645632; `[FSS76]` Fröhlich, Simon & Spencer (1976); `[FILS78]` Fröhlich, Israel, Lieb & Simon (1978); `[CJN23]` Camia, Jiang & Newman (2023), doi:10.1007/s00220-023-04693-x; unrefereed preprints `[CJN26]`, `[Hua26]`, `[Nar26]`, `[Shm26]`, `[CX26]` (never used as premises).

