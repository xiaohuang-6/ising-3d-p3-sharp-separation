# PC-90693 (3D Ising block P3): Sharpened Explicit Critical Separation of Two Magnetic Ratios

## Result summary

For the zero-field nearest-neighbor unit-coupling ferromagnetic Ising model on the simple cubic lattice $\mathbb{Z}^3$ (spins $\sigma_x \in \{-1, +1\}$, each unordered bond counted once, free-boundary infinite-volume pressure $p(\beta, h) = \lim_{L \to \infty} L^{-3} \log Z_L(\beta, h)$ with $L \to \infty$ taken first at fixed $0 < \beta < \beta_c$), let $\chi_j(\beta) = \partial_h^j p(\beta, h)|_{h=0^+}$ ($j = 2, 4, 6$) and let $\theta(\beta) > 0$ be the modulus of the first imaginary Lee–Yang zero of $p(\beta, \cdot)$. Writing $A(\beta) := \chi_2 \chi_6 / \chi_4^2$, $B(\beta) := \theta^2(-\chi_4)/(6\chi_2)$, and $R(\beta) := (-\chi_4 / \chi_2^2)^{1/3}$, we prove with **zero unrefereed-preprint premises**, no compactness or scaling-limit arguments, no Monte Carlo inputs, and no floating-point arithmetic (`proof.md`, Theorems 1.1–1.3):

1. **Theorem 1.1 (Sharpened explicit critical separation):** With $\varepsilon_* := 10^{-11{,}200{,}000}$,
   $$
   \liminf_{\beta \uparrow \beta_c} A(\beta) \ge 4 + \varepsilon_* > 4,
   \qquad
   \limsup_{\beta \uparrow \beta_c} B(\beta) \le \frac{\pi^2}{12} - \varepsilon_* < \frac{\pi^2}{12},
   $$
   and in fact both gaps exceed $10^{-11{,}160{,}021} > \varepsilon_*$ for all $\beta \in [\beta_0, \beta_c)$ above an explicit finite threshold on $\chi_2(\beta)$. This shrinks $\log_{10}(1/\varepsilon_*)$ by **$22.7\times$** vs. `#8203`'s $10^{-253{,}400{,}023}$ (**$26.8\times$** vs. `#8203`'s rounded $10^{-3 \times 10^8}$), enlarging $\varepsilon_*$ by more than **$10^{242{,}200{,}000}\times$**.

2. **Theorem 1.2 (Sharpened explicit subcritical box lemma):** With $D = 2^{42}$, $L_0 = 2^{41}$, $M = 2^{158}$, $\alpha = 49/32$, $r_0 = 2^{768{,}223}$, $\epsilon_0 = 10^{-5}/(7050 M^2)$, $\epsilon' = \epsilon_0 / 28200$, $c_{D4} = 10^{-2{,}780{,}000}$, $\kappa_R = (c_{D4} (\epsilon')^2)^{1/3}$, and $c_{\mathrm{box}} = 10^{-1{,}860{,}000}$: for every $\beta \in [1/6, \beta_c)$ with $\chi_2(\beta) > (2 r_0 + 1)^3 / \epsilon'$, letting $s$ be the smallest dyadic integer with $X_s(\beta) \ge \epsilon' \chi_2(\beta)$, we have $s > r_0$, $R(\beta) \ge \kappa_R s$, and $X_{bR(\beta)}(\beta)/\chi_2(\beta) \ge c_{\mathrm{box}} b^2$ for every $b \in (0, 1]$ with $b R(\beta) \ge 1$. Moreover $\lim_{\beta \uparrow \beta_c} R(\beta) = \infty$.

3. **Theorem 1.3 (Sharpened quantitative Lee–Yang stability):** For any $\beta \in [0, \beta_c)$ and $c \in (0, 1]$, setting $b := c / 350$, if $b R(\beta) \ge 100$ and $X_{b R(\beta)}(\beta) / \chi_2(\beta) \ge c b^2$, then
   $$
   A(\beta) - 4 > 1.3 \times 10^{-13}\,\frac{c^6}{\ln(1/c) + 6},
   \qquad
   \frac{\pi^2}{12} - B(\beta) > 4 \times 10^{-14}\,\frac{c^6}{\ln(1/c) + 6}.
   $$
   This improves `#8203`'s $10^{-23} c^7$ (at $b = c/6000$) uniformly for every $c \in (0, 1]$ (by $> 6 \times 10^8\times$ at $c = 1$ and $> 10^{1{,}860{,}000}\times$ at $c = c_{\mathrm{box}}$).

## Comparison with accepted P3 results

| Quantity | `#4769` (Yu, 2026-12-22) | `#5656` (Qian, 2026-12-24) | `#5929` (Damböck, 2026-12-25) | `#8203` (Bai, 2026-12-26) | **This work** |
| --- | --- | --- | --- | --- | --- |
| Unrefereed-preprint premises | None | 2 Hexagon preprints | 2 Hexagon preprints | None | **None** |
| Spectral floor $\widehat{G}_\beta(k)$ | — | — | — | $> 1/204$ | **$> 1/100$** (exact $\mathbb{Q}(\sqrt{2})$) |
| Sliding-scale $C_{\mathrm{SS}}$ / $C_3$ | — | — | — | $8000$ / $240$ | **$7050$ / $220$** |
| Growth $C_P$ / $C_{\mathrm{lin}}$ / $c_A$ | — | — | — | $6\times 10^{18}$ / $2\times 10^{23}$ / $10^{-28}$ | **$10^{18}$ / $10^{22}$ / $10^{-27}$** |
| $\delta_r \to \xi_r$ (Lemma 6.2(3)) | — | — | — | $O(\delta_*^{1/4})$ | **$O(\delta_*^{1/3})$** |
| $\Omega_r$ (Prop. 6.4) | — | — | — | $\sigma^{-2}\kappa^{-2}\sqrt{\xi_r}$ ($\Omega_*^5$) | **dyadic shells ($\Omega_*^3$)** |
| $K_t$ / $t\alpha$ (Prop. 6.6) | — | — | — | $10^{81} t^5$ / $10^{156} t^{11}\sqrt{\xi_r}$ | **$10^{42} t^2$ / $10^{78} t^5\sqrt{\xi_r}$** |
| $a_+$ (Lemma 7.3(4)) | — | — | — | $O(L^3)$ | **$O(L)$** |
| Smoothing penalty (Lemma 7.4) | — | — | — | $O((\eta^6 t)^{-1})$ | **$O((\eta^2 t)^{-1})$** ($k=10$) |
| $\delta_*$ | — | — | — | $10^{-13{,}547{,}760}$ | **$10^{-693{,}651}$** |
| $c_{D4}$ | — | — | — | $10^{-54{,}200{,}000}$ | **$10^{-2{,}780{,}000}$** |
| $c_{\mathrm{box}}$ | — | — | qualitative | $10^{-36{,}200{,}000}$ | **$10^{-1{,}860{,}000}$** |
| Lee–Yang stability (Thm. 1.3) | $A \ge 4$, $B \le \pi^2/12$ | subpower | qualitative | $10^{-23} c^7$ ($b = c/6000$) | **$4\times 10^{-14} c^6/(\ln(1/c)+6)$** ($b = c/350$) |
| $\varepsilon_*$ (Thm. 1.1) | $0$ (in limit) | subpower | qualitative | $10^{-253{,}400{,}023}$ ($10^{-3\times 10^8}$) | **$10^{-11{,}160{,}021}$ ($10^{-11{,}200{,}000}$)** |

*(Also complements `#4747`, Yu 2026-12-22, which derives a conditional CFT spherical-spin sum rule.)*

## Scope and limitations

- Strictly classified as a **partial result** refining the explicit constants of the already-accepted `PC-90693` solution `#8203`.
- Existence of the limits $\lim_{\beta \uparrow \beta_c} A(\beta)$ and $\lim_{\beta \uparrow \beta_c} B(\beta)$, their exact numerical values, $O(1)$ rigorous separation constants, and continuum 3D Ising CFT construction remain open.
- Applies to the isotropic nearest-neighbor unit-coupling ferromagnetic Ising model on $\mathbb{Z}^3$ only; the analytical proofs in `proof.md` are not formalized in a proof assistant.

## External published premises (only these five)

1. Duminil-Copin and Tassion, *Comm. Math. Phys.* **343** (2016), 725–745 (Correction: **359** (2018), 821–822); `arXiv:1502.03050v3` — Theorem 2.1(2)–(3), $\beta_c = \tilde{\beta}_c$, and $\beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1 + \sqrt{2})$.
2. Aizenman and Duminil-Copin, *Ann. of Math.* **194** (2021), 163–235; `arXiv:1912.07973v4` — Propositions 5.1 and 5.2(1)–(3) only.
3. Ding, Song, and Sun, *Probab. Theory Relat. Fields* **186** (2023), 477–492; `arXiv:2107.09243v3` — Corollary 1.3.
4. Ott, *Comm. Math. Phys.* **377** (2020), 675–696; `arXiv:1905.12928v2` — Corollary 1.4.
5. Jiang and Newman, *Comm. Pure Appl. Math.* **77** (2024), 1224–1234; `arXiv:2210.03602v2` — Theorem 2 only.

## Files and reproduction

- `proof.md` — complete, self-contained proof (Sections 1–8), prior-art table, and references.
- `literature.md` — Crossref-verified DOIs and bibliographic audit.
- `src/verify_all.py` — zero-float, zero-`assert`, pure Python 3 stdlib exact verifier (4,394 exact checks + 16-case adversarial tamper suite).
- `src/independent_check.py` — zero-shared-code AST auditor and independent constant-chain cross-verifier.
- `data/cert_summary.json` — canonical machine-readable summary.
- `verify.sh` — isolated verification harness checking byte-identical summary, AST audit, flag invariance (`-I -B -OO` vs `-B`), and 16/16 tamper rejection.
- `check_output.txt` — captured output of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `log.md` and `trace/events.jsonl` — UTC-timestamped work log and sanitized event trace.

Run (Python 3.10+, zero third-party packages, zero network):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```
