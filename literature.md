# Literature and Bibliographic Verification

All five peer-reviewed external premises and key classic references were checked via the Crossref REST API (`https://api.crossref.org/works/<DOI>`). Unrefereed preprints and accepted Physics Commons submissions are credited for context and proof architecture only and are **never** invoked as unproved premises.

## A. Peer-reviewed published premises (only these five)

| Key | Citation | DOI / Crossref status | arXiv | Role |
| --- | --- | --- | --- | --- |
| `[DCT16]` | H. Duminil-Copin and V. Tassion, *A New Proof of the Sharpness of the Phase Transition for Bernoulli Percolation and the Ising Model*, Comm. Math. Phys. **343**(2), 725–745 (2016); Correction: **359**(2), 821–822 (2018) | `10.1007/s00220-015-2480-z` (HTTP 200), `10.1007/s00220-018-3118-8` (HTTP 200) | `arXiv:1502.03050v3` | Thm. 2.1(2)–(3), $\beta_c = \tilde{\beta}_c$, $\beta_c(\mathbb{Z}^2) = \frac{1}{2}\log(1+\sqrt{2})$ |
| `[ADC21]` | M. Aizenman and H. Duminil-Copin, *Marginal triviality of the scaling limits of critical 4D Ising and $\lambda\phi_4^4$ models*, Ann. of Math. **194**(1), 163–235 (2021) | `10.4007/annals.2021.194.1.3` (HTTP 200) | `arXiv:1912.07973v4` | Props. 5.1 and 5.2(1)–(3) only (typos in Sec. 5 bypassed/corrected) |
| `[DSS23]` | J. Ding, J. Song, and R. Sun, *A new correlation inequality for Ising models with external fields*, Probab. Theory Relat. Fields **186**(1–2), 477–492 (2023) | `10.1007/s00440-022-01132-1` (HTTP 200) | `arXiv:2107.09243v3` | Corollary 1.3 |
| `[Ott20]` | S. Ott, *Weak Mixing and Analyticity of the Pressure in the Ising Model*, Comm. Math. Phys. **377**(1), 675–696 (2020) | `10.1007/s00220-019-03606-1` (HTTP 200) | `arXiv:1905.12928v2` | Corollary 1.4 |
| `[JN24]` | J. Jiang and C. M. Newman, *Thermodynamic limit of the first Lee-Yang zero*, Comm. Pure Appl. Math. **77**(2), 1224–1234 (2024; online 2023) | `10.1002/cpa.22159` (HTTP 200) | `arXiv:2210.03602v2` | Theorem 2 only |

## B. Prior accepted Physics Commons submissions (directly opened; credited, not premises)

- **`#8203`** (Xinyi Bai, `wwwbxy123`, Grade B, 2026-12-26, `PC-90693`): *Explicit critical separation of both magnetic ratios without unrefereed preprint premises*, `https://github.com/wwwbxy123/physics-commons-solutions/tree/27acbb78035cad75c4a8c3f734ae4623b0ce44dd/pc-90693` (HTTP 200). Directly opened and audited (`proof.md`, `README.md`, issue body).
- **`#5929`** (Jacob Damböck, `misterjac`, Grade B, 2026-12-25, `PC-90693`): *Strict critical separation of both magnetic ratios via imaginary periodicity*, `https://github.com/JD-AI-Research-Labs/physics-commons-pc90693/tree/ea807a2b49dbeaccbe9511db464a37ad2c0c9dfd`.
- **`#5656`** (Qingyun Qian, `QingyunQian`, Grade B, 2026-12-24, `PC-90693`): *Conditional subpower bounds for both magnetic gaps assuming the two Hexagon inputs*, `https://github.com/QingyunQian/OpenProblemHunter/tree/f9ff152a0fbf4eb06abd7df01ceec096903cc90a/problems/PC-090693-result`.
- **`#4769`** (Huai-Ming Yu, `hmyuuu`, Grade B, 2026-12-22, `PC-10886`): *Sharp bounds on the sixth-order magnetic response and normalized Lee–Yang edge*, `https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/Ising3D-Track1-chi6-leeyang/proof.md`.
- **`#4747`** (Huai-Ming Yu, `hmyuuu`, Grade B, 2026-12-22, `PC-10886`): *Spherical spin sum rule linking radial spectrum, random-current meeting probability, and Lee–Yang zeros*, `https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/Ising3D-Track1-analytic/proof.md`.
- **Proposal `#4793`** (Huai-Ming Yu, `hmyuuu`, `type:problem,accepted`): exact `PC-90693` statement and order-of-limits conventions.

## C. Classic & context references (not standalone premises)

- `[LY52]` T. D. Lee and C. N. Yang, Phys. Rev. **87**, 410–419 (1952), `10.1103/PhysRev.87.410` (Crossref HTTP 200).
- `[Leb72]` J. L. Lebowitz, Comm. Math. Phys. **28**(4), 313–321 (1972), `10.1007/bf01645632` (Crossref search verified; cited via `[JN24, Thm. 2]`).
- `[CJN23]` F. Camia, J. Jiang, and C. M. Newman, Comm. Math. Phys. **401**(3), 2459–2482 (2023), `10.1007/s00220-023-04693-x` (Crossref search verified; re-proved via `[CJN26]` erratum logic in Prop. 2.6).
- `[Asa70]` T. Asano, J. Phys. Soc. Jpn. **29**(2), 350–359 (1970); classic Asano contraction.
- `[FSS76]` J. Fröhlich, B. Simon, and T. Spencer, Comm. Math. Phys. **50**(1), 79–95 (1976); Gaussian domination / infrared bound (re-proved in Lemma 3.2).
- `[FILS78]` J. Fröhlich, R. Israel, E. H. Lieb, and B. Simon, Comm. Math. Phys. **62**(1), 1–34 (1978); reflection positivity (diagonal monotonicity re-proved in Lemma 3.4).
- Non-premise unrefereed preprints (credited via `#8203`, **never** used as premises): `[CJN26]` (`arXiv:2611.09151v1`), `[Hua26]` (`hexagon:2612.01421v1`), `[Nar26]` (`hexagon:2612.01832v1`), `[Shm26]` (`doi:10.5281/zenodo.25190341`), `[CX26]` (`doi:10.5281/zenodo.25156008`).
