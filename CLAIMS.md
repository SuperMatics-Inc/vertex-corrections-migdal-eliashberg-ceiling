# CLAIMS.md, readable revision of version 3.0.0

Statement-to-record map for the readable manuscript. The manuscript is `paper/main.tex` (SHA-256
`682f0a4cb87f2cdec18ae00e7e4d7e4ccf85d452a0e85506381396435915e924`, 113606 bytes) and its PDF is
`paper/main.pdf` (SHA-256 `8990d637de5e932f19fb2e7c0b1f2341b7747e65f45b043615de295b3c443123`, 320256 bytes,
30 pages). For the earlier claim map, see the version 2 tag `v2.0.1`. The certificate record cited below is
`records/R7-flat-sheet-certificate/`; the hash of each file in it is in [BUILD.md](BUILD.md#3-record-r7-unchanged).

Labels have the same meaning as in the released versions:
- **PROVED**: a complete analytic proof that has passed the independent review recorded with the supplementary
  material, or an exact rational argument.
- **CERTIFIED**: a finite arithmetic enclosure, exact rational or interval, decided on endpoints.
- **CERTIFIED (padded binary64)**: a floating-point bound with an explicit forward-error bound, evaluated in
  IEEE 754 binary64 with round-to-nearest under stated accuracy assumptions.
- **NUMERICAL**: a computed value without such an enclosure.
- **OPEN**: a statement not established.

In the readable PDF, `thm:C` is Theorem 3.1 in Section 3 (page 5). Its finite model and symmetry proof are Definition C.6 and Proposition C.7 in Appendix C.4; the proof sketch is in Appendix E.8 and the reproduction notes are in Appendix F. The record calls the theorem "Theorem C"; the manuscript cites it by `\ref`.

## 0. How to use the map

Rows C1 to C8 and the open-problem rows of the version 2 map still identify their supporting records. Find the statements in `paper/main.tex` by label rather than by the old line numbers. [Statement corrections](CHANGES-READABLE.md#statement-corrections) records the limited errata against the version 3 deposit; no evidence grade changes.

## 1. New statements of version 3

| claim | label | record and evidence | where in `main.tex` |
| :-- | :-- | :-- | :-- |
| **D1** Finite two-flat-sheet model: momenta, dispersion, underlying band with $A=1$, $N_0=1/2$, zero-based frequency arrays $\omega_n=2(n-N_w)+1$ for $n=0,\dots,M-1$, $M=2N_w$, $\tau=\eta C_\infty\sqrt{\lambda}m$, $K(d)=m^2/(m^2+(2\pi\tau d)^2)$, $g_{\rm RB}=2\lambda\tau$, $C_X=(2\lambda\tau/N_k)^2$, the map $\Phi$, and the linearised operator $B$ in the az gauge. | definition (no label of proof) | R7. `CERT.md:84-118` (section 2), transcription of `solve_finite_m_lattice`; fidelity checks `CERT.md:283-292` ($\Phi$ vs the FFT map $8.89\cdot10^{-17}$/$7.51\cdot10^{-17}$, $B$ vs `apply_full` $6.66\cdot10^{-16}$/$4.44\cdot10^{-16}$, both NUMERICAL) | `def:cert` |
| **P1** $B(\Sigma)=B(\Sigma)^{\mathsf T}$ for every $\Sigma\in\mathbb C^{M\times N_k}$ at which the propagators are finite, with no symmetry assumed on $\Sigma$; consequently a Rayleigh quotient of a fixed vector bounds $\lambda_{\max}(B)$ from below. | PROVED | R7. `CERT.md:119-140` (Proposition 1, proof); sanity check (NUMERICAL) `CERT.md:138-140`, $5.55\cdot10^{-17}$ on non-inversion-even perturbations | `prop:sym` and proof |
| **C9a (N)** Fixed point. $\Phi$ has exactly one fixed point in the sup-norm ball of radius $\rho=10^{-12}$ around $\Sigma_0$, with $\|\Sigma^\star-\Sigma_0\|_\infty\le5.83329104641\cdot10^{-17}$ ($m=1/100$) and $\le3.63702630192\cdot10^{-17}$ ($m=1/200$), from $r\le5.83329104451\cdot10^{-17}$, $k\le3.25923499198\cdot10^{-10}$ and $r\le3.63702630028\cdot10^{-17}$, $k\le4.50507433578\cdot10^{-10}$ with $r+k\rho\le\rho$, $k<1$. The contraction uses an exactly lifted binary64 approximate inverse; no contraction of $\Phi$ is asserted. | CERTIFIED | R7. `CERT.md:39-47` (statement), `:223-234` and `:238-248` (bounds tables), `cert_main.log`, `cert_m200.log`, `cert_default.log` | `thm:C` (N), `eq:certN` |
| **C9b (K)** Crossing on the whole box: $\lambda_{\max}(B(\Sigma))\ge1.00579751250$ at $m=1/100$ and $\ge1.01993371122$ at $m=1/200$ for every $\Sigma\in\mathrm{Box}(\Sigma_0,\rho)$, i.e. $\ge1+\theta$ with $\theta=5\cdot10^{-3}$, clearing $1+\theta$ by at least $7.97512500371\cdot10^{-4}$ and $1.49337112263\cdot10^{-2}$, hence exceeding unity by at least $5.7975125\cdot10^{-3}$ and $1.993371122\cdot10^{-2}$. | CERTIFIED, by the symmetric Rayleigh quotient on the box with P1 | R7. `CERT.md:49-55` (statement), `:168-178` (method), `:179-182` (precision replay); margins are `bound - 1 - theta` as printed by `cert.py:784-785` | `thm:C` (K), `eq:certK` |
| **C9c (S)** Second checker: an independently written program with its own transcription and 160-bit MPFR directed-rounding intervals reproduces (N) for both $N_k=24$ models ($r\le1.43466873225\cdot10^{-16}$, $k\le1.53363171691\cdot10^{-9}$ at $m=1/100$; $r\le1.00667718670\cdot10^{-16}$, $k\le2.06306136514\cdot10^{-9}$ at $m=1/200$). Its Rayleigh lower bounds are $1.00579751243$ and $1.01993371112$, respectively. Separately, the auxiliary $N_k=8$, $m=1/100$ check gives the lower bound $1.03881800695$. | CERTIFIED: two interval programs for each $N_k=24$ model; second checker only for the auxiliary $N_k=8$ result | R7. `CERT.md:65-78`, `independent_nk24.log`, `independent_nk24_m200_rerun.log` (`[J] PASS`, `exit=0`, 2020.8 s), and `independent_nk8.log`. The first $m=1/200$ attempt (`independent_nk24_m200.log`) stopped before completing the Rayleigh bound. | `thm:C` (S) |
| **C9d (V)** The pure-rainbow column of the same lattices gives $\lambda_{\rm ME}=0.980079149$ ($m=1/100$) and $0.994520242$ ($m=1/200$), both below unity numerically. No certified upper bound on $\lambda_{\rm ME}$ is computed. | NUMERICAL, explicitly not certified | R7. `CERT.md:57-63`, `RESULT.md` section 2 (marked NUMERICAL), values from `records/R6-flat-sheet/verify_1d_counterexample.py::solve_finite_m_lattice`; `CERT.md:283-292` last column | `thm:C` (V), `fig:crossing` |
| **C9e** Guard and refusal record: box guard (radii $\ge\rho/2$), constant guard (no radius-0 certified coupling), endpoint decisions everywhere, one guard for the pole-free strip ($\min\lvert\mathrm{Im}\,(i\omega_n\nu-\xi-\Sigma)\rvert\ge0.0565776818037$ and $\ge0.0384152648904$), ten broken variants refused with exit 1, and both bounds reproduced at 400 bits. | CERTIFIED (guards); the pole distances are certified, the mutant and precision replays are exit-code evidence | R7. `CERT.md:142-193` (method), `:194-218` (mutants), `:219-282` (all bounds), `:320-362` (commands and exit codes), `mutants/*.log`, `cert_prec400.log`, `cert_prec400_m200.log` | `sec:certified`, `sec:verification` |
| **C9f** Varying one parameter at a time ($N_k=48$, $N_k=64$, $N_w=16$, $\lambda=6$, $m=2/100$, $m=1/400$) gives binary64 diagnostics, not enclosures. At $m=2/100$ the top eigenvalue is $0.9969667561$, below unity. At $m=1/400$ it is $1.0681283523$, but rainbow alone is already above unity at $1.0254$, so this point does not isolate the vertex effect. | NUMERICAL | R7. `CERT.md:307-316`, `ladder.log` | `sec:certified`, Adjacent parameter settings |
| **C9g** Theorem 3.1 concerns the finite discretised model, not the continuum operator; it carries no Matsubara tail, is not a measured $T_c$, and does not decide charge stability. The static charge diagnostic is an RPA result, not a comparison of the pairing and charge onset temperatures or a ground-state claim. | statement of scope | R7. `CERT.md:7-8`, `:296-318`; R6 charge diagnostic in `rem:cdw` | `sec:certified`, scope; `rem:cdw` |

## 2. Changed status of existing statements

| statement | version 2 | version 3 | evidence |
|---|---|---|---|
| `prob:flatcert`, Gap 1 (fixed-point defect) | OPEN at every truncation, with the phase-blind supremum norm of the Jacobian at about $2.96$ blocking a contracted remainder bound | closed at $N_k=24$, $N_w=12$, $m=1/100$ and $m=1/200$, where the inversion of $I-DF$ is in $576$ dimensions (C9a); still OPEN at the truncations of `prop:flatcert` (dimension of order $10^5$) | `CERT.md:39-47`, `:296-318`; `thm:C`, `prob:flatcert` |
| `prob:flatcert`, Gap 2 (Matsubara tail) | OPEN | OPEN, unchanged | `CERT.md:302` |
| `prob:flatcert`, Gap 3 (continuum and adiabatic limits) | OPEN | OPEN, unchanged | `CERT.md:303` |
| `prop:flatcert` (padded binary64 lower bounds) | CERTIFIED (padded binary64) at $(\lambda,m)=(6,0.008)$, $N_k=2050$ and $(8,0.005)$, $N_k=3074$ | unchanged label and numbers; keeps its scope | `prop:flatcert` |
| `prop:flatcross` (crossing of the scaling limit) | NUMERICAL | NUMERICAL, unchanged | `prop:flatcross` |

## 3. Carried forward

The remaining statement labels and record assignments of versions 1 and 2 carry forward. These include the flat-sheet scaling limit (PROVED, R6), the numerical crossing of that limit (NUMERICAL, R6), the padded binary64 bounds (CERTIFIED (padded binary64), R6), the CDW caveat (NUMERICAL scope restriction, R6), coarea and the layer-cake reduction (PROVED with CERTIFIED constants, R6), the all-$x$ Young-ball closure and the small-$x$ curved-surface window (PROVED, R6). Record labels R0 to R6 are unchanged; R7 is the finite-model certificate.

## 4. Claims the manuscript does not make

- **(V) is not a certified separation.** No certified upper bound on $\lambda_{\rm ME}$ exists; the comparison of
  the full kernel with the rainbow column is a binary64 `eigsh` comparison on the same lattices.
- **No continuum claim.** The certificate is at fixed $N_k=24$, $N_w=12$; the $N_k=48,64$ and $N_w=16$ values are
  binary64 diagnostics and the Matsubara tail has no enclosure.
- **No material claim.** No measured $T_c$, no material prediction, and no statement that the vertex correction
  lifts a ceiling for any physical system. The band is nested, and the static charge response indicates that the
  chain and Peierls channels compete.
- **No theorem beyond the record.** The number of checkers, the refusal of the ten variants, the 400-bit replay
  and the two checker programs of the $m=1/200$ crossing stage are reported exactly as they stand in `CERT.md`.

## 5. Policy checks of this version

- Byline: Davis Rens, SuperMatics Inc., `davisrens@gmail.com`, ORCID 0000-0001-5839-5197.
- The peer-review and AI disclosure text in "Supporting material and data availability" is byte-identical to the deposit source.
- The title block links the version 3 deposits `10.5281/zenodo.24415577` and `10.5281/zenodo.24415572` and the earlier version 2 records. The data-availability paragraph retains the version 2 DOI references `10.5281/zenodo.24410274` and `10.5281/zenodo.24410273`; the rebuilt PDF is not the DOI deposit.
- `BUILD.md` records the bytes of the rebuilt files and the unchanged R7 record; `MANIFEST.sha256` and `ADMITTED.sha256` pin the tree.
