# CLAIMS.md, readable revision of version 3.0.0

Statement-to-record map for the readable manuscript. The manuscript is `paper/main.tex` (SHA-256
`639b56a117bf44f287f75741fb8b4a0c04ad81fec0913c3552ab1bc0b8e682f4`, 113126 bytes) and its PDF is
`paper/main.pdf` (SHA-256 `ed8e421d6178247cbf0b7c37d5fe7ea6b86fa6a8a0e1c171fbc7592a75c4b45e`, 320283 bytes,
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

**C9 model and domains.** Rows C9a to C9d use Definition C.6 with $W=A=1$, $N_0=1/2$, momentum-independent Einstein transfer, $N_k=24$, $N_w=12$, $M=24$, $D=576$, $\lambda=8$, $\eta=1$, $\mu_0=-2/5$, and $m\in\{1/100,1/200\}$ unless an auxiliary grid is explicitly named. The R7 candidate $\Sigma_0$ for each point is lifted exactly. The normal fixed point is unique in the closed sup-norm ball of radius $\rho=10^{-12}$; the Rayleigh bound holds on the enclosing closed box with radius $\rho$ in every real and imaginary coordinate and uses $\theta=5\cdot10^{-3}$. The auxiliary run uses only the second checker, at $N_k=8$ ($D=192$), $m=1/100$ and its corresponding candidate; that log records both the local fixed-point enclosure and the Rayleigh bound.

| claim | label | record and evidence | where in `main.tex` |
| :-- | :-- | :-- | :-- |
| **D1** Finite two-flat-sheet model: $W=1$, momenta, dispersion, underlying band with $A=1$, $N_0=1/2$, zero-based frequency arrays $\omega_n=2(n-N_w)+1$ for $n=0,\dots,M-1$, $M=2N_w$, $\tau=\eta C_\infty\sqrt{\lambda}m$, $K(d)=m^2/(m^2+(2\pi\tau d)^2)$, $g_{\rm RB}=2\lambda\tau$, $C_X=(2\lambda\tau/N_k)^2$, the map $\Phi$, and the linearised operator $B$ in the az gauge. | definition (no label of proof) | R7. `CERT.md:84-118` (section 2), transcription of `solve_finite_m_lattice`; fidelity checks `CERT.md:283-292` ($\Phi$ vs the FFT map $8.89\cdot10^{-17}$/$7.51\cdot10^{-17}$, $B$ vs `apply_full` $6.66\cdot10^{-16}$/$4.44\cdot10^{-16}$, both NUMERICAL) | `def:cert` |
| **P1** $B(\Sigma)=B(\Sigma)^{\mathsf T}$ for every $\Sigma\in\mathbb C^{M\times N_k}$ at which the propagators are finite, with no symmetry assumed on $\Sigma$; consequently a Rayleigh quotient of a fixed nonzero real vector bounds $\lambda_{\max}(B)$ from below. | PROVED | R7. `CERT.md:119-140` (Proposition 1, proof); sanity check (NUMERICAL) `CERT.md:138-140`, $5.55\cdot10^{-17}$ on non-inversion-even perturbations | `prop:sym` and proof |
| **C9a (N)** Fixed point. $\Phi$ has exactly one fixed point in the sup-norm ball of radius $\rho=10^{-12}$ around $\Sigma_0$, with $\|\Sigma^\star-\Sigma_0\|_\infty\le5.83329104641\cdot10^{-17}$ ($m=1/100$) and $\le3.63702630192\cdot10^{-17}$ ($m=1/200$), from $r\le5.83329104451\cdot10^{-17}$, $k\le3.25923499198\cdot10^{-10}$ and $r\le3.63702630028\cdot10^{-17}$, $k\le4.50507433578\cdot10^{-10}$ with $r+k\rho\le\rho$, $k<1$. The contraction uses an exactly lifted binary64 approximate inverse; no contraction of $\Phi$ is asserted. | CERTIFIED | R7. `CERT.md:39-47` (statement), `:223-234` and `:238-248` (bounds tables), `cert_main.log`, `cert_m200.log`, `cert_default.log` | `thm:C` (N), `eq:certN` |
| **C9b (K)** Crossing on the whole box: $\lambda_{\max}(B(\Sigma))\ge1.00579751250$ at $m=1/100$ and $\ge1.01993371122$ at $m=1/200$ for every $\Sigma\in\mathrm{Box}(\Sigma_0,\rho)$, i.e. $\ge1+\theta$ with $\theta=5\cdot10^{-3}$, clearing $1+\theta$ by at least $7.97512500371\cdot10^{-4}$ and $1.49337112263\cdot10^{-2}$, hence exceeding unity by at least $5.7975125\cdot10^{-3}$ and $1.993371122\cdot10^{-2}$. | CERTIFIED, by the symmetric Rayleigh quotient on the box with P1 | R7. `CERT.md:49-55` (statement), `:168-178` (method), `:179-182` (precision replay); margins are `bound - 1 - theta` as printed by `cert.py:784-785` | `thm:C` (K), `eq:certK` |
| **C9c (S)** Second checker: an independently written program with its own transcription and 160-bit MPFR directed-rounding intervals reproduces (N) for both $N_k=24$ models ($r\le1.43466873225\cdot10^{-16}$, $k\le1.53363171691\cdot10^{-9}$ at $m=1/100$; $r\le1.00667718670\cdot10^{-16}$, $k\le2.06306136514\cdot10^{-9}$ at $m=1/200$). Its Rayleigh lower bounds are $1.00579751243$ and $1.01993371112$, respectively. Separately, the auxiliary $N_k=8$, $m=1/100$ check gives the lower bound $1.03881800695$. | CERTIFIED: two interval programs for each $N_k=24$ model; second checker only for the auxiliary $N_k=8$ result | R7. `CERT.md:65-78`, `independent_nk24.log`, `independent_nk24_m200_rerun.log` (`[J] PASS`, `exit=0`, 2020.8 s), and `independent_nk8.log`. The first $m=1/200$ attempt (`independent_nk24_m200.log`) stopped before completing the Rayleigh bound. | `thm:C` (S) |
| **C9d (V)** The pure-rainbow column of the same lattices gives $\lambda_{\rm ME}=0.980079149$ ($m=1/100$) and $0.994520242$ ($m=1/200$), both below unity numerically. No certified upper bound on $\lambda_{\rm ME}$ is computed. | NUMERICAL, explicitly not certified | R7. `CERT.md:57-63`, `RESULT.md` section 2 (marked NUMERICAL), values from `records/R6-flat-sheet/verify_1d_counterexample.py::solve_finite_m_lattice`; `CERT.md:283-292` last column | `thm:C` (V), `fig:crossing` |
| **C9e** In the two C9 models, the box guard checks component radii against $\rho/2$, the coupling guard checks positive radii, and the default log reports pole-free denominator bounds $\min\lvert\mathrm{Im}\,(i\omega_n\nu-\xi-\Sigma)\rvert\ge0.0565776818037$ and $\ge0.0384152648904$, respectively, over the boxes. The two 400-bit runs report `CERTIFIED` with the same printed Rayleigh endpoints, $r$ and $k$ bounds and fixed-point radii as the default 200-bit run. All ten mutants report `FAILED`: five Rayleigh tests (the no-vertex run also names reference mismatch and the constant guard), three sufficient containment tests, one box guard and one constant guard. A refusal does not prove an eigenvalue upper bound or noncontainment. | CERTIFIED for the pole distances; the precision and refusal outcomes are log and exit-code evidence (0 for each 400-bit run, 1 for each mutant) | R7. `cert_default.log`, `cert_prec400.log`, `cert_prec400_m200.log`, `mutants/*.log`, `CERT.md` sections 3, 4 and 8 | `sec:certified`, `sec:verification` |
| **C9f** The ladder changes one parameter at a time from C9 at $m=1/100$: $N_k=48$, $N_k=64$, $N_w=16$, $\lambda=6$, $m=2/100$, or $m=1/400$. The numerical threshold test fails at $m=2/100$, with top eigenvalue estimate $0.9969667561$. At $m=1/400$ it reports estimates above one for both the full and rainbow kernels ($1.0681283523$ and $1.025402255$), so that numerical comparison does not isolate a crossing due to the vertex. | NUMERICAL, not enclosures | R7. `ladder.log` | `sec:certified`, Adjacent parameter settings |
| **C9g** Theorem 3.1 gives a local fixed point and a pairing crossing in the stated finite model. It does not enclose a Matsubara tail or the continuum operator, establish a physical transition temperature, or decide charge stability. The static charge diagnostic is a numerical RPA result, not a comparison of the pairing and charge onset temperatures or a ground-state claim. | statement of scope | R7. `CERT.md:7-8`, `:296-318`; R6 charge diagnostic in `rem:cdw` | `sec:certified`, scope; `rem:cdw` |

## 2. Changed status of existing statements

| statement | version 2 | version 3 | evidence |
| :-- | :-- | :-- | :-- |
| `prob:flatcert`, Gap 1 (fixed-point defect) | OPEN at the two R6 truncations, with the phase-blind supremum norm of the Jacobian about $2.96$ | closed for the two finite C9a models described above, where the inverse approximation is in $576$ dimensions; still OPEN at the truncations of `prop:flatcert` (dimension of order $10^5$) | `CERT.md:39-47`, `:296-318`; `thm:C`, `prob:flatcert` |
| `prob:flatcert`, Gap 2 (Matsubara tail) | OPEN | OPEN, unchanged | `CERT.md:302` |
| `prob:flatcert`, Gap 3 (continuum and adiabatic limits) | OPEN | OPEN, unchanged | `CERT.md:303` |
| `prop:flatcert` (finite-sheet lower bounds) | CERTIFIED (padded binary64) for the symmetrized linearized pairing matrix at the computed normal solution on the periodic band of Definition C.1 at $\mu_0=-0.4W$, $\eta=1$, with $(\lambda,m,N_k,N_w)=(6,0.008,2050,12)$ or $(8,0.005,3074,12)$ | unchanged lower bounds $1.0090706553$, $1.0123025473$, respectively; no fixed-point, tail or continuum enclosure | `prop:flatcert`, R6 `verify_1d.log` |
| `prop:flatcross` (crossing of the scaling limit) | NUMERICAL on the periodic band of Definition C.1 or its two-dimensional parallel-sheet extension, with flat DOS ($A=1$, $N_0=1/(2W)$), constant Einstein transfer and scaling $m\to0$ at fixed $\lambda>0$, $\eta>0$, and $\mu_0$ with $\lvert\mu_0\rvert<W$ and $4k_F\notin2\pi\mathbb Z$. Uniform rescaled energy grid, symmetric weights in the even subspace and one lumped analytical tail per Matsubara frequency. | unchanged: monotone continuation in $\lambda$ at $\eta=1$ over seven discretizations; principal grids $(16,240,481)$ and $(24,180,361)$; fit powers $1/Y_{\max}$, $(\Delta y)^2$ and $1/N_w^2$; onset grid $(16,180,361)$ gives about $0.89\%$, $4.56\%$, $6.51\%$ excess at $\lambda=4,6,8$, respectively. Neither the onset nor the rainbow comparison is an enclosure. | `prop:flatcross`, R6 `verify_1d.log` |

## 3. Carried forward

The remaining statement labels and record assignments of versions 1 and 2 carry forward. The R6 flat-sheet scaling limit (`thm:flat`), coarea and layer-cake estimates (`lem:coarea`, `lem:layercake`), and all-$x$ Young-ball closure (`thm:curved`(1)) retain their stated hypotheses and evidence grades. The R6 charge result (`rem:cdw`) is a numerical RPA diagnostic. Record labels R0 to R6 are unchanged; R7 is the finite-model certificate.

**Curved-band small-$x$ result (PROVED, Theorem D.4(2)).** For even-frequency singlet, inversion-even trials, the crossed form vanishes relative to $Q_0$ as $x=\nu/W\to0$ with $\nu=\pi k_B T$ at fixed finite coupling and bounded $Av_{\max}\sum_jK_j$. The inversion-even dispersion is $C^2$ on a compact band domain in $d\ge2$ and takes values in $[-W,W]$. The DOS obeys $0<N_0=N(0)<\infty$ and $N(\xi)\le AN_0<\infty$; the transfer obeys $0\le V_j(\mathbf q)=V_j(-\mathbf q)=V_{-j}(\mathbf q)\le v_{\max}K_j/N_0$. In the collar $\lvert\xi\rvert\le\varepsilon_0$, require $\lvert\nabla\xi\rvert\ge v_{\min}>0$ and $\lvert D^2\xi\rvert\le M_2$. Every collar level is a finite union of smooth, strictly convex $C^2$ hypersurfaces with principal curvatures at least $\kappa_{\min}>0$ and $\det(\Pi_b\mp\Pi_c)\ne0$ at every parallel or antiparallel critical pair of distinct components. A sign-preserving branch must already exist, with $u_n(\mathbf k)\ge c_0\lvert\omega_n\rvert$ ($0<c_0\le1$) and $\lvert\operatorname{Re}\Sigma_n(\mathbf k)\rvert\le\Delta_R$. Allow $\Delta_R\le c_1\nu$ or $\Delta_R\le C_{\rm Re}\nu(1+\log_+(1/x))$; the second condition costs up to three logarithmic powers. This relative form bound proves neither branch existence nor a general scalar ceiling. The symmetric scalar comparison also needs $V_j=K_j/N_0$, an even DOS and $O(\nu L_X)$ closeness to the purely imaginary rainbow solution.

## 4. Claims the manuscript does not make

- **(V) is not a certified separation.** The full kernel has a certified Rayleigh lower bound above one; the
  rainbow-only values are binary64 `eigsh` estimates on the same lattices, not certified upper bounds.
- **No continuum claim.** The certificate is at fixed $N_k=24$, $N_w=12$; the $N_k=48,64$ and $N_w=16$ values are
  binary64 diagnostics and the Matsubara tail has no enclosure.
- **No material claim.** No measured $T_c$, no material prediction, and no statement that the vertex correction
  lifts a ceiling for any physical system. The band is nested, and the static charge response indicates that the
  chain and Peierls channels compete.
- **Refusals are not negative certificates.** See C9e for the failed tests in the ten mutant logs. The first
  independent $m=1/200$ run did not finish the Rayleigh stage; the rerun did (C9c).

## 5. Policy checks of this version

- Byline: Davis Rens, SuperMatics Inc., `davisrens@gmail.com`, ORCID 0000-0001-5839-5197.
- The peer-review and AI disclosure text in "Supporting material and data availability" is byte-identical to the deposit source.
- The title block links the version 3 deposits `10.5281/zenodo.24415577` and `10.5281/zenodo.24415572` and the earlier version 2 records. The data-availability paragraph retains the version 2 DOI references `10.5281/zenodo.24410274` and `10.5281/zenodo.24410273`; the rebuilt PDF is not the DOI deposit.
- `BUILD.md` records the bytes of the rebuilt files and the unchanged R7 record; `MANIFEST.sha256` and `ADMITTED.sha256` pin the tree.
