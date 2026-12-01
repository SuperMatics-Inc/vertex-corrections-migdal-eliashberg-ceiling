# Vertex corrections and the Migdal-Eliashberg ceiling: a geometric dichotomy between nested and curved Fermi surfaces
Research record: [Vertex corrections and the Migdal-Eliashberg ceiling: a geometric dichotomy between nested and curved Fermi surfaces](https://supermatics.io/research/vertex-corrections-migdal-eliashberg-ceiling).

Davis Rens  
SuperMatics Inc.  
[ORCID 0000-0001-5839-5197](https://orcid.org/0000-0001-5839-5197)  
Version 3.0.0 (readable manuscript revision)

The first crossed phonon correction need not fade away on nested Fermi sheets, even when phonon energies are small compared with the bandwidth. At two specified points of a finite nested model, a ball-arithmetic certificate encloses a normal-state solution and puts the top pairing eigenvalue above one at the scalar reference temperature. On smooth, strictly convex energy surfaces with nondegenerate tangencies, the crossed form instead vanishes relative to the positive reference form `Q_0[y] = integral omega_p Q_p |y_p|^2` at small temperature relative to bandwidth and fixed finite coupling and bounded transfer weight. Here `p` indexes momentum and bare Matsubara frequency `omega_p`, `Q_p` is minus the imaginary part of the dressed normal propagator, and `y` is an even-frequency singlet, inversion-even pairing trial rescaled by dividing by the dressed width. This estimate assumes an existing sign-preserving normal branch with controlled widths and shifts. It is not a scalar onset bound by itself. Neither result predicts a material transition temperature or decides which instability wins.

![Top pairing eigenvalue at the scalar reference temperature: two certified lower bounds exceed one; the corresponding rainbow-only values are numerical estimates below one.](paper/figures/finite-crossing.png)

The chart uses the stored rainbow estimates and certified Rayleigh lower bounds in [`cert_default.log`](records/R7-flat-sheet-certificate/cert_default.log). The two columns of evidence are not a certified separation: no enclosure bounds the rainbow-only eigenvalue from above.

| Result | Conditions | Evidence |
| :-- | :-- | :-- |
| One local fixed point at each parameter point; the top pairing eigenvalue is at least 1.00579751250 and 1.01993371122, respectively | Finite two-flat-sheet model; `W = A = 1`, constant Einstein transfer, `N_k = 24`, `N_w = 12` (576 complex unknowns), `lambda = 8`, `T/T_ceil = 1`, `mu_0 = -2/5`, and `m = 1/100` or `1/200`. Uniqueness in the sup-norm ball of radius `10^-12` about the exactly lifted candidate; eigenvalue bound throughout the enclosing box of that radius in each real and imaginary coordinate. No tail or continuum bound. | **CERTIFIED**, Theorem 3.1 (N, K) |
| The crossed form vanishes relative to the positive reference form `Q_0[y]` | Even-frequency singlet, inversion-even trials. Small `x = pi k_B T/W` at fixed finite coupling and bounded transfer weight. Compact inversion-even twice differentiable band in dimension at least two, bounded density of states with positive finite Fermi-level value, nonzero collar velocity bounded below, bounded collar Hessian, finitely many strictly convex smooth collar components with uniformly positive curvature and nondegenerate relative curvature where distinct components have parallel or antiparallel normals. Nonnegative momentum- and frequency-even bounded transfer; existing sign-preserving branch with widths at least `c_0` times the bare widths (`0 < c_0 <= 1`) and real shift at most a constant times `pi k_B T`, possibly multiplied by `1 + log_+(1/x)`. | **PROVED**, Theorem D.4(2), crossed-form bound |
| Onsets about 0.89%, 4.56% and 6.51% above the scalar reference | One-dimensional band or parallel sheets in the scaling limit `m -> 0` at fixed coupling, positive temperature ratio and fixed interior chemical potential with `4 k_F` not a multiple of `2 pi`; flat DOS and constant Einstein transfer. Couplings 4, 6 and 8. Symmetrically weighted uniform rescaled energy grid on the even subspace with one analytical tail per frequency. Monotone coupling continuation at `T/T_ceil = 1` over seven discretizations, with principal grids `(16,240,481)` and `(24,180,361)`. Richardson extrapolation is first order in inverse energy cutoff and second order in grid spacing and inverse Matsubara count. Onset ratios use `(16,180,361)` (positive frequencies, energy cutoff, grid size). Same-grid rainbow values are below unity numerically, not by enclosure. No continuum or charge-stability certificate. | **NUMERICAL**, Proposition C.4 |

Paper DOI: <https://doi.org/10.5281/zenodo.24415577>  
Supplementary records DOI: <https://doi.org/10.5281/zenodo.24415572>  
Previous version: paper <https://doi.org/10.5281/zenodo.24410274>, records <https://doi.org/10.5281/zenodo.24410273>  
First version: <https://doi.org/10.5281/zenodo.24407163>  
Source: <https://github.com/SuperMatics-Inc/vertex-corrections-migdal-eliashberg-ceiling>

This repository accompanies the preprint *Vertex corrections and the Migdal-Eliashberg ceiling: a geometric dichotomy between nested and curved Fermi surfaces*. The manuscript and bibliography are in `paper/`; [`CLAIMS.md`](CLAIMS.md) maps statements to records, and [`BUILD.md`](BUILD.md) gives build instructions and file hashes. Records R0 to R7 are under `records/`. `MANIFEST.sha256` and `ADMITTED.sha256` pin the same tree files, excluding the two inventories themselves.

The DOIs above identify the deposited version 3 manuscript and supplement, not the rebuilt PDF in this repository. Its title block links the deposit and the earlier version 2 records; the data-availability statement retains its original DOI references.

The [readable PDF](paper/main.pdf) is 30 pages (320256 bytes), SHA-256 `8990d637de5e932f19fb2e7c0b1f2341b7747e65f45b043615de295b3c443123`.

## Mathematical scope

For the phonon-only scalar Migdal-Eliashberg (ME) equations on the positive reflected normal branches specified in the paper, the linear onset obeys the sharp ceiling `k_B T_lin < C_inf sqrt(A M)`, where `A` is the relative height of the electronic density of states, `M` is the phonon spectral moment, and `C_inf` rounds to `0.18272624777232952` (R0). With the first crossed skeleton included, the comparison depends on the Fermi-surface geometry.

- **PROVED (R6, flat-sheet limit).** On a one-dimensional band, and on the parallel flat sheets of a two-dimensional band, the first crossed skeleton has an `O(1)` limit as `Omega_max/W -> 0` at fixed coupling. Three of the four sheet combinations satisfy linear energy conservation and the fourth is separated by the full bandwidth, so the two crossed channels reduce to the exact Cauchy residues `I_1` and `I_23` and the correction does not vanish as `m -> 0` (`records/R6-flat-sheet/`).
- **NUMERICAL, with Rayleigh lower bounds CERTIFIED (padded binary64) at two fixed parameters (R6).** The linearized pairing operator of that limit is self-adjoint, and after Richardson extrapolation its top eigenvalue is `1.004245`, `1.013678`, `1.014628` at `lambda = 4, 6, 8`, so the linear onset lies `0.9%` to `6.5%` above the ceiling. The crossing itself is numerical: there is no enclosure of the continuum operator. At fixed discretization and fixed numerical normal solution, the Rayleigh quotients bound the matrix of the computed branch from below by `1.0090706553` at `(lambda, m) = (6, 0.008)` and `1.0123025473` at `(8, 0.005)`, with an explicit forward-error bound and a 50-digit interval cross-check.
- **CERTIFIED at two discretization points (R7).** At `N_k = 24`, `N_w = 12`, `lambda = 8`, `eta = 1`, `mu_0 = -2/5` and phonon-mass ratio `m = 1/100` or `m = 1/200`, ball arithmetic proves that the normal-state map of the finite two-flat-sheet model has exactly one fixed point in the sup-norm ball of radius `10^-12` around the numerical solution, with distance to the candidate at most `5.83329104641e-17` or `3.63702630192e-17` and contraction constant of the preconditioned map at most `3.25923499198e-10` or `4.50507433578e-10`, and that the linearized gap operator is symmetric and exceeds unity over the whole enclosing box, by at least `5.7975125e-3` or `1.993371122e-2`. Ten deliberately broken variants of the certificate exit 1, both bounds are reproduced at 400-bit precision, and a separately written second checker with its own transcription and its own 160-bit interval arithmetic reproduces the fixed point and the crossing for both models (`records/R7-flat-sheet-certificate/`, Theorem 3.1 of the paper). The statement concerns the finite discretized equations: it carries no Matsubara tail, no continuum or adiabatic limit, and no material claim.
- **PROVED (R6, curved Fermi surfaces).** The coarea and layer-cake estimates bound the crossed form relative to `Q_0` under the hypotheses in the table. For `nu = pi k_B T` and real shift `Delta_R = O(nu)`, the bound is of order `x (1 + log_+(1/x))^4` in `d = 2` and `x (1 + log_+(1/x))^3` in `d >= 3`. A log-growing bound on `Delta_R/nu` can add up to three logarithmic powers. The relative bound does not by itself give an onset bound. The symmetric scalar-ceiling comparison additionally requires constant transfer `V_j = K_j/N_0`, an even DOS, and `O(nu L_X)` closeness to the purely imaginary rainbow solution, where `L_X` is the overlap bound in Theorem D.4(2).
- The results of versions 1 and 2 remain: an explicit inflation for a local flat band (R1), stability above an inflated threshold in the spherical window (R3), an onset bound strictly below the ceiling for `A lambda <= 1/26^2` (R3), continuum estimates and finite arithmetic certificates for the spherical Einstein model at `1/9 <= lambda <= 2` (R4), and three grid-refined numerical pairing roots in a finite lattice (R5).

For the nested band, the computed static `2 k_F` charge diagnostic `rpa_2kF` ranges from `8.41` to `10.37` at `lambda = 6, 8` and `m = 0.005` to `0.012`. Values above one indicate an instability in the static random-phase approximation. They do not establish which instability occurs first or which state is the physical ground state.

Every result is a statement about the stated model. Bounds are on the linear onset `T_lin` (or, in the lattice record, on a pairing onset `T_pair`), never on a measured critical temperature, and no material is claimed to be a superconductor. The finite certificates are exact rational, interval, ball or padded binary64 calculations under the elementary-operation accuracy assumptions stated in the records; the analytic arguments are proved on paper.

Open problems include intermediate `x` at `lambda >= 1/9` without spherical symmetry, existence of the normal branch without particle-hole symmetry, end-to-end certification at the grid sizes used for the padded-binary64 Rayleigh bounds, control of the Matsubara tail, the continuum and `m -> 0` limits, and degenerate tangencies or inflections.

**Erratum to version 3 (intermediate-temperature open problem).** The small-`x` bound in Theorem D.4(2) controls the crossed form relative to `Q_0` under its hypotheses, on an existing sign-preserving branch with controlled widths and real shifts. This bound does not establish branch existence or a general scalar ceiling. General branch existence and the uncovered intermediate-`x` region remain open.

## Records

| Record | Directory | Contents |
| :-- | :-- | :-- |
| R0 | `records/R0-scalar-ceiling/` | Scalar ceiling replay: interval enclosures of the model critical temperatures from two independent certificate implementations, the certified endpoint `0.1827262477723295176168720`, and guarded mutants. |
| R1 | `records/R1-local-skeleton/` | Inflated comparison for the local crossed skeleton, exact rational algebra replay with mutants, and the Lean 4 core. |
| R2 | `records/R2-signed-form/` | Signed momentum-resolved crossed form, exact Nambu interpolation and forward-margin guards with mutants, and Lean 4 sources for the finite algebra. |
| R3 | `records/R3-onset/` | Spherical onset estimates: signed fold totals, variance absorption, the Young ball and overlap bounds, and guarded mutants. |
| R4 | `records/R4-gap-grid/` | Spherical Einstein gap and grid: static and radial fixtures, the finite-grid enclosures, the receipt audit of the 28-node momentum-dependent set, and recorded logs. |
| R5 | `records/R5-lattice/` | Source of the finite-DOS lattice calculation behind the three numerical pairing roots. This record is numerical, has no enclosure, and its multi-hour sweeps are not rerun here. |
| R6 | `records/R6-flat-sheet/` | Flat-sheet scaling limit and crossing, the finite-`m` Rayleigh lower bounds with their forward-error bound, the curved-surface coarea and layer-cake lemmas with Theorem 2, the CDW caveat, the replay of the CERTIFIED constants with four rejected formula mutants, and the captured log of the flat-sheet solver. |
| R7 | `records/R7-flat-sheet-certificate/` | Ball-arithmetic certificate for the finite two-flat-sheet model: the transcribed model and the symmetry proposition, the fixed-point and crossing enclosures for both parameter sets, ten refused variants, the 400-bit replays, the second checker with its own interval arithmetic and its captured runs, the ladder diagnostics, and their logs. |

CI runs `review/independent_checks.py` for R2, R3 and R4. R4 also ships historical `review/phase2_checks.py` and `review/phase3_checks.py`, which CI does not schedule.

## Replay

The replays of R0 to R6 use Python 3.12 with pinned dependencies: `numpy==2.5.5`, `scipy==1.18.1`, `sympy==1.14.0`, `mpmath==1.3.0`, `python-flint`. The certificate of R7 uses Python 3.13 with `mpmath==1.4.1`, `numpy==2.5.5`, `scipy==1.18.1`, `python-flint==0.9.0` and `gmpy2==2.3.2`. From the repository root:

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 sympy==1.14.0 mpmath==1.3.0 python-flint
(cd records/R0-scalar-ceiling && python -B replay.py)
(cd records/R1-local-skeleton && python -B check_exact.py)
(cd records/R2-signed-form && python -B replay_form.py && python -B replay_bounds.py)
(cd records/R2-signed-form/review && python -B independent_checks.py)
(cd records/R3-onset && python -B replay.py)
(cd records/R3-onset/review && python -B independent_checks.py)
(cd records/R4-gap-grid && python -B replay.py && python -B finite_check.py && python -B radial_check.py && python -B finite.py --published && python -B grid_receipts.py logs)
(cd records/R4-gap-grid/review && python -B independent_checks.py)
(cd records/R6-flat-sheet && python -B replay.py)
(
  set -e
  cd records/R6-flat-sheet
  for m in layer_cake_factor u_floor residue_sign no_decay; do
    if output=$(python -B replay.py --mutate "$m" 2>&1); then
      echo "mutant $m was accepted" >&2
      exit 1
    fi
    printf '%s\n' "$output" | grep -q 'AssertionError'
    echo "mutant $m refused"
  done
)
```

Each unmutated replay exits 0 when its fixtures pass. `records/R6-flat-sheet/replay.py` certifies the Lemma 2 and Theorem 2(1) constants and the exact flat-sheet overlap ratio `9/4` in exact rational and 60-digit directed-rounding interval arithmetic and cross-checks the bare crossed residue `I_1` and circle strip-overlap decay numerically. A formula mutant passes the refusal check only if the run exits nonzero and its output contains `AssertionError`.

The flat-sheet solver `records/R6-flat-sheet/verify_1d_counterexample.py` is the long computation of R6: a full run takes about 8 minutes and its captured output is `records/R6-flat-sheet/verify_1d.log`. CI runs the solver and, separately, checks the captured log by SHA-256.

The certificate of R7 is short: with the five dependencies above,

```sh
(cd records/R7-flat-sheet-certificate && python -B cert.py)
(cd records/R7-flat-sheet-certificate && python -B independent.py --selftest)
(cd records/R7-flat-sheet-certificate && python -B independent.py --selftest-gap)
```

The default `cert.py` run decides both models in one process (about 77 s on the reference machine). Each of the ten R7 mutants must exit 1. The 400-bit replays double the working precision. To run the two long second checks from the repository root:

```sh
(cd records/R7-flat-sheet-certificate && python -B independent.py --Nk 24 --m 1/100)
(cd records/R7-flat-sheet-certificate && python -B independent.py --Nk 24 --m 1/200)
```

The receipts are under `records/R7-flat-sheet-certificate/`. For `m = 1/200`, use `independent_nk24_m200_rerun.log` (`[J] PASS`, `exit=0`, 2020.8 s); `independent_nk24_m200.log` stopped before completing the Rayleigh bound.

The stock `cert.py` invocation in a clean archive cannot find the optional R6 reference solver. This does not affect the certificate. To reproduce the separate numerical rainbow comparison, run from the archive root with NumPy and SciPy installed:

```sh
python -B - <<'PY'
import sys
sys.path.insert(0, 'records/R6-flat-sheet')
from verify_1d_counterexample import solve_finite_m_lattice

for m in (1/100, 1/200):
    result = solve_finite_m_lattice(lam=8.0, m_omega=m, eta=1.0, mu0=-0.4, N_k=24, N_w=12)
    print(f'{m:g}: {result["me"]:.9f}')
PY
```

Expected rainbow values, in mass order: `0.980079149` and `0.994520242`. These are binary64 values, not enclosures.

The replays check finite algebraic statements, exact rational identities, outward intervals and guarded mutants. They do not formalize the analytic arguments. The Lean 4 sources under `records/R1-local-skeleton/` and `records/R2-signed-form/lean/` cover the finite algebra only; the recorded toolchain is Lean 4.35 with Mathlib, and Lean is not installed in this repository's CI. The R5 lattice sources are included for completeness and are not run in CI, because their sweeps take hours.

CI (`.github/workflows/ci.yml`) verifies both inventories, runs the R0 to R4 replays listed above, the R6 replay and four refusal checks, the R6 flat-sheet solver, the default R7 certificate and both R7 second-checker self-tests. It applies public prose safeguards and builds the paper with Tectonic 0.17.0 at a fixed source date, failing on overfull boxes, undefined references or unresolved citations. The R7 job requires two certified outputs and two contraction passes. In `m = 1/100, 1/200` order, its fixed slack thresholds are Rayleigh lower endpoints at least `1.0057975124`, `1.0199337112`; minimum absolute imaginary denominators at least `0.056577681803`, `0.038415264890`; and fixed-point radii at most `5.834e-17`, `3.638e-17`. CI does not rerun the ten R7 mutants, 400-bit replays, or long second checks; their logs are pinned by hash.

## Readable manuscript and errata

- The version 3 deposit introduced record R7: the certificate program, the second checker, the ten refused variants, the 400-bit replays, the ladder diagnostics and their logs. The record bytes are unchanged here.
- Gap 1 of the open flat-sheet problem is closed at `N_k = 24`, `N_w = 12` for `m = 1/100` and `m = 1/200`; Gaps 2 and 3 remain open.
- Errata: the flat-sheet limit counts three of four channels per external sheet, restores the normalization powers of the Matsubara scale, and distinguishes the bare integral from its weighted summand and the frequency index from the phonon mass. The older factors at [`RIGOR.md:53`](records/R6-flat-sheet/RIGOR.md#L53) are historical typos in the pinned record. The finite model uses zero-based frequency indices and identifies the DOS of the underlying band. The symmetry proposition applies where the propagators are finite, and the ball certificate lifts the binary64 approximate inverse, not the exact inverse. A bounded effective DOS with an odd jump can give a logarithmic real shift; a smooth regular collar need not do so, and asymmetric branch existence remains open. The static charge diagnostic establishes neither a temperature ordering nor a physical ground state. No reported bound or evidence grade changes. See [the statement corrections](CHANGES-READABLE.md#statement-corrections) for the exact changes.

## Disclosure and review

AI agents generated the proofs, code and manuscript drafts under D. Rens' direction. Separate AI agents performed the independent reviews. This preprint has not been peer reviewed.

## Rights

The manuscript text and bibliography in `paper/` are distributed under CC-BY-4.0 through the paper record. The replay code, records and other software materials in this repository are distributed under Apache-2.0. The paper's license does not change the software license.
