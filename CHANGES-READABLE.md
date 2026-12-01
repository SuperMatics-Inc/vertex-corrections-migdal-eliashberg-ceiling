# Readable revision

Baseline: `origin/main` at `35b97a5ab3dbf86b9b46beba6ec7bf74a057a76e` (31 pages). The fourth-review PDF, `paper/main.pdf`, has 30 pages and 320283 bytes, SHA-256 `ed8e421d6178247cbf0b7c37d5fe7ea6b86fa6a8a0e1c171fbc7592a75c4b45e`. The build uses Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1795132800`, the existing CI value. The readable PDF is not the PDF deposited under the version 3 DOI. Neither the deposit metadata nor records R0 to R7 were replaced.

- The Overview gives the geometric distinction and the limits of the finite certificate first. The comparison section adds the scoped results table, both figures, a proof sketch and an Organisation paragraph. The main text retains the scalar reference ceiling and the two-point certificate. Appendices A to D hold the model, local and spherical statements, the flat-sheet analysis and the curvature results. Appendices E to I hold the proofs, verification, lattice numerics, conclusions and open problems. The existing spherical grid is now Figure 3, in the main text.
- Figure 1 (`paper/figures/strip-geometry.pdf`) compares locally parallel and crossing energy strips. It is a schematic of the sheet-decomposition and coarea-curvature arguments in `records/R6-flat-sheet/RIGOR.md`, with no fitted or measured numbers.
- Figure 2 (`paper/figures/finite-crossing.pdf`) uses `lambda_me` and the certified Rayleigh lower endpoints from `[2b/6]` and `[5/6]` in `records/R7-flat-sheet-certificate/cert_default.log`. The symbols distinguish numerical estimates from certified lower bounds. No replay was needed. Both figures have 1122-pixel-wide PNG exports and a shared generator, `paper/figures/build_figures.py`.
- Use `davisrens@gmail.com` for correspondence; the affiliation is unchanged and marked for confirmation at submission. The manuscript's supporting material and data availability section, including the AI and peer-review disclosure, is byte-identical to the baseline. Neither source has a separate funding, competing-interest or acknowledgment block. The README disclosure is unchanged as well.
- The review fixes restore Theorem B.3's original scope sentence, make the curved result's trial sector and branch assumptions explicit, distinguish the two-program certificates from the auxiliary coarse-grid run, keep Table 2 outside the R6 paragraph, and align the reproduction commands with the pinned programs and CI. The static charge diagnostic establishes neither temperature ordering nor the ground state. The certificate, signed-form and overlap prose now describes the arguments directly; the underlying verification records and CI are unchanged.
- The second review's blocking item corrects the open problem at `prob:intermediate`. Theorem D.4(2) and its hypotheses are unchanged. General branch existence and the uncovered intermediate-temperature region remain open. The separate, non-blocking wording suggestion for Proposition C.4 was outside the numbered fixes; Table 1 already gives the extrapolation powers explicitly. No figures or replay inputs changed.
- The statement check passed; against the reviewed HEAD `f89dd3c99664603d691f3f227d757e279acae8f6`, the entire TeX source differs only in the clause documented below. All 30 pages were rendered at 2x; only pages 27 and 28 differ in pixels from the reviewed PDF. The layout inspection found no float-only pages, float splits within sentences, or figures in appendices. The build log has no overfull boxes, undefined references or citations, or badness 10000. The existing bibliography warning (badness 2662) and Fontconfig warning remain. No numerical replays were run because the statement correction did not change any computation, data or figure.
- The third review fixes the stale `CLAIMS.md` digest and `README.md` byte count and digest in `BUILD.md`. Python `hashlib` recomputed all 29 byte-inventory rows and all 161 entries in each of `MANIFEST.sha256` and `ADMITTED.sha256`. `BUILD.md` cannot list its own digest; both inventories pin it. The manuscript, PDF, README and citation facts are unchanged, and the build still pins `SOURCE_DATE_EPOCH=1795132800`. No statement corrections or figures were added in this pass. The non-blocking Proposition C.4 wording note remains outside this inventory fix.
- Fourth review, item 1: the README results cell and claim map state the $C^2$ band, DOS and frequency envelope, fixed-coupling limit, trial sector, curvature and existing-branch hypotheses. The conclusion is relative control of the crossed form. The symmetric scalar comparison needs additional assumptions.
- Fourth review, item 2: the mutant table reports failed endpoint tests, including the full `rb_scale` residual upper endpoint `0.0894600706767`. A Rayleigh lower endpoint below threshold does not put the eigenvalue below unity; failure of the sufficient test $r+k\rho\le\rho$ does not prove noncontainment. The R7 precision and second-checker descriptions distinguish completed runs, the interrupted attempt and the numerical ladder. The R6 lower bounds are for matrices at computed normal solutions, not enclosed normal fixed points.
- The verbatim check below passed. All 38 statement environments also match pre-r4 HEAD `596cda734e176dd733cca14ccfe8cfcc02949f08` byte for byte. No new statement corrections, figures, computations, or receipt and CI changes.

## Verbatim check

Run from the repository root, before advancing the baseline ref. The baseline above can be substituted for `origin/main` after this revision lands.

```sh
python - <<'PY'
from pathlib import Path
import re
import subprocess

path = 'paper/main.tex'
old = subprocess.check_output(['git', '-C', str(Path.cwd()), 'show', 'origin/main:' + path])
new = Path(path).read_bytes()
pattern = rb'\\begin\{(theorem|lemma|proposition|corollary|conjecture|definition|problem|remark)\}(.*?)\\end\{\1\}'


def blocks(source):
    matches = re.findall(pattern, source, re.S)
    result = {re.search(rb'\\label\{([^}]+)\}', text)[1].decode(): (kind, text)
              for kind, text in matches}
    assert len(result) == len(matches)
    return result


presentation = {
    'def:spherical': [(b'(iii)--(iv)', b'(iii) to (iv)')],
    'thm:V1': [(b'particle--hole-symmetric', b'particle-hole-symmetric')],
    'thm:V2': [(rb'Section~\ref{sec:flat}', rb'Appendix~\ref{sec:flat}'),
               (rb'Section~\ref{sec:curved}', rb'Appendix~\ref{sec:curved}')],
    'prop:flatcross': [(b'Migdal--Eliashberg', b'Migdal-Eliashberg')],
    'prob:asymmetry': [(b'particle--hole symmetry]', b'particle-hole symmetry]')],
    'prob:tangency': [(rb'Section~\ref{sec:flat}', rb'Appendix~\ref{sec:flat}')],
    'prob:lattice': [(rb'Section~\ref{sec:lattice}', rb'Appendix~\ref{sec:lattice}')],
}

intermediate_old = (
    rb'Theorem~\ref{thm:curved} settles the small-$x$ end of this problem for strictly convex '
    rb'surfaces and leaves the region $x>x_*$ with $\lambda\ge1/9$ and no rotational symmetry '
    rb'untouched; that is now the quantitative core of the question.'
)
intermediate_new = (
    rb'Under the hypotheses of Theorem~\ref{thm:curved}(2), the small-$x$ estimate bounds the '
    rb'crossed form relative to $Q_0$ on an existing sign-preserving branch with controlled '
    rb'widths and real shifts. It does not construct that branch or give a general scalar '
    rb'ceiling. General branch existence and the uncovered intermediate-$x$ region above '
    rb'$x_*$ at $\lambda\ge1/9$ without rotational symmetry remain open.'
)


a, b = blocks(old), blocks(new)
assert len(a) == len(b) == 38 and a.keys() == b.keys()
assert all(a[k][0] == b[k][0] for k in a)
raw_identical = [k for k in a if a[k] == b[k]]
presentation_only, changes = [], []
for k, (_, body) in a.items():
    for before, after in presentation.get(k, ()):
        assert body.count(before) == 1, (k, before)
        body = body.replace(before, after)
    if body != b[k][1]:
        changes.append(k)
    elif k not in raw_identical:
        presentation_only.append(k)
assert len(raw_identical) == 24
assert presentation_only == ['def:spherical', 'thm:V1', 'thm:V2',
                             'prop:flatcross', 'prob:tangency', 'prob:lattice']
assert changes == ['thm:flat', 'def:cert', 'prop:sym', 'thm:C', 'rem:cdw',
                   'thm:curved', 'prob:intermediate', 'prob:asymmetry']
intermediate = a['prob:intermediate'][1]
assert intermediate.count(intermediate_old) == 1
assert intermediate.replace(intermediate_old, intermediate_new) == b['prob:intermediate'][1]

def section(source, start, end):
    assert source.count(start) == 1
    return source.split(start, 1)[1].split(end, 1)[0]

available = rb'\section*{Supporting material and data availability}'
assert section(old, available, b'\n\n%') == section(new, available, b'\n\n%')
old_readme = subprocess.check_output(['git', '-C', str(Path.cwd()), 'show', 'origin/main:README.md'])
new_readme = Path('README.md').read_bytes()
disclosure = b'## Disclosure and review\r\n'
assert section(old_readme, disclosure, b'\r\n## ') == section(new_readme, disclosure, b'\r\n## ')
print(f'Statements: {len(a)}; byte-identical: {len(raw_identical)}')
print('Presentation only:', ', '.join(presentation_only))
print('Statement corrections:', ', '.join(changes))
print('Manuscript availability and disclosure; README disclosure: byte-identical')
PY
```

```text
Statements: 38; byte-identical: 24
Presentation only: def:spherical, thm:V1, thm:V2, prop:flatcross, prob:tangency, prob:lattice
Statement corrections: thm:flat, def:cert, prop:sym, thm:C, rem:cdw, thm:curved, prob:intermediate, prob:asymmetry
Manuscript availability and disclosure; README disclosure: byte-identical
```

The checker compares raw statement bytes, without stripping labels or normalizing whitespace. The presentation substitutions are exact: the baseline `--` in the spherical case range is written `to`; two compound names and the asymmetry problem title use one hyphen. Section references become Appendix references without changing their labels. The new scope correction also has an exact replacement check.

## Statement corrections

Exact changed clauses are quoted in source notation. No estimate, certified endpoint or evidence grade changed.

### `thm:flat`, sheet count and rescaling

- Old: `Of the eight combinations $(\sigma_k,\sigma_a,\sigma_c)\in\{\pm\}^3$, three keep the middle line in the collar: for $\sigma_k=+$ they give`
- New: `For a fixed external sheet $\sigma_k=+$, three of the four pairs $(\sigma_a,\sigma_c)\in\{\pm\}^2$ keep the middle line in the collar: they give`; added `Inversion gives the same count for $\sigma_k=-$.`
- Old: `Each sheet has weight $\frac12N_0\nu$ in $\dd k/(2\pi)=\frac12N_0\dd\xi$, so $\frac{\tau K_j}{\nu N_0}\frac{N_0\nu}{2}=\frac{K_j}{2\pi}$ and $\frac{\tau^2K_jK_l}{\nu N_0^2}\big(\frac{N_0\nu}{2}\big)^2=\frac{K_jK_l}{4\pi^2}$.`
- New: `Each sheet has measure $\dd k/(2\pi)=\frac12N_0\nu\,\dd y$, so $\frac{\tau K_j}{\nu^2 N_0}\frac{N_0\nu}{2}=\frac{K_j}{2\pi}$ and $\frac{\tau^2K_jK_l}{\nu^4 N_0^2}\big(\frac{N_0\nu}{2}\big)^2=\frac{K_jK_l}{4\pi^2}$.`
- Old: `and for the bare propagator the summand equals $-i\operatorname{sgn}(w_{n-j})$.` New: `and for the bare propagator the integral divided by $\pi$ equals $-i\operatorname{sgn}(w_{n-j})$.`
- Old: `$\tilde z_0(m,y)=(iw_m-y)^{-1}$`. New: `$\tilde z_0(r,y)=(iw_r-y)^{-1}$`, so the frequency index is not the phonon mass ratio.
- The old normalization factors also appear in [`records/R6-flat-sheet/RIGOR.md:53`](records/R6-flat-sheet/RIGOR.md#L53). They are historical typos; the pinned record is unchanged.

### `def:cert`, array index and DOS

- Old: `so the two branches have equal length and the combined density of states is $A=1$, $N_0=\tfrac12$. The Matsubara frequencies are $\omega_n=2n+1$ for $n=-N_w,\dots,N_w-1$, hence $M=2N_w$ of them.`
- New: `so the two branches have equal length and the underlying band has $A=1$, $N_0=\tfrac12$. For every frequency array index $n=0,\dots,M-1$, write $\omega_n=2(n-N_w)+1$, with $M=2N_w$.`

### `prop:sym`, finite propagators

- Old: `For every $\Sigma\in\mathbb C^{M\times N_k}$, with no symmetry assumed on $\Sigma$,`
- New: `For every $\Sigma\in\mathbb C^{M\times N_k}$ for which the propagators in Definition~\ref{def:cert} are finite, with no symmetry assumed on $\Sigma$,`

### `thm:C`, exactly lifted approximation

- Old: `Here $A=\big(I-D\Phi(\Sigma_0)\big)^{-1}$ is lifted exactly,`
- New: `Here $A$ is the binary64 approximation to $\big(I-D\Phi(\Sigma_0)\big)^{-1}$ lifted exactly into the ball type,`

### `thm:curved` and `prob:asymmetry`, scope of the fixed-radius obstruction

- `thm:curved` old: `Both extra hypotheses are needed for a statement valid at every $x$: without a particle--hole-even density of states and a constant transfer, the bare rainbow shift $\operatorname{Re}\Sigma^{(0)}_{\mathrm{RB}}=\Theta(\nu A\vmax R\log(1/x))$ leaves every ball of fixed radius as $x\to0$, however small $AR$ is.`
- `thm:curved` new: `This all-$x$ closure uses both extra hypotheses. A bounded asymmetric effective density of states with a jump at the Fermi level can give a bare rainbow shift of order $\nu A\vmax R\log(1/x)$, outside a ball of fixed radius in units of $\nu$. That example does not establish logarithmic growth for smooth regular collars.`
- `prob:asymmetry` old: `Existence of such a branch is proved only where $AR\le1/9$ with an even density of states and a constant transfer. Without those hypotheses the bare rainbow shift is of order $\nu\log(1/x)$ and the ball argument fails at every fixed radius, so a scale-invariant existence argument or an explicit small-$x$ construction is needed.`
- `prob:asymmetry` new: `The all-$x$ existence argument under $AR\le1/9$ uses an even density of states and a constant transfer. A bounded asymmetric effective density of states with a jump at the Fermi level can give a bare rainbow shift of order $\nu\log(1/x)$, outside the fixed-radius ball in units of $\nu$. For a constant transfer, the bare real integral on positive $\xi$ contains $-\xi[N(\xi)-N(-\xi)]/(\omega^2+\xi^2)$. On a smooth regular collar with odd part $O(\xi)$, this integral does not force a logarithm. The jump example neither constructs nor rules out a branch on smooth regular collars. A scale-invariant existence argument or an explicit small-$x$ construction is needed.`

### `rem:cdw`, scope of the charge diagnostic

- Old: `A value above one means that the random-phase resummation of the same interaction is unstable at $2k_F$, so a charge or Peierls instability competes with, and in the mean-field sense precedes, the pairing instability of the truncated equations. The normal branch is therefore not the physical ground state of that band, and this section is a statement about the equations and their ceiling, not about a material. What it does establish is the logical point:`
- New: `A value above one indicates a charge or Peierls instability at $2k_F$ in the random-phase approximation for the same interaction. This diagnostic does not establish its ordering relative to pairing or determine the physical ground state. What this section does establish is the logical point:`

### `prob:intermediate`, conditional small-temperature bound

- Old: `Theorem~\ref{thm:curved} settles the small-$x$ end of this problem for strictly convex surfaces and leaves the region $x>x_*$ with $\lambda\ge1/9$ and no rotational symmetry untouched; that is now the quantitative core of the question.`
- New: `Under the hypotheses of Theorem~\ref{thm:curved}(2), the small-$x$ estimate bounds the crossed form relative to $Q_0$ on an existing sign-preserving branch with controlled widths and real shifts. It does not construct that branch or give a general scalar ceiling. General branch existence and the uncovered intermediate-$x$ region above $x_*$ at $\lambda\ge1/9$ without rotational symmetry remain open.`
