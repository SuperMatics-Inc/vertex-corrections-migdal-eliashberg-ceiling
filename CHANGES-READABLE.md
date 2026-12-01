# Readable revision

Baseline: `origin/main` at `35b97a5ab3dbf86b9b46beba6ec7bf74a057a76e`. The 31-page baseline PDF becomes a 30-page `paper/main.pdf` (318815 bytes, SHA-256 `4b109dc63ef2534ceb2148930e07fe2396b0b67aa610e9f2e021a1e7fd283107`). The rebuild uses Tectonic 0.17.0 and `SOURCE_DATE_EPOCH=1795132800`, the existing CI value. The readable PDF is not the PDF deposited under the version 3 DOI. Neither the deposit metadata nor records R0 to R7 were replaced.

- The Overview gives the geometric distinction and the limits of the finite certificate first. The comparison section adds the scoped results table, both figures, a proof sketch and an Organisation paragraph. The main text retains the scalar reference ceiling and the two-point certificate. Appendices A to D hold the model, local and spherical statements, the flat-sheet analysis and the curvature results. Appendices E to I hold the proofs, verification, lattice numerics, conclusions and open problems. The existing spherical grid is now Figure 3, in the main text.
- Figure 1 (`paper/figures/strip-geometry.pdf`) compares locally parallel and crossing energy strips. It is a schematic of the sheet-decomposition and coarea-curvature arguments in `records/R6-flat-sheet/RIGOR.md`, with no fitted or measured numbers.
- Figure 2 (`paper/figures/finite-crossing.pdf`) uses `lambda_me` and the certified Rayleigh lower endpoints from `[2b/6]` and `[5/6]` in `records/R7-flat-sheet-certificate/cert_default.log`. The symbols distinguish numerical estimates from certified lower bounds. No replay was needed. Both figures have 1122-pixel-wide PNG exports and a shared generator, `paper/figures/build_figures.py`.
- Use `davisrens@gmail.com` for correspondence; the affiliation is unchanged and marked for confirmation at submission. The manuscript's supporting material and data availability section, including the AI and peer-review disclosure, is byte-identical to the baseline. Neither source has a separate funding, competing-interest or acknowledgment block. The README disclosure is unchanged as well.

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


def normalize(text):
    text = re.sub(rb'\\label\{[^}]+\}', b'', text)
    text = re.sub(rb'(?<=[A-Za-z])--(?=[A-Za-z])', b'-', text)
    text = text.replace(b'(iii)--(iv)', b'(iii) and (iv)')
    text = re.sub(rb'Section~(?=\\ref\{sec:(flat|lattice)\})', b'Appendix~', text)
    return b' '.join(text.split())


a, b = blocks(old), blocks(new)
assert len(a) == len(b) == 38 and a.keys() == b.keys()
assert all(a[k][0] == b[k][0] for k in a)
changes = [k for k in a if normalize(a[k][1]) != normalize(b[k][1])]
assert changes == ['thm:V2', 'thm:flat', 'def:cert', 'prop:sym', 'thm:C', 'thm:curved', 'prob:asymmetry']
start = rb'\section*{Supporting material and data availability}'
assert old.split(start)[1].split(b'\n\n%')[0] == new.split(start)[1].split(b'\n\n%')[0]
print('Statements:', len(a), '; byte-identical:', sum(a[k] == b[k] for k in a))
print('Differences after normalization:', ', '.join(changes))
print('Supporting material and data availability: byte-identical')
PY
```

Output: 38 matching labels and environment types, 26 byte-identical statements. After normalization, seven statements differ: `thm:V2`, `thm:flat`, `def:cert`, `prop:sym`, `thm:C`, `thm:curved`, `prob:asymmetry`. The other five raw differences are punctuation or appendix-reference changes only. Reference labels are symbolic and were preserved, so no renumbering substitution is needed. The supporting material and data availability text is byte-identical.

## Statement corrections

Exact changed clauses are quoted in source notation. No estimate, certified endpoint or evidence grade changed.

### `thm:flat`, sheet count and rescaling

- Old: `Of the eight combinations $(\sigma_k,\sigma_a,\sigma_c)\in\{\pm\}^3$, three keep the middle line in the collar: for $\sigma_k=+$ they give`
- New: `For a fixed external sheet $\sigma_k=+$, three of the four pairs $(\sigma_a,\sigma_c)\in\{\pm\}^2$ keep the middle line in the collar: they give`; added `Inversion gives the same count for $\sigma_k=-$.`
- Old: `Each sheet has weight $\frac12N_0\nu$ in $\dd k/(2\pi)=\frac12N_0\dd\xi$, so $\frac{\tau K_j}{\nu N_0}\frac{N_0\nu}{2}=\frac{K_j}{2\pi}$ and $\frac{\tau^2K_jK_l}{\nu N_0^2}\big(\frac{N_0\nu}{2}\big)^2=\frac{K_jK_l}{4\pi^2}$.`
- New: `Each sheet has measure $\dd k/(2\pi)=\frac12N_0\nu\,\dd y$, so $\frac{\tau K_j}{\nu^2 N_0}\frac{N_0\nu}{2}=\frac{K_j}{2\pi}$ and $\frac{\tau^2K_jK_l}{\nu^4 N_0^2}\big(\frac{N_0\nu}{2}\big)^2=\frac{K_jK_l}{4\pi^2}$.`
- Old: `and for the bare propagator the summand equals $-i\operatorname{sgn}(w_{n-j})$.` New: `and for the bare propagator the integral divided by $\pi$ equals $-i\operatorname{sgn}(w_{n-j})$.`
- Old: `$\tilde z_0(m,y)=(iw_m-y)^{-1}$`. New: `$\tilde z_0(r,y)=(iw_r-y)^{-1}$`, so the frequency index is not the phonon mass ratio.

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
- `thm:curved` new: `This all-$x$ closure uses both extra hypotheses. For a general asymmetric density of states a bare rainbow shift of order $\nu A\vmax R\log(1/x)$ can take the map outside a ball of fixed radius in units of $\nu$ as $x\to0$.`
- `prob:asymmetry` old: `Existence of such a branch is proved only where $AR\le1/9$ with an even density of states and a constant transfer. Without those hypotheses the bare rainbow shift is of order $\nu\log(1/x)$ and the ball argument fails at every fixed radius, so a scale-invariant existence argument or an explicit small-$x$ construction is needed.`
- `prob:asymmetry` new: `The all-$x$ existence argument under $AR\le1/9$ uses an even density of states and a constant transfer. With a general asymmetric density of states the bare rainbow shift can grow as $\nu\log(1/x)$, outside the fixed-radius ball in units of $\nu$. A scale-invariant existence argument or an explicit small-$x$ construction is needed.`

### `thm:V2`, editorial cross-reference

- Old: `The universal onset statement of the first version is not settled by this theorem; Section~\ref{sec:flat} and Section~\ref{sec:curved} replace it by the dichotomy stated in this version.`
- New: `This theorem does not settle the universal onset question. See Appendices~\ref{sec:flat} and~\ref{sec:curved} for the geometric alternatives.`
