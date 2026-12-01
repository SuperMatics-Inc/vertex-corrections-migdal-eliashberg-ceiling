# BUILD.md, readable revision of version 3.0.0

Build record for the readable revision of *Vertex corrections and the Migdal-Eliashberg ceiling: a geometric dichotomy between nested and curved Fermi surfaces*. `MANIFEST.sha256` and `ADMITTED.sha256` pin the same tree bytes; CI verifies both. The deposited version 3 remains at tag `v3.0.0`.

## 1. Manuscript and paper record

| File | Bytes | sha256 |
| :-- | :-- | :-- |
| `paper/main.tex` | 113606 | `682f0a4cb87f2cdec18ae00e7e4d7e4ccf85d452a0e85506381396435915e924` |
| `paper/refs.bib` | 7926 | `f2aa13aab7b9bd99b16a9abb7c5db8d6c97eeb70c6567939bf7fa2e6bdc983a2` |
| `paper/main.pdf` | 320256 | `8990d637de5e932f19fb2e7c0b1f2341b7747e65f45b043615de295b3c443123` |

The readable PDF is 30 pages; the PDF at `origin/main` before this revision was 31 pages.

The title block links the version 3 paper and supplement (`10.5281/zenodo.24415577`, `10.5281/zenodo.24415572`) and the earlier records. The data-availability paragraph is unchanged from the deposit and links version 2 (`10.5281/zenodo.24410274`, `10.5281/zenodo.24410273`). The revised PDF in this checkout has not been deposited under those DOIs.

## 2. How the PDF was built

Toolchain: Tectonic 0.17.0, XeTeX engine, from the TeX Live bundle the tool downloads.

```sh
cd paper
mkdir -p ../_readable/build
SOURCE_DATE_EPOCH=1795132800 tectonic -X compile main.tex --keep-logs --outdir ../_readable/build
```

The built PDF has 30 pages. The log has no overfull boxes, undefined references, unresolved citations or boxes with badness 10000. The bibliography produces an underfull `\hbox` (badness 2662); the Windows toolchain also prints a Fontconfig warning. Figures 1, 2 and 3 appear on pages 2, 3 and 5, before Appendix A on page 6. Table 2 follows its introduction and precedes the R6 reproduction paragraph. `SOURCE_DATE_EPOCH` fixes the PDF timestamps. The archive rebuild must produce the SHA-256 shown above.

The SHA-256 is for this Tectonic build; CI does not assert byte identity across toolchains. CI rebuilds from `paper/main.tex`, fails on any overfull box, undefined reference or unresolved citation, and checks the rebuilt PDF for the version 2 DOI links, repository URL, byline, peer-review sentence, AI disclosure and prohibited tokens. To regenerate the two external figures, run `SOURCE_DATE_EPOCH=1795132800 python paper/figures/build_figures.py` from the repository root with Matplotlib installed. Figure 3, the spherical stability grid, is drawn in the manuscript with PGFPlots.

## 3. Record R7 (unchanged)

24 files, all byte-identical to the reviewed certificate record, the source for Theorem 3.1 and its numerical comparison.

| File | Bytes | sha256 |
| :-- | :-- | :-- |
| `records/R7-flat-sheet-certificate/CERT.md` | 33327 | `5e761b02d9cd847332d2239e1f43a10232386ada984d630b8ce2960595a9fd6d` |
| `records/R7-flat-sheet-certificate/RESULT.md` | 6235 | `9084d0aae887551d5454d213168d042a81adc9b439280059379027ec53c69d18` |
| `records/R7-flat-sheet-certificate/cert.py` | 39945 | `7014e3c3190d0f43824c2abfeb618dc38a07c87efdbb5da0a08d218076e1230b` |
| `records/R7-flat-sheet-certificate/independent.py` | 52098 | `098cf0f7655b3c5286bd0dfe0cbac0c9b377abde20ec39db32e578681b897880` |
| `records/R7-flat-sheet-certificate/cert_default.log` | 2540 | `e6cf2a2c069c2fca381294a2d4286940401db5f5ab1aecb6960e83cf007ca3cb` |
| `records/R7-flat-sheet-certificate/cert_main.log` | 1189 | `bb22b80a9dd0d27132fde64d69d7dc62ed44ad8a3da47eb497ef8919919b55f7` |
| `records/R7-flat-sheet-certificate/cert_m200.log` | 1187 | `7ba513d544ba68a0b72b69dcc01d9dd1559c4c0a751f26ab9ed891c2fae0fda0` |
| `records/R7-flat-sheet-certificate/cert_prec400.log` | 1189 | `a735ea0373798a14ac413d1823f169764b249b279652fc40459f492524197af7` |
| `records/R7-flat-sheet-certificate/cert_prec400_m200.log` | 1187 | `ef5947de2c093754560c91b0ca412858a6df4f34ed14d0360b0a54c17e39231b` |
| `records/R7-flat-sheet-certificate/independent_nk8.log` | 1358 | `a3ff22c21e1d6c2d155c9b95f4eac0cf6c78f2d3d63e70e967e4c73ba1e840cf` |
| `records/R7-flat-sheet-certificate/independent_nk24.log` | 1364 | `b9c66f3825d376f99fd4a0205a1522ee0cbde8f1b31bf28a9c2328b00f57cb29` |
| `records/R7-flat-sheet-certificate/independent_nk24_m200.log` | 1045 | `8ac2340be927d11c569906115af093c9c673d4c10e5299c5af8cfa96a1276d1b` |
| `records/R7-flat-sheet-certificate/independent_nk24_m200_rerun.log` | 1369 | `69e8a8dc372b7c0158d3614db59d220ee682968885680daef7bcf1dad23a9e64` |
| `records/R7-flat-sheet-certificate/ladder.log` | 4322 | `61f17628caae1745d491c041cd0e723a7d053f7a443cb24e8815b2edce7040d1` |
| `records/R7-flat-sheet-certificate/mutants/diag_drop.log` | 1191 | `27e4d23b51899d23d0ff3e24f4745aa2c9a0807eb8eefb94eb19aac2631cb99a` |
| `records/R7-flat-sheet-certificate/mutants/drop_lb_t3.log` | 1191 | `1ef255b27fbafd9b364675edb86170c18bff63257b1f08f4ee9dd28e42c30b89` |
| `records/R7-flat-sheet-certificate/mutants/float_leak.log` | 1233 | `1739797daa60c8e24adf4442746c71ac9427ff9aa6474d55d2d3fba7effccd5f` |
| `records/R7-flat-sheet-certificate/mutants/m_threshold.log` | 1194 | `f416bca1aafaabeeaf36179637b433366b87df687cec50624412868305e34b92` |
| `records/R7-flat-sheet-certificate/mutants/no_vertex.log` | 1281 | `29714a395c9daf874a55e2452c09cec424835eaca694e5674b4ae335ef22a7d9` |
| `records/R7-flat-sheet-certificate/mutants/point_not_ball.log` | 1228 | `851d7a9118e3e936d24dddfff12d609c6402a1df8a8377b1e08401c27ebd9f6b` |
| `records/R7-flat-sheet-certificate/mutants/ray_thresh.log` | 1192 | `17c53ae1cfa3a6c5a5d6067791c3c0efbfa43cba40cf17033abfdcf4023c94ea` |
| `records/R7-flat-sheet-certificate/mutants/rb_scale.log` | 1174 | `0ed7c1b889696b633dc476a50951683f52f07f4741489edacc38e227ce2f9222` |
| `records/R7-flat-sheet-certificate/mutants/res_scale.log` | 1189 | `bcbb604bd7fbcdcdc7cf450b2e0c9d539b91500e26a95747b25adcbfd3286329` |
| `records/R7-flat-sheet-certificate/mutants/rho_zero.log` | 1188 | `55b0421899cf7ae0087d75cbc009ed520dfa2ce73536ec4f4ebaa6a03a6cf102` |

Two properties of the record to note before reading it. `CERT.md` is the working record of the computation and its runtime section names the memory guard that killed one launched run and the local temporary directory of that machine; the files are shipped unmodified because the reviewed numbers and their line references are pinned to these bytes. The record's review documents, superseded drafts and byte code are not part of it and are not in this tree.

The certificate of the record runs in CI as its own job, on Python 3.13 with `mpmath==1.4.1`, `numpy==2.5.5`, `scipy==1.18.1`, `python-flint==0.9.0` and `gmpy2==2.3.2`. That job runs `python -B cert.py` at its default settings (both parameter sets, one process, about 77 s on the reference machine, 81 s when replayed for this release) and checks the printed certified bounds, then runs both self-tests of the second checker. The ten mutant runs (38 s to 52 s each on the reference machine), the 400-bit replays and the long second-checker runs at `N_k=8` and `N_k=24` are not rerun in CI; their captured logs are shipped above and their hashes are pinned both by the manifests and, for `cert_default.log` and `independent_nk24_m200_rerun.log`, by literal lines of the workflow.

## 4. Historical diff: deposited version 3 against version 2

The following describes the deposited `v3.0.0` tree, not the readable manuscript. For changes since that deposit see [CHANGES-READABLE.md](CHANGES-READABLE.md). The deposited `paper/main.tex` differed from version 2 in 21 hunks, 123 added and 17 removed lines:

1. The leading comment records the labels R0 to R7.
2. The abstract adds the certification sentence and extends the "on the negative side" and "earlier results remain" sentences so that the certified finite-model statement is separated from the numerical and open continuum statements. No version 2 sentence is deleted.
3. The introduction summary gains one bullet for the certified finite-model crossing, and the "What is not claimed" paragraph gains the finite-model caveat.
4. A new paragraph, `Version 3 note`, states what changed against version 2.
5. A new Section 4.4, `A certified crossing at two discretisation points`, holds Definition 4.6 (the finite model), Proposition 4.7 (real symmetry of the gap operator, with proof) and Theorem 4.8 (parts (N), (K), (S) and (V)), the method paragraph, the precision and mutant paragraph with its table, the adjacent-discretisation paragraph and the scope paragraph. The preceding "three gaps" paragraph now records Gap 1 as closed at these discretisation points.
6. Open problem `prob:flatcert` states the same, with Gaps 2 and 3 untouched, and warns that the inverse at the truncations of Proposition `prop:flatcert` acts in a space of order `10^5`.
7. The supplementary record table gains the row `R7 finite model certificate`, the reproduction section gains the subsection `Theorem 4.8` and the `Reproduction of R7` paragraph, and the Lean and trust-base paragraphs are extended.
8. The limitations sentence of the conclusions, the "what remains open" item on end-to-end certification and the closing support paragraph are updated to R0 to R7.

Nothing was withdrawn: every statement, label and number of version 2 is present with the same label. `refs.bib` is unchanged, so the bibliography is that of version 2.

## 5. Supplement archive

`vertex-corrections-migdal-eliashberg-ceiling-replay.zip` in the supplementary record `10.5281/zenodo.24415572` is `git archive` of tag `v3.0.0`, so it holds the records R0 to R7 without review records and without superseded drafts. Its byte count and SHA-256 are recorded in the release receipt rather than in the archived tree itself. The readable revision does not replace that archive.

## 6. Documents of the readable revision

| File | Bytes | sha256 |
| :-- | :-- | :-- |
| `CLAIMS.md` | 10654 | `9483b44057ad5a48964805e7e47da89f7d09596f4629a048ecefd214545639a7` |
| `README.md` | 20567 | `cd8151b89528b9ad5884c7aebd34392a42d8b2a2859ae36bc63ab8e9945001a6` |

`MANIFEST.sha256` pins every tracked file except the two manifests, and `ADMITTED.sha256` carries the same 161 entries in binary mode. `BUILD.md` is not listed here, because it cannot contain its own hash; the manifests pin it.

`SUPPLEMENT-ADDITIONS.md`, which lists the files of record R7 for the supplementary upload, is a custody note of the release and is not part of the tree; its hashes are in the release receipt.
