# SciPy convolve1d regression data and replay tools for boundaries, origins and near-symmetric kernels

Version 1.0.0 · Data & tools

Use these saved inputs and outputs to test a compatible implementation of `scipy.ndimage.convolve1d`. Compare the five boundary modes on short integer signals or reverse a one-sided kernel to see a contribution disappear or appear at the same coordinate.
The [witness table](replay/tables/witnesses.tsv) puts the exact sum, the prediction after coefficient selection and the saved CPU value side by side.

## Reproduction

Run both commands from the repository root with Python 3.10+ and its standard library. They read saved values without calling SciPy.

```sh
python3 -B check_packet.py
python3 -OB check_packet.py
```

Both exit with status 0 and end with

```text
PASS: manifest, seven tables, 15 metrics, proofs, links, claims and d=52 attack
```

For a regression test, look up `F52` and `R52` at `i=0` in the witness table. In both versions, the exact sums are 1 and 0 respectively. The saved returns are 0 and 1. [Raw binary64 values](replay/tables/threshold-observations.tsv) are stored in hexadecimal.

## What is claimed

C1–C7 cover the inputs and conditions accepted in each statement's own second-stage comparison. C8 covers replay of the tables. Details, conditions and evidence files are in [claims.json](claims.json) and [VERIFICATION-RECORD.md](VERIFICATION-RECORD.md).

- **Five extensions (SciPy 1.17.0 only).** On the specified small-integer family (n, m = 1..6, all legal origins, unit and arithmetic signals and kernels, `cval=3`), saved `convolve1d` return values equal the exact definition sums: 15,120 vectors, 62,720 coordinates.
- **Periodic transpose and mirror weights.** For the real operators, transposition reverses the periodic kernel and reflects its centre. A symmetric odd-length kernel at centre origin under `mirror` is self-adjoint with endpoint weights 1 and interior weights 2 for n ≥ 2. Both identities agree on SciPy 1.17.0 integer inputs (672 matrix pairs; 30 matrices).
- **Coefficient selection in SciPy 1.17.0 and 1.18.1.** For finite real inputs and odd-length kernels with `wrap` on the one-dimensional NumPy/CPU float64 path, if every left/right pair differs by at most 2^-52 (computed in binary64), each pair uses the caller-order right coefficient on both sides. If this test fails and all pair sums have magnitude at most 2^-52, the second branch uses (-R, R). Stage 2 reports 166/166 matches per version, including the general branch at d=51. The original definition sum differs at 40/166 coordinates. The [breakdown](VERIFICATION-RECORD.md#the-166-coordinates-in-c4) covers 54 E and 112 L coordinates.
  The 166 coordinates per version cover the symmetric and general branches only. The antisymmetric branch is described from source and has no measured coordinate in this comparison. The separate [periodic reference table](replay/tables/periodic.tsv) counts 48 model coordinates classified as antisymmetric among 438.
- **One-sided kernels, wrap, axis 0, centre origin.** With x = (0, 2^52, 0) and a single tap 2^-d (d = 51, 52, 53) at the head or tail, each version's 6 inputs / 18 coordinates match the prediction: at d=52 and 53, a contribution at coordinate 0 can disappear (head kernel) or appear (tail kernel).
- **Identifying boundary modes and origins from saved coordinates (SciPy 1.17.0 family).** Boundary-candidate matching at saved positions; minimal schedules that tolerate one missing coordinate; all origins compatible with full-length outputs (P); compatibility of a declared origin when the schedule is complete (Q, conditional on completeness).

## What is not claimed

- Sign reversal with exact intermediate operations and the residue-class cancellation condition appear in the [Japanese technical note](replay/PAPER.md) as **reference examples confirmed only at the first stage**; their own second stage has not been received.
- The full-length fingerprints of the five modes, minimal saved sets without missing coordinates, origin proposition R, and the 19 regression cells / 69 coordinates (a research-side self-check) are not claimed. The 8,964-mask comparison is an auxiliary check inside Q.
- SciPy 1.18.1 has no measurement for the additional transpose unit responses (0/180 components comparable) or arithmetic examples (0/22 coordinates); these 1.17.0 values are research-side records only. This includes the near-symmetric kernel example in which the API output does not satisfy the transpose relation ([unit responses](replay/proofs/TRANSPOSE.md)); it has not been independently verified.
- Whether the coefficient branch matters in ordinary public-API calls is not measured.
- Only Linux x86_64 NumPy/CPU float64 return values were measured.
- **Lean L0** applies because this dataset uses executable checks of finite tables and saved values. The general identities have prose proofs only.
- No priority claim. The source comparison did not execute SciPy main. [SciPy #2166](https://github.com/scipy/scipy/issues/2166#issuecomment-17027776) concerns single-coefficient exclusion in a multidimensional path.

## Checks and data

Each command verifies `MANIFEST.sha256` and `PROVENANCE.json`, checks the structure of `claims.json` and regenerates seven tables twice in temporary directories. It compares the bytes with `replay/tables/`, checks `TABLES.md`, verifies 15 values and units and 11 relative links in the technical note, runs the proof examples and recomputes the d=52 case. Child scripts inherit the optimisation setting. The periodic reference data cover `convolve1d` and `correlate1d` under `wrap` and `grid-wrap`.

### What the parent command checks

| Claim | Recomputed from the packet | Expected result |
|---|---|---|
| C1 | Definition sums for every labelled call | 15,120 vectors, 62,720 coordinates |
| C2 and C3 | Both sides of every identity in `finite-matrices.tsv` | 672 transpose pairs (10,192 entry pairs), 30 mirror matrices (540 entry pairs) |
| C4 | Exact differences between the selected and original kernels' outputs over all origins | E gives 0/18, 6/18, 6/18 and L gives 0/56, 28/56. The 166/166 agreement with CPU returns is quoted from stage 2. The full return ledger is outside this package |
| C5 | Saved centre-origin comparisons plus one control | 18 coordinates per version plus 3 control coordinates for 1.17.0, giving 39 saved rows |
| C6 | All 86,016 schedules for 3,024 labelled inputs | 908 feasible inputs, 2,116 infeasible, 1,132 minimum schedules, 9,338 merge witnesses |
| C7 | All 3,645 groups, 12,566 classes, 24,112 unequal unordered pairs | 71,820 full-length declarations, 23,596 compatible and 48,224 contradicted |
| C8 | Two regenerations per invocation | Seven tables, matching fingerprints and 15 metrics |

For C6 and C7 the command reads the full `api` vectors in [finite-calls.tsv](replay/tables/finite-calls.tsv). Keep the signal and kernel labels distinct even when their arrays coincide.

- For C6, group by `(n,m,x,h,origin)`. For each unordered pair of modes, mark the positions where their outputs differ. Try every subset of positions, including the empty set. To survive any one deletion, each nonempty difference set must meet the subset at least twice. Count all ties at the smallest feasible size per input. Each pair differing at exactly one position contributes a merge witness for deletion from the full schedule.
- For C7, group by `(n,m,x,h,mode)`. Equal full vectors form a class. Sum the squares of class sizes for compatible ordered pairs, including self-pairs. Subtract from the sum of squared group sizes to count contradictions. This recount uses complete full-length observations. The stage table records the condition for other scheduled observations.

To run just the proof examples, use the following command.

```sh
cd replay/proofs && python3 -B check.py
```

This prints five lines beginning with `finite.sum / mirror.weight / mode.projection / origin.projection: 55 saved calls` and exits 0. The 72 calls in the transpose example are separate from the full matrix check above. The table replay can also be run by hand as described in [replay/README.md](replay/README.md) and [replay/tables/README.md](replay/tables/README.md) (Japanese); their scratch directories are listed in `.gitignore`.

**Attack (d = 52).** For x = (0, 2^52, 0), wrap, origin 0, the head kernel (2^-52, 0, 0) has definition value 1 at coordinate 0, while both the pair rule and the saved return value give 0. The tail kernel (0, 0, 2^-52) has definition value 0 at coordinate 0, while the pair rule and the saved value give 1; a single-coefficient exclusion rule (keep only |w_j| > 2^-52, as in #2166's multi-dimensional path) would give 0 and cannot explain it. `check_packet.py` prints these four comparisons for both versions.

**Negative controls.** In separate temporary copies, remove `changes.md` or change one hexadecimal digit of its digest in `MANIFEST.sha256`. Either change makes both commands exit with status 1. To test the values after refreshing fingerprints, change `accepted_coords` from 69 to 68 in the metrics table of the technical note `replay/PAPER.md` and update its SHA-256 in `PROVENANCE.json`, then both affected entries in `MANIFEST.sha256`. Both commands exit with status 1 and print a `REJECT` diagnostic. Any change without updating the manifest is also rejected.

## Layout

| Path | Content |
|---|---|
| [replay/PAPER.md](replay/PAPER.md) | Japanese technical note with formulas, assumptions and the 15 metrics |
| [changes.md](changes.md) | Six comments on the earlier version and where to find the clarifications |
| `claims.json` | Claims, reference-only results, non-claims and open items |
| `VERIFICATION-RECORD.md` | Verification stages and scope (English) |
| `TABLES.md` | The seven regenerated tables |
| `replay/` | `tables/` (saved observations, regeneration and checks), `proofs/` (finite proofs, limits and their checks), `stages/VERIFICATION.md` (stage table, Japanese), `sources/REFERENCES.md` (sources and version-specific code locations) |
| `check_packet.py` | Single entry point for all checks |
| `MANIFEST.sha256`, `PROVENANCE.json` | File fingerprints and provenance |

## AI assistance and responsibility

AI systems assisted with derivations, verification, source reading, literature searches, replay code and drafting. Claude reviewed the earlier version. Codex adapted the documentation and checks for this dataset. A separate in-house AI reader (Codex) reviewed the README and claims changes of this repackaged version on 2026-12-21 and asked for one scope correction, which was made. The package has not undergone human peer review. Tatsuhiko Takimoto is responsible for the work.

## Prior work and acknowledgments

[SpectroKit](https://github.com/EMSuite/SpectroKit/blob/9febf0596be62b7de7f59880c88acd2789636649/Sources/SpectroEELS/SavitzkyGolay.swift#L76-L84) tests for near symmetry before antisymmetry. Its [accumulation loop](https://github.com/EMSuite/SpectroKit/blob/9febf0596be62b7de7f59880c88acd2789636649/Sources/SpectroEELS/SavitzkyGolay.swift#L98-L135) uses the right coefficient in convolution order to match SciPy 1.18.1. [ndarray-ndimage](https://github.com/imeka/ndarray-ndimage/blob/f829fa2d1e42548c8e962dbd6611fc92920b9f0e/src/filters.rs#L160-L230) and [tomoxide](https://github.com/physwkim/tomoxide/blob/deb6d5f37565472f35cb6c2aed76fb4bcdd8e514/crates/tomoxide-prep/src/filters.rs#L375-L442) also document or implement the pair test.

[mruby-gpu-image PR #10](https://github.com/yujiteshima/mruby-gpu-image/pull/10) and its [fixed README](https://github.com/yujiteshima/mruby-gpu-image/blob/0e6b1af799e9b94d1c391cb4bc6221f973941f0f/README.md#L153) report an incorrect return on a Gaussian derivative in SciPy 1.13.1. The sign differs from the direct sum. The left coefficient in correlation order is the right one after [kernel reversal](https://github.com/scipy/scipy/blob/v1.18.1/scipy/ndimage/_filters.py#L645-L653) in `convolve1d`.

The five extensions follow the [SciPy tutorial](https://docs.scipy.org/doc/scipy-1.17.0/tutorial/ndimage.html#filter-functions) and the reflection conventions in [Martucci](https://www.ee.columbia.edu/~marios/symmetry/papers/martucci94symmetric.pdf#page=3). The real periodic transpose follows from the convolution adjoint in [Crockett and Fessler](https://arxiv.org/pdf/2109.09610#page=6). The mirror weights follow from the DCT-I endpoint weights in [Strang](https://epubs.siam.org/doi/pdf/10.1137/S0036144598336745#page=6) and the matrix symmetrization in [Karami et al.](https://webdocs.cs.ualberta.ca/~dale/papers/neurips19a.pdf#page=15).

Selecting coordinates to separate distinct output rows is the column selection problem described by [Froese et al.](https://arxiv.org/pdf/1512.01150#page=22).

The [technical references](replay/sources/REFERENCES.md) also give J. O. Smith III’s convolution formula, R. M. Gray’s treatment of circulant matrices and P. Getreuer’s account of Gaussian convolution.

We thank these authors and developers and the SciPy contributors for making the formulas, source code, tests and examples available.

## License

- Code (`*.py`, `replay/**/*.py` and `.github/workflows/check.yml`): Apache-2.0 ([Apache-2.0.txt](Apache-2.0.txt))
- Text, tables and saved data (`*.md`, `*.json`, `*.tsv`, `*.sha256`): CC BY 4.0 ([CC-BY-4.0.txt](CC-BY-4.0.txt))

## Contact

Tatsuhiko Takimoto — GitHub Issues on this repository.
