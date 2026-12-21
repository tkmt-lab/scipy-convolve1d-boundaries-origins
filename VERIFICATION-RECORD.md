# Verification record

This record describes the checks behind C1–C8. The full stage table (Japanese) is [replay/stages/VERIFICATION.md](replay/stages/VERIFICATION.md); the machine-readable scope is [claims.json](claims.json).

## Stages

- **Stage 1**: a verifier who did not see the research-side records fixed inputs and predictions before measuring the named version.
- **Stage 2**: a second verifier compared the fixed stage-1 predictions with the research-side inputs and saved records on the same coordinates.
- **Auxiliary comparison**: values of another proposition compared inside a stage 2; not counted as that proposition's stage 2.
- **Research-side measurement / self-check**: values measured by the research side itself; not independent.

Across the 24 stage-2 rows of the bundled stage table, 10 are accepted, 2 are accepted with a condition, 1 is not applicable (it compared a different input family), and 11 have not been received. Only accepted or conditionally accepted stage-2 ranges are claimed.

## Claimed scope

| Claim | Versions and inputs | Stage 2 | Condition or range |
|---|---|---|---|
| C1 five extensions (`finite.sum`) | SciPy 1.17.0; n, m = 1..6, all legal origins, unit and arithmetic inputs, constant 3 | accepted | 15,120 vectors / 62,720 coordinates; provenance-checked saved calls also accepted |
| C2 periodic transpose (`wrap.transpose`) | real operator; SciPy 1.17.0 integer inputs | accepted | 672 matrix pairs / 10,192 entries |
| C3 mirror weights (`mirror.weight`) | real operator; SciPy 1.17.0, n = 2..6, m = 1, 3, 5, origin 0 | accepted | 30 matrices / 540 entries |
| C4 coefficient branch, implementation path (`kernel.branch`) | SciPy 1.17.0 and 1.18.1 source and returns | accepted | 74 inputs per version, 166/166 returns predicted, 40/166 different from the definition sum; stage 1 conditional (other paths and versions out of scope) |
| C5 one-sided kernels (`kernel.branch`) | each of SciPy 1.17.0 and 1.18.1; wrap, axis 0, origin 0, x = (0, 2^52, 0), d = 51, 52, 53, both directions | accepted per version | 6 inputs / 18 coordinates per version |
| C6 boundary identification (`mode.projection`) | SciPy 1.17.0 family, 3,024 inputs | accepted (two propositions) | saved-position matching: 62,720 components, 86,016 sets; one missing coordinate gives 908 feasible inputs, 2,116 infeasible, 1,132 minimum schedules and 9,338 merge witnesses |
| C7 origin identification P and Q (`origin.projection`) | SciPy 1.17.0 family, 3,645 groups | P accepted; Q accepted with condition | Q only when every scheduled coordinate has arrived (full length gives 23,596 compatible / 48,224 contradicted of 71,820) |
| C8 table replay | bundled saved records | deterministic replay | `python3 -B` and `python3 -OB` give identical tables |

## The 166 coordinates in C4

The stage-2 comparison used wrap and axis 0 in both kernel directions at every legal origin. Each row below gives counts **per version**. E uses x = (0, 2^52, 0) with a tap 2^-d at one end of a length-three kernel. L uses both length-two unit signals with the length-seven kernel (0,0,0,0,b,0,h) and its reverse, h = 2^-52.

| Input | Origins | Inputs | Predicted returns matching stage-2 observations | Differences from definition sum |
|---|---|---:|---:|---:|
| E d=51, general | −1 to 1 | 6 | 18/18 | 0/18 |
| E d=52, equality | −1 to 1 | 6 | 18/18 | 6/18 |
| E d=53, below threshold | −1 to 1 | 6 | 18/18 | 6/18 |
| L b=−h | −3 to 3 | 28 | 56/56 | 0/56 |
| L b=+h | −3 to 3 | 28 | 56/56 | 28/56 |
| Total | | 74 | 166/166 | 40/166 |

The 166 coordinates per version cover the symmetric and general branches only. The antisymmetric branch is described from source and has no measured coordinate in this comparison. The 48 antisymmetric model coordinates in `replay/tables/periodic.tsv` belong to a separate 438-coordinate reference family.

Line 51 of the public stage table corrects the earlier shorthand that described all inputs as one-sided kernels at or below the threshold. The verdict is unchanged. The parent command recomputes the last column with exact sums. Agreement with all 166 measured coordinates comes from the stage record. The bundled threshold file contains the centre-origin E subset (C5, six inputs and 18 coordinates per version) and three control coordinates for 1.17.0, giving 39 rows across versions.

## First stage only, self-checks and missing measurements

| Item | Status |
|---|---|
| Residue-class cancellation (`periodic.alias`) | stage 1 accepted; own stage 2 not received; reference only |
| Sign reversal with exact intermediates (`periodic.sign`) | stage 1 accepted; own stage 2 not received; reference only |
| Coefficient-selection formula on a self-chosen family | stage 1 accepted with condition (exactly representable sums; 1,480/1,480 coordinates per version); stage 2 not applicable |
| Five-mode full-length fingerprints; minimal saved sets; one-missing schedule decision; origin R; external-constant candidates | stage 1 accepted; own stage 2 not received |
| Auxiliary comparison of 8,964 minimal masks inside Q's stage 2 | self-check; not counted as R's stage 2 |
| Regression cells (19 cells / 69 coordinates; 1.17.0: 13 / 51, 1.18.1: 6 / 18) | research-side self-check; the stage 2 of value prediction, format decoding and call identification for these cells has not been received |
| SciPy 1.18.1 for additional transpose unit responses and arithmetic examples | missing: 0/180 components and 0/22 coordinates comparable |
| Ordinary public-API use of the branch | not measured |

## Kinds of check in this packet

- **Executable here**: `check_packet.py` re-aggregates the saved records, regenerates the seven tables, replays the finite proof checks (`replay/proofs/check.py`) and recomputes the d=52 attack with exact rationals. No SciPy call is made.
- **Saved values re-aggregated**: the [per-claim checks](README.md#what-the-parent-command-checks) use return values saved on Linux x86_64 NumPy/CPU float64 before this release (NumPy 2.3.5 with SciPy 1.17.0 and, for the listed inputs, SciPy 1.18.1).
  The periodic table covers `convolve1d` and `correlate1d` under `wrap` and `grid-wrap` for each version (438 rows × 8 values). C6 and C7 count labelled inputs from the full `api` vectors. The original independent comparisons, first-difference checks and the condition on Q come from the stage record.
- **Read, not executed**: prose proofs in the Japanese technical note `replay/PAPER.md` and `replay/proofs/*.md`, the SciPy source lines cited in `replay/sources/REFERENCES.md`, and the 2026-12-14 (JST) comparison of `ni_filters.c` lines 38–128 with main at `eb5c0709fbc2704698eb639cabb58377a3d6aa19`.

## Reader review

An independent AI reader reviewed the preceding packet, judged the proofs correct and raised six minor comments on that version. [The responses](changes.md) identify the revisions. A separate in-house AI reader reviewed the README and claims changes of the repackaged version on 2026-12-21 and asked for one scope correction (item 7 in [changes](changes.md)), which was made.

## Not done

Lean L0. The replay checks finite tables and saved values with exact arithmetic where specified. General identities have prose proofs only. No external CI run of this packet before release. No new SciPy measurement was made for this release.

## AI use

AI systems assisted with derivations, stage-1 and stage-2 verification runs, source reading, issue searches, replay code and drafting. Tatsuhiko Takimoto is responsible for the work.
