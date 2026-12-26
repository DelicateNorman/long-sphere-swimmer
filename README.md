# End effects in long linked-sphere swimmers

[Research note](proof.pdf) · [Verification notes](audit.md) · [Force profiles](profiles.png)

Prove or disprove that the exact no-slip to Rotne–Prager–Yamakawa (RPY) ratio of optimal small-stroke speed per power has a finite limit strictly below one as the chain grows. If true, give a rigorous enclosure below one of width at most 0.0001. The linked spheres all have radius 1/12 and reference separation one. The partial results include a half-line limit for each of two pair laws and an estimate for the error in rigid drag.

## Reproduction

Run `sh run.sh` here and compare with [output.txt](output.txt). Tested with Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0, NumPy and SciPy. Run `OPENBLAS_NUM_THREADS=1 python3 -B figure.py` with Matplotlib to regenerate the PNG. Use pdfLaTeX and newtx for proof.tex.

## Finite diagnostics for the revised question

Following [the review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9150#issuecomment-8106300878), we tested a modified RPY diagonal and made a separate truncated axisymmetric multipole calculation. Run `OPENBLAS_NUM_THREADS=1 python3 -B multipoles.py`, and compare with [multipoles.txt](multipoles.txt). Sections 16–17 give the field basis and the method. The reported 0.99507 is a numerical lead. At 192 spheres and angular cutoff 6 our ratio is about 0.99506770. Sampled boundary errors and finite truncation comparisons cannot certify the infinite-length or even the continuum limit. The earlier pair-law tests are run separately.

## Finite brackets

Run `python3 -B verify.py brackets.json` with a nonempty JSON array of five-element rows. Use the following order.

1. Number of spheres, an integer from 3 through 128.
2. Model name, either `RPY` or `Oseen`.
3. Positive integer numerator of the strict lower bound on the ratio.
4. Larger positive integer numerator of the strict upper bound.
5. Positive integer denominator shared by both bounds.

The checker constructs the force-coordinate metric and skew form on the full zero-sum space. It certifies a negative direction for the lower test and positive definiteness for the upper test, all in real balls. It can be inconclusive near an exact pivot zero. The certificates concern finite pair models. They do not test the exact Stokes swimming limit.

## Additional checks

- controls.py tests shifted intervals, the wrong model and malformed inputs.
- independent.py recomputes the optimum in arm-length coordinates, tests finite-amplitude convergence and reconstructs the towing profile by prediction.
- sphere.py checks the isolated-sphere solution, traction, RPY spherical average, the curvature used in the drag bound and two ratio identities.
- log.md and actions.jsonl give selected development history.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing. The restatement, new finite computations and checks used OpenAI Codex (gpt-6.3-astra xhigh), Python, NumPy, SciPy, python-flint, Ruff, TeX Live, Poppler and GitHub CLI.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
