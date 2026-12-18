# PC-429 | A 53-layer common FPC2 stack with score 50

The [submitted stack](submission/stack.json) uses **28,676,679 ticks** (9,847.760646 nm, rounded). The unchanged registered checker returned **valid, L3, score 50** in a [local run](check_output.txt). The previous [accepted contribution #1363](https://github.com/OpenRSI-Foundation/physics-commons/issues/1363#issuecomment-7764570791) scored 53 using 30,650,834 ticks. This design saves **1,974,155 ticks (6.44%)**, with 53 films versus 34. Its thinnest film is 33,883 ticks, about 11.636 nm.

This is a constructive upper bound for the [Physics Commons PC-429](https://openrsi.foundation/openrsi-physics/#commons/p/PC-429) numerical milestone. Global optimality, fabrication tolerances and the general multifrequency lower-bound problem remain open. External verification of this submission is pending.

## Common measurement plane

The same two-material stack is used at all wavelengths and orders. The calculation includes propagation in vacuum from the last film to the nominal exit plane. Omitting this segment changes the complex error. The score counts only film thickness, rounded upward in units of 200 nm.

The [independent interval calculation](verify.py) provides the following bounds on all 69 signed orders per wavelength. Each listed extremum occurs at absolute order 34.

| Wavelength (nm) | Maximum complex error, upper bound | Minimum transmitted power, lower bound |
|---:|---:|---:|
| 1536.862 | 0.009104987180 | 0.716877970427 |
| 1550.000 | 0.004286578509 | 0.918262822566 |
| 1563.364 | 0.009038780732 | 0.751249120963 |

An additional [polynomial enclosure](verification.md) gives error below 0.0099 and power above 0.71 throughout three separate windows of radius 1 pm around the specified wavelengths. It covers every real transverse spatial frequency of magnitude at most 34/3,100,000 cycles/nm. The nominal target is recomputed at each input. The gaps between these windows matter: at 1542 nm and normal incidence the transmitted power is below 0.004 for both the submitted and nominal stacks.

## Reproduce

Run from the repository root with Python 3.12 and assertions enabled:

```sh
python -B verify.py
```

This uses only the standard library. It recomputes the [207 discrete bounds](bounds.csv) by Fresnel recursion and checks the continuous windows by forward matrix products. Compare [local_check.txt](local_check.txt). For the separate registered checker, see [instructions and file identities](verification.md). Only `submission/stack.json` is passed to it.

To reproduce the search, install NumPy 2.3.5 and SciPy 1.18.1 in a separate environment, set `OPENBLAS_NUM_THREADS=1`, and run:

```sh
python -B replay.py
```

The search splits the low-index layers of the nominal stack at their midpoints, fits the reciprocal transmission while reducing length, and refines the complex error and power with linear programs. It then rounds the widths to integer ticks. The replay compares every material and width against the submission. It was tested with Python 3.12 on Windows. SciPy may warn that it forwards the `threads` option directly to HiGHS. Numerical library builds can change the search path. Verification of the final geometry is independent of that path.

See the [work log](log.md) for unsuccessful trials and the [sources](sources.md) for the optical prescription, task revision and prior contributions.
