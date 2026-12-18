# PC-429 | Work log

This is a technical summary of the search, including unsuccessful approaches. The numerical replay starts from the nominal prescription.

## 16–17 December 2026

I reconstructed the nominal four-cell stack from the quarter-wave specification in Hogan et al. Its 33,542,000 ticks matched the published reference. I used the published totals from #1363 for comparison. The 34 individual widths were unavailable. Early searches varied half-wave counts, inserted layers, removed thin films and refitted widths. These calculations used reference planes at the two physical faces of each device.

## 18 December 2026: measurement convention

I checked the registered task and verifier after obtaining access. For a film shorter than the nominal design, the outgoing wave must also propagate through the remaining vacuum gap. Even the 6,799 nm design that passed an expanded range of wavelengths under the earlier convention failed the registered test. The checker rejected four such designs on complex error at the first wavelength and order zero. The nominal control passed at score 58. I included the vacuum path in all subsequent candidate assessments.

## 18 December 2026: search with a common exit plane

1. Directly changing the desired phase of the earlier short designs left large errors. A first successful refit exchanged half waves between low- and high-index layers. A 32-layer example at 31,309,282 ticks returned score 54. The bundled checker marked this as an improvement over 58, but the public comparison was already 53.
2. Inserting extra films in that family gave a 35-layer example at 30,696,015 ticks (score 53). Combining four half-wave removals with two additions and further insertions reached 29,138,643 ticks (score 51), with a film just ten ticks thick. Subsequent refits reached score 50. In parallel I tested a branch starting directly at the nominal recipe.
3. For the design reported here I split the low-index films and inserted zero-width high-index films. This preserved the initial response while providing additional variables. A damped least-squares fit to reciprocal transmission at absolute orders 0, 24 and 34 included a penalty on total length. Corrections along directions with large derivatives reduced nonlinear drift. I removed vanishing films and merged adjacent films of the same material.
4. A linear program used supporting lines for the complex error disks and tangent inequalities for power at orders 0, 16, 24, 29, 32 and 34. After refitting, the first rounded checkpoint had 64 layers. I continued the search with soft length targets of 10,400, 10,200, 9,999 and 9,800 nm. The final fit evaluated 9,216 seeded rounding proposals using the linearized response. The selected integer geometry was then evaluated directly at every absolute order.
5. The last soft target gave 28,676,679 ticks, about 9,847.76 nm. Pushing the same branch to about 9,820 and 9,799 nm produced maximum errors around 0.01012 and 0.01107. These failed trials give no lower bound. The retained geometry passed the registered checker at score 50. All films exceed 11 nm. The independent calculation also checks a continuous interval of transverse frequencies and a 1 pm variation on either side of each wavelength.
6. A wider scan showed deep transmission minima between the three windows. I added a separate interval check at 1542 nm and normal incidence to document this limitation for both stacks.

## Reproduction

`OPENBLAS_NUM_THREADS=1 python -B replay.py` reproduces the selected branch. `python -B verify.py` re-evaluates the submitted widths independently of the optimizer. `python3 -I tests/verifier/check.py submission` runs the separately obtained verifier. See [verification.md](verification.md) for the environment and [check_output.txt](check_output.txt) for the complete local verdict. The published check on #1363 applies to the earlier 34-film design. External verification of the present design remains pending.
