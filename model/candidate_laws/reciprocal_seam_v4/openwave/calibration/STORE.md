# What can a second weak stock calibrate?

**A charged transfer measures the cost of displacing an upper relative to a vacancy.** A separate neutral transfer confirms the result, zero on 0–16. Both tests recover a price of 1/18 added at 0. A price of 1/18 carried by every upper leaves both comparisons unchanged.

[Registered contact](../../SPEC.md#the-local-comparison) · [Calculation](store.py) · [Reports](store.json) · [Checks](test_store.py) · [Booked weak turns](../consensus/PORT.md)

## Three transfers on the same bridge

Keep two copies of each single. Enrol only 0–16. Hold every other stock fixed during a trial. Start with colours 1, 1, 2, 2, 3, 3 at 3 through 8, a weak lower L at 9, a weak upper U at 11 and a vacancy V at 12. Use these sharp preparations for the remaining stocks.

| Trial | At 0 | At 16 | Held at 10 | Change of the outward reading at 0 on transfer |
|---|---|---|---|---:|
| Exchange | L | U | V | +3 |
| Lower | L | V | U | +3 |
| Upper | V | U | L | 0 |

Either leave 12 vacant or exchange it before launch with 9 or 3. The incoming reading f from 0 toward 16 equals minus the charge at 12 in thirds. The replay checks the full Level 1 divergence and vanishing circulation on both alternatives of every launch. For the first two trials the electric readings coincide link by link at launch and after transfer. No phases are compared between different exteriors.

At one matched continuing record from release, 0 and 16 report transfer probability p and, on separate copies, the odd probability o of the full exchange including its electric write. Both readings count every launch. Take the exchange coefficient g from the [separate contact calibration](../local_energy/BRANCH.md). Let D be the diagonal price of the transferred alternative less the initial price, in radians per count. Conservation of the one-contact generator gives

    g = p D + 2g o,       D = g (1 − 2o)/p.

This requires a sharp start, nonzero transfer, the calibrated exchange sign and the same two-alternative generator form. Copying the location just before the sign comparison makes o equal to one half. The price inference would fail.

For additive site prices relative to V, write bᵢ(U) for the upper price at i. Subtract the lower trial from the exchange. The common lower displacement and **any** price depending only on the electric readings cancel. The result is b₀(U) − b₁₆(U). The upper trial tests it directly. A dependence on the held stocks beyond the common electric term could break this inference.

| Stock at 12 | f | Transfer p, exchange or lower | Odd o | D, exchange or lower | D, upper |
|---|---:|---:|---:|---:|---:|
| V | 0 | .49969808 | .47349019 | 1/12 | 0 |
| L | 3 | .49728788 | .42085417 | 1/4 | 0 |
| Colour | −1 | .49996645 | .49115865 | 1/36 | 0 |

With g exact and absolute errors at most .001 per probability, the error per inferred D is at most .001(2g + .25)/(.497 − .001) < .0037 on these readings. The indirect uncertainty is below .0074. These are instrument requirements on calculated probabilities.

The first two lower trials determine the quadratic coefficient χ even allowing a constant displacement term. For D(f) = d + χ(6f + 9), the difference divided by 18 gives 1/108. The predicted D(−1) agrees with the held colour trial. Adding E⁴/10000 to the link price makes the held result exceed the prediction by .0312. This tests a field dependence at a single contact. It supplies no intrinsic scale dependence or mass threshold for [row 23](../row_23/README.md).

## Can the field take the charge by itself?

Sum the changes in outward readings over the enrolled holders. Every internal link occurs with both signs. With fixed exterior the sum is zero. The same cancellation holds over a complete closed chart, even if fields circulate. Gauss balance therefore forbids changing L into U with the field alone taking the compensating charge. A second weak holder can change U into L, as in the exchange trial. This necessarily counts one upper in each alternative. Moving the boundary to include a charge receiver repeats the argument on the larger system.

More generally let C count colours, W count weak stocks, U count uppers, and R be the total charge in all other compensating stores. Count a determinant double as one upper and one lower through a strict opening. On fixed C, W and total charge T one has

    T = C − 3(W − U) + R,       U + R/3 = W + (T − C)/3.

Even if each store has an arbitrary nonlinear price Fⱼ(r), add δ per upper and replace each Fⱼ(r) by Fⱼ(r) + δr/3. The extra generator is a scalar on the entire sector. At matched counts every amplitude acquires the same phase, including paths exchanging charge between stores. The conclusion also holds for a sequence with intermediate readings by applying it separately on each common record up to the next reading. Thus calibrating one store against another can determine differences and curvature while leaving a common linear term undetermined. A separately priced reservoir, a comparison outside these fixed totals or an independent relation to another observable would need its own evidence.

The isolated nines in [row 14](../row_14/README.md) and [row 15](../row_15/README.md) differ by one upper. The complete comparisons include the companion. This experiment leaves their isolated price difference open.

## Replay

These are prepared follow-ups on Level 1 of release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From the research repository, omit `--mounted` to check deposited data only.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.store --mounted
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_store.py
