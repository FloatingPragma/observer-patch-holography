# Independent audit of the two-contact meter

**The assigned meter predicts all 598 signed changes, including their magnitudes.** The archive resolves every primitive charge difference between a vacancy and the five single letters. The held bank contains every ordered pair of single letters. The normalization is forced in the tested two-contact class. The identification of that class with the electric response remains conditional.

[Independent script](audit.py) · [Audit record](audit.json) · [Primary readings](comparison.json) · [Route controls](paths.json) · [Claim and controls fixed before replay](DESIGN.md)

## A different derivation

Compare a resting probe with one booked exchange against an independent reference. Write $\rho$ for the probe's preparation and $A$ for the reference. Resolving the exchange in the two index orders gives $\mathrm{Tr}[(\rho\otimes A)\,\mathrm{SWAP}]=\mathrm{Tr}(\rho A)$. For a sharp probe $i$ the fringe is $A_{ii}$. Only matching entries contribute and each has zero electric increment. An unmatched entry remains orthogonal even if its electrode is ignored.

Take two normalized references $A,B$ supported on the five single letters. The score is $A_{ii}-B_{ii}$. If the lower reads −1 before rescaling, positivity gives $B_{\ell\ell}=1$ and $A_{\ell\ell}=0$. Thus $B$ is the pure lower. The neutral upper reading removes the upper from $A$ too. Equal readings on the three remaining letters now force each to +1/3. Sharp comparisons fix the diagonal. Equality for all coherent colour directions would also force $A=I_3/3$ there. One tip of an independent six-colour singlet supplies that stronger reference. Its marginal commutes with every colour rotation, has trace one and has no weak component.

Even if the lower contrast is only $-e$ in meter units, both single references still have trace one. The diagonal sum gives $3c-e=0$. [The Lean proof](Routes.lean) extends this counting argument to signed contact panels with equal bypass totals. The physical reduction to such a panel must still be checked. On a tree, deleting the returned probe leaves the same edge increments whenever the remaining final assignment agrees. On a cycle this inference fails. The enrolled five-edge control retains a circulation of −4 on a material match. The two equal-length programs with different bypasses also allow zero colour response with the same weak readings. Matching the number of bookings alone does not establish equal bypass totals.

## Rereading the held electrodes

The independent reader starts from the pinned Level 202 manifest, both 4,096-row material windows, reciprocal slots, ranks and keys. It reproduces the sharp shot-zero labels directly from the [archive producer](../../../coupled/electric_run.cpp) and forms every prediction **before opening the electric array**. No prior gate list or meter routine is imported. The strict electrodes give 67 zeros and 67 readings of −3, fixing the raw unit. Reversing each booked move restores both original electrodes. The two ordered prediction hashes agree with the primary analysis. This is a bounded reread of the selected records. It verifies the manifest and small calibration file, without rehashing the entire arrays.

| Comparison | Sample | Observed support | Meter errors | Alternative magnitude errors |
|---|---:|---|---:|---:|
| Initial vacancy | 67 | All five arriving labels | 0 | 37 |
| Held single against single | 531 | All 25 ordered pairs | 0 | 252 |

The 67 arrivals give 15, 13 and 9 examples of the three colours, 13 uppers and 17 lowers. Assign zero to vacancy. Each received difference from vacancy fixes one potential. Every reverse difference and single-to-single change equals the corresponding potential difference. The unique six-entry result is $(0,1/3,1/3,1/3,0,-1)$ in weak units. These comparisons use sharp preparation labels recovered from the simulation keys. The local material openings alone do not reveal those labels. The 598 records are a replay with the same shot convention as the producer. They are not 598 independently performed SWAP interferometers.

On the complete Level 1 graph the three certain odd responses pick the pairs in each of the four preparations. Their common neighbours and the recorded weak placements give all twelve signed cuts. The predicted totals are 0 and +1, with sums of squares 2/3 and 1 respectively, in both packings. More generally, on the stated triplet alphabet any colour singlet has tip count divisible by three because the scalar colour rotation of order three acts trivially there. Each such exterior charge is integral. Which cuts enclose a confined singlet is a separate premise.

## A second occupied reference that changes the answer

Retain the positive colour mixture and choose the negative reference uniformly between the lower and the double. Both references are occupied. The latter now extends outside the single-letter aperture. The raw lower and double each read −1/2, with zero on the vacancy and upper. In its own weak units the meter gives $(0,2/3,2/3,2/3,0,-1,-1)$. The double agrees with the sum of the two weak readings. Both meters conserve their totals on all 153 material terms including identity arms. This alternative preserves **all 598 pulse signs** and misses **289 magnitudes**. Its Level 1 regional totals would be 2 and 3, still integral. The absolute lower fringe distinguishes the meters even before the electrode comparison.

**OW-12 judgment.** The fresh evidence establishes a fractional constituent meter from exchange and agreement with the entire sampled primitive response on the registered electric kernel. The changed reference is an instrument control. The [changed electric couplings](../closed_components/README.md) separately test the dependence of the electrode itself. The electric implementation still fixes which coupling the archive uses. No independent selection of the equal-bypass single-letter comparison as the electric source, or proof that the measured sector stays confined, follows here. Retain local Partial and expected 🚧. The [published guidance](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#readings-routes-and-theorem-led-rows) permits the observer route without claiming string winding.

From the RER root, run

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_12.exchange_meter.audit --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
~~~
