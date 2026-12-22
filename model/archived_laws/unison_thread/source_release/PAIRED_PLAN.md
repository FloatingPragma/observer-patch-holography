# Can the source alter both the movement and a stationary clock report?

**1 · 2a · 2b.** Follow the [fixed order clock](clock/PLAN.md)
and [moving trial](PLAN.md) with a paired choice made only
after the second close. The two earlier experiments use different
preparations. Here the same preparations must account for the two
detectors. The question is whether a changed stationary sign
can be explained by the order of three rotations with the usual
free turn. Do not equate a sign bias with a change of proper time.

## Settings frozen before their execution

Use L1 seeds 1741001–1741384. Cycle through both probe signs in
order −,+, with each of six permutations of the narrow outgoing
errors at 12 from the [release plan](PLAN.md) for that sign.
Run all three source settings. Use initial homes 0,4,12,13 with
loads $1-s,1+s,1+q,1-q$. Same first ballot class and angular
band as in the [fixed order test](clock/PLAN.md). Same two
holds at 12 and 13. Give 13 the same high priority toward 15
on 3 as in that test. Conditional on a hold at 12, prepare
incident pulse magnitudes within 0.01 radian of π/4 on write 2
and π/2 on 3. Use the corresponding conditional Gaussian
quantiles. This apparatus was chosen for contrast from the
known port matrices before the experiment.

* **Clock, 1,152 settlements.** On 3 let 13 move to 15. Order the
  14–15 pair so 15 keeps the opposite deviation. Order all three
  offers at 12 for holding it against incoming singles. Thus the
  12–15 comparison should cancel both without moving the hand.
  Check all three writes and the stationary signs at 12. No
  postselection on the read, contact order or probability.
* **Release, 288 settlements.** On the first twelve seeds and
  all three source settings instead hold 13 on 3. Use the same
  14–15 order. Enumerate the eight equally likely directions
  of the three fresh comparisons at 12 using the same magnitudes.
  Check identical first two local reports between release and
  stationary arms. Predict 28 versus 30 steps toward the ring
  out of 48 for each probe sign under absent versus either source.
  No conditioning after write 3. Complete both legal executions
  for every trial and verify deliveries at 0,4,12,13,15,79.

## Signed response and clock calibration

For each seed score one signed clock chosen by the sign of the
**first sum** of the openings at 0–4, independent of all local
pulse differences, transfer directions, ranks and hand draws.
Never feed this assignment into the detector. The remote source
is the only difference in the preparation between signs. Other
arms are paired controls. The rank at 12 favors 8 then 15 then
16 if $qs>0$, and the reverse otherwise. With the given ports,
the design calculation predicts more negative hand reports for
$s=+1$ and more positive for $s=-1$ across these frames.

1. Test agreement of the final hand sign with $-s$ by an exact
   one-sided fair-sign tail over 384 seeds. Require p≤0.001.
   The null is a common sign distribution across source orientations,
   allowing effects of the probe, the detector and a scalar depending
   on the paired source cost. Assignment must be independent under
   the null. This is a comparison across preparations.
2. Predict the sign probabilities from the three ordered incident
   pulse contrasts at each write, original preparation and the three
   calibrated turns. Check calibration of the total positive count
   with its independent Bernoulli variance, separated by assigned
   sign too. Test a rival that keeps the blank order with identical
   pulse values. Require log likelihood advantage at least log 1000.
   Compare the two signs' pulse values, local ranks and measured
   source and field differences. The source can affect the read
   through order without acting on the clock generator.
3. Allow an additional common factor $b$ in [0,2] multiplying
   the third free turn only. Include the actual order. Exclude a
   value only if the log likelihood ratio favoring the registered
   $b=1$ over it exceeds log 1000. Report an outer confidence set
   and separately bound how well these signs could distinguish
   $1$ from $172/171$. This scale is a sensitivity comparison with
   the [four-station test](../signal_clock/TETRA.md) on a different
   sphere, never a calibration there. No range or gravity claim.
