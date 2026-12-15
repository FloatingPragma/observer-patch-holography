# The effect of one contact on what 290 records

**One controlled wait lets 290 recover all six invariant comparisons in five visits.** The ordinary launch needs six visits for this one-holder question. The same five-delay protocol predicts both the sixth ordinary reading and the change in the fifth reading per radian of contact exposure. Moving the controlled wait to the first or last visit fails.

[Response from the exchange action](return_action.py) · [Instrument and controls](test_return_action.py) · [Linear implications in Lean](ReturnAction.lean) · [Ordinary protocol and data](return_modes.md) · [Survey application](return_survey.md)

## 2a · What to keep on the clock

Use the same Level 4 guide 288–291–290–481–483–480, numbered 0…5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the six charges equal and the exterior fixed. Use equivalent fresh copies of the same preparation. On each copy observer 290 asks about the same [random ray](pair_triple.md#local-terminal-measurements) at launch and after the chosen number of visits. Read three times the probability of two yes answers. Retain every trial. These are calculated follow-ups.

Use the ordinary visits B,A,B,A,B for delays 1 through 5, giving r₁…r₅. On one more batch use delay five but hold contact 23 on visit **three only**. Contacts 01 and 45 still turn. Keep both waits in the records, and all electric terms, as in the [single-contact intervention](../row_15/nine_balance.md). Call this reading h. This timing control is supplied by the apparatus. The [ordinary minimum](return_order.md) concerns launches without that control.

## 1 · Where the action enters

With P=(I−swap₂₃)/2 the [registered generator](../../SPEC.md#the-local-comparison) contributes 2gP on this equal-charge contact, with g=π/4. The phase paid on the odd component is θ=2g. All electric terms contribute only a common phase here. With the first measurement included, write X for the input to this turn and D for the second yes effect pulled back through the later turns. The instrument averages

    3 tr[D exp(−iθP) X exp(iθP)].

Thus the return is b+c cos θ+s sin θ for every preparation. Its derivative per radian of odd phase lag at the ordinary θ=π/2 is −c. The derivative with respect to g is twice that amount. It also equals half the whole-swap reading less half the hold reading. This derives a response to varying one term of the discrete action. No continuous exposure dial is required to check it. A whole swap and a hold are supplied controls. No physical conversion of the exposure angle to elapsed seconds is assumed.

Assume the common colour rotation average of the launch, or of the difference being tested, is permutation invariant. In the [seven comparison coordinates](return_modes.md) normalization n is one for a launch and zero for a difference. Form the column z=(n,r₁,r₂,r₃,r₄,r₅,h). The two predictions are

    r₆     = (1106611, −2485925, 976780, −598191, 569912, 698208, 1210608) · z / 1822464
    slope  = (−18592, 36961, 9478, 5850, −15376, 4864, −20832) · z / 21696.

The exact exchange calculation multiplies the word amplitudes, sums over ray settings and uses the seven product probes to fix the response coefficients. The tests check each integer row in the Lean hypotheses, the two withheld coefficients and an extra exposure of .93 radians. Lean proves the two linear identities and uniqueness given those response rows. The error gains on measured rates are below 3.59 and 4.31 respectively, excluding normalization. The checks do not formalize the detector or its identification with a physical source.

### A direct control

On the two B mixtures in [the word receipt](return_modes.json) every five-site marginal agrees. So do all five ordinary returns and the mean unprobed contact action. The signs below use plus less minus. They concern replacement of the middle 23 turn only.

| Operation | Scaled return difference |
|---|---:|
| Wait | 113/8398848 |
| Ordinary turn | 0 |
| Whole swap | −13/1049856 |
| Ordinary turn and whole swap | 3/2799616 |

The derivative is −217/16797696 per radian. The predicted sixth ordinary contrast is about +.00000893724. Absolute error below .00000672 per scaled wait reading resolves the wait contrast. To verify the sixth prediction against zero using the five-delay inverse, per-arm error below .00000124 on every input suffices. A comparison with a noisy independent sixth reading needs its own additional allowance.

At the last visit a hold isolates 290 from all remaining turns, so h would just give r₄. A first-visit hold gives r₄ on the specified invariant class as well. Neither restores the lost comparison. At the middle visit a whole swap or the ordinary turn composed with a whole swap also yields full rank, subject to the required booking and clock accounting.

### Why even controlled exchanges need five visits

Restrict to contacts on this path, with disjoint nearest-neighbour exchange turns per visit, arbitrary local angles or waits, and the one initial and one terminal question at 290. Only 290 is interrogated. The input after the common rotation average commutes with every exchange. A turn disjoint from the support reached so far by the first question can be commuted back and cancelled on the input. A turn outside the backward reach of the final question cancels at the output. For contact 45 to remain, the list must contain 23,34,45,34,23 in order. With four visits the comparison therefore depends on at most the first five slots. The [two classical mixtures](return_modes.md#a-control-invisible-to-all-five-holder-groups) have identical marginals there and different invariant means. No such shorter one-holder protocol can recover them all. This argument leaves other interventions and multi-holder readings open.

## 2b · Limit

A probe changes which correlations the later dynamics can reveal. The nonzero response of this measured history coexists with identical unprobed contact prices. The calculation provides a local test of the action. It does not determine the metric that assigns physical durations or the stress in that metric.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.return_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return_action"
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ReturnAction.lean
~~~
