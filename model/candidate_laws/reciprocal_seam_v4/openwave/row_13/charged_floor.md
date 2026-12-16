# A recurring opening between charged holders

**Pick any continuing count t. On fresh trials choose t or t+7 fairly.
An internal zero-charge seat with an exposed electric cut occurs with
probability above 11% on N and 8% on P.** The lower bounds hold on both
full inventories at any age. The groups can move, touch and change
their constituent order. An escaped neutral upper alone cannot trigger
this test. A gap between two electrically screened groups alone also
cannot trigger it.

[Calculation](charged_floor.py) · [Receipt](charged_floor.json) ·
[Checks](test_charged_floor.py) · [Separated cores](floating_split.md)

## 2a · A terminal bit and its electric price

Use the [registered path](front_gap.json), Level 202 r7904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park 1557807087 with an upper on N or lower on P. From 1557807085 to
1557806862 use the 456 mobile seats in path order, six positives,
two lowers and one upper on N or one lower and two uppers on P,
and vacancies elsewhere. Use incoming cut 0 or −3 in thirds
respectively, zero total exterior, parked faces and all seven
registered matchings including waits. This includes the
[unmarked low pairs](free_pair_gap.md). These are simulated follow-ups.

At the single chosen stop the holders compare charges and electric
reports. Count a hit for **any** zero-charge seat strictly between
charged seats with cut reading nonzero modulo four. Both adjacent cuts
agree there. An upper and a vacancy give the same answer. Count all
attempts. Errors below half a third resolve the signed integers.
With ideal instruments 100 independent attempts miss every hit with
probability below .00024 on either inventory.

All charged increments (+1, −3) equal one modulo four. Thus a miss
means the first r charged seats are consecutive and the last four
charged seats are consecutive, with r=4 N or r=3 P. Only after charged
rank r can an inner neutral seat evade this test. That cut may still
carry a multiple of four. The test does not count exterior tails.

Write B for the sum of the 455 squared mobile cuts. One cut after each
charge except the last costs at least 1,4,1,0,1,4,1 on N and 4,1,0,1,4,1
on P by the same residues. A hit adds at least one. Hence at the fair
stop **mean B exceeds 12.11 N or 11.08 P**, including any interference.
The [electric term](../../SPEC.md#the-local-comparison) is B/108 in
generator units. The active exchange and changes of matching have
separate prices. This is an instantaneous floor, without a conservation
assumption or a claim of irreversible breakup.

## 1 · One return for every preparation

Let S project on misses, F be the seven unobserved writes starting at t.
We prove ‖SFS‖ < b, with b=.78 N or .84 P. Then S and F†SF have
projector sum norm below 1+b by the two-subspace Gram bound.
Subtracting the two miss rates from two proves the stated comparison.
For an input known to miss, the next return hits with probability
above 1−b², or **.3916 N and .2944 P**. With an actual repeated check
whose miss output remains in S, the probability of m further consecutive
misses is at most b^(2m). That last assertion concerns monitored copies.
None of these bounds excludes a localized distribution with tails.

**Block comparison.** Resolve occupied charge versus zero only. Each
link acts once per sweep, so the input and output charged counts on
its left determine the transfer across it. This fixes a unique binary
route for each compatible endpoint pair, as in [the path proof](sweep_cuts.md).
All internal colour, neutral, charge-order and electric alternatives
remain coherent. Across unequal bits either the transfer or stay block
is a weighted permutation. Each transfer has norm at most 1/√2 and
each stay below .71. Both cuts before and after lie in [−6,6] and
differ by at most three, so the squared-cut change is at most 27.
Use g=π/4, g² ≤ ω² ≤ g²+1/64 and the registered
hop rate (g sin ω/ω)². The test checks the lower bound by a rational
sine inequality. Equal bits permit the full unitary.

Each consecutive run can shift by at most one, since a larger shift
would change a prefix or suffix by at least two. A shift by one
requires every member to cross, in sequence from the advancing end.
Use .354 for a triple and .25 for a quartet. For a stationary run
count a .71 stay on its outer flank unless against a wall. Count
another on the inner flank only when the gap is positive at both
stops. In that case the other run cannot temporarily invade this
flank, since its required crossings are fixed and each edge acts once.
When the runs touch at either stop drop the inner stay entirely.
The counted contacts for the two runs are disjoint. Multiply the
two factors. Bounding each output component by the sum over input
component norms gives a nonnegative comparison matrix.

**Finite certificate.** Adjacent possible starts of a length-r run
are linked only when the r intervening service times are strictly
monotone in the required direction. Consecutive links share at least
two times, so each chain has one direction. A chain of n starts has
n+r−2 strictly ordered times when n>1, hence n≤9−r. Pad the left
chain to n=9−r by adding starts on the right and the right chain
to five by adding starts on the left. This retains outer wall
positions. Missing transitions may be added to increase the bound.

Index padded starts by i,j from zero. The gap is k+j−i. Keep only
nonnegative gaps. It suffices to test −4≤k≤n because k≥n gives
strict separation throughout. If k<n, the two chains cannot both
reach their outer walls on a path of at least 17 seats. Indeed both
walls would give minimum gap at least 17−r−4−(n−1)−4=1.
Allow either wall in this case and both for k=n. Giving a wall
removes a stay penalty and so covers chains with neither wall too.

The checker uses 76 N and 84 P matrices of size at most 30.
For each integer matrix A in units of 10⁻⁸ it checks
AᵀAv < (10⁸ b)²v entrywise on a positive integer vector v.
Start at ones and iterate AᵀA to find v. The weighted row-sum bound
then proves the certificate. It covers any such seven-layer order
and any starting phase, on paths of at least 17 seats.

## A held comparison on the actual last ten

Place the uppers at the far left, and pack the charged words
CCLCCCLC on N or CCCCCLC on P against the right wall. C is a
positive, L a lower. Use colour 1 for the direct replay. At release
the detector misses. At the first return it hits with probabilities
**.499996272 N and .499906798 P**. Suppress only the exchange through
the left edge of the charged block, keeping its electric wait, and
both become zero. This suppression is a counterfactual detector check.
The bound above uses the unchanged seven-layer schedule.

Indeed the entering cut sees a positive hop from 448 to 447 at B on N
or 449 to 448 at A on P. On N the earlier internal pair was positive
at both ends. Its link cannot refill the hole. On P the hole can
advance to 450 at D but the next link already fired at C. Either
hole exposes a nonzero residue. Without the first hop no hole appears.
The squared-cut changes are +1 or −5, giving the stated predictions.
The replay exponentiates the registered generators on 446…455. No
charge can travel farther in this sweep. The remote neutral motion
factors out and omitted electric cuts give only common phases.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.charged_floor`.
