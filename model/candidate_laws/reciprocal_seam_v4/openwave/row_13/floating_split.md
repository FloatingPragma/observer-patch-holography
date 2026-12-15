# Can two compact fragments keep their shape while the gap moves?

**Even if neither address nor separation is specified, two checks seven visits apart average below 76.5% on N and 80.3% on P.** A separate price test on N requires positive mean supply for two compact alternating triples at 97% reliability. Allowing each charged group ten places instead of four lets a controller recover work with 436 certain vacancies between them. This separates a cost of preparing a shape from a cost of distance.

[Exact bounds](floating_split.json) · [Calculation](floating_split.py) · [Checks](test_floating_split.py) · [Fixed flanks](free_return.md) · [Wider screened groups](charged_reach.md)

## 2a · Ask for the cores, wherever they are

Use the [same 457 holders](front_gap.json) on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Park 1557807087 with an upper on N or lower on P. Number the remaining path 0…455 from 1557807085 to 1557806862. Keep the fixed exterior, faces parked and electric writes live. Prepare either [mobile pair of lines](neutral_reach.md) in the last ten places before A. Count continuing records including waits on all seven visits A…G. These are follow-up calculations with supplied preparations.

At the chosen stop ask for two runs of consecutive **charged** places, separated by at least one place with zero charge. Check the following in order from the parked end.

* On N each run has three positives and one lower, in any order.
* On P the first run has three positives. The other has three positives and one lower. The first cancels the parked field in the gap.

This uses the [diameter-three launch aperture](../../research/registered_persistence/SIZE.md) for a charged quartet on a path. The upper signals can move anywhere. The test accepts an upper between runs. Requiring actual vacancies, a wider gap or two alternating colour triples can only reduce the success rate. Read all charges at the terminal stop, keeping the three positive colours coherent for any sign test. Include every attempt. No intermediate readout is made.

| Probability ceiling | N | P |
|---|---:|---:|
| Mean on fresh copies at any count and seven later, arbitrary input | .765 | .803 |
| Repeat after a coarse yes on the same copy, arbitrary input | .279 | .367 |
| Single unmonitored stop at any count, specified low pair | .9945 | .9999 |

The second row uses an ideal first projection onto the success space. The first row tests undisturbed motion without that intervention. The third is a weaker exclusion of near-certainty. The ceilings include .0001 absolute error in the stated probabilities. A conditional rate needs that precision after conditioning.

## 1 · Sum over all translations coherently

Let S project on these charge patterns and F be one sweep from any starting visit. Each link acts exactly once. The initial and final numbers of charged sites to its left fix each transfer of a charge across a neutral seat. There is at most one such transfer per link. Comparing prefixes for the left run and suffixes for the right shows each run can shift by at most one position. The [binary path argument](sweep_cuts.md) allows all internal orders and phases.

A one-place shift of a run of length r needs r transfers in sequence, starting at its advancing end. Each transfer block has norm at most 1/√2 by the [local turn formula](span_window.md). A stationary run must stay at both flanks, or just the one exposed flank at a wall. Its charged boundary faces a neutral throughout the relevant contact. The other run stays separated even during a one-place shift towards it. The two possible squared cuts are in [0,9] by screening. With g=π/4 and w² ≤ g²+(9/216)², the squared transfer g²(sin w/w)² exceeds 1−.708². So a required stay costs a factor below .708 in norm. If both groups shift and temporarily touch, only the required transfers enter the bound.

For each run index a matrix M by its starting place. Put .708 per exposed flank on the diagonal, multiplying the factors. Put .354 for an allowed triple shift or .25 for a quartet shift, zero for an impossible shift. Consecutive possible shifts have the same orientation since their visit lists overlap on at least two links. Thus M splits into bidiagonal blocks. On the deposited path and all seven offsets, the largest blocks have sizes six and five respectively. The calculation verifies positive leading determinants of c²I−MᵀM at c=.832 for a left triple and .726 for a quartet. It leaves room for the second group when counting triple starts.

For each pair of input and output positions the corresponding operator norm is bounded by the product of the two entries. The necessary transfer links and stationary flanks are disjoint. All remaining factors are contractions. Taking norms of the input components and using the triangle inequality therefore bounds the full return by the tensor product norm, with forbidden positions omitted. This gives

    ‖S F S‖ < b,     b = .726² on N or .832 × .726 on P.

The two-projection sum gives the first row of the table from (1+b)/2, and b² gives the second. For the third use the [measured one-sweep contrast and angle bound](free_return.md) with c=.65 or .63. The compensated sweep at any later cut is conjugated by the free prefix, so its absolute overlap is still at least c. All coherent sums in the calibrated pair and their mixtures are allowed.

**Wall control.** The test also exponentiates charge generators with all positives of one colour and uniform neutral order. Take the interior windows beginning at 45 with nine places on P and ten on N, and one extra neutral position on each side. The return projects back into the window. No charge can leave through a guard and return on the same sweep. The test sees actual shifts. Removing the two guard links creates artificial walls and lifts the N return norm above .550. Holding every exchange while retaining electric waits gives certain return. The bounds depend on the schedule and the actual ends.

## 2a · Price of a compact screened division

For the payment test require both triples to pass their alternating signs as well. On independent copies at **one common stop** choose a terminal matching A…G with probabilities (14,21,17,16,9,13,10)/100. Pay for switching to it and read the suppliers. These weights were chosen by exploring the price floors. The choice is independent of the preparation, with no intervening visit. The [conserving apparatus](paid_breakup.md) counts the pulse, all prior switches and this last switch. Its mean loss equals the mean terminal price H minus the incoming A mean h, up to the stated errors. H averages the seven alternatives at the same cut. This is a supplied terminal procedure. It does not measure the largest cost during ordinary free evolution.

For N the [four incoming readings](neutral_reach.json) give .873 < h < .928 in radians per continuing record. At **97%** true success or higher the mean supplier loss exceeds **.026**. Even uniform terminal choice gives above .0008 at 99.99% success. Both bounds apply to any intervening preparation preserving the inventory and paying for all changes under the same convention.

To see this, compress H to success. At a given quartet position index its four coordinates by the lower location. The electric diagonal is (14,6,6,14)/108. Each internal edge contributes its selection probability times g times a matrix. On the two incident lower locations use diagonal 1 and off-diagonal −1. On the other two locations use diagonal 2 by the alternating sign. Each exposed flank adds its probability times g to every diagonal. Exchanges on neutral pairs are positive and can be dropped. A single exchange cannot translate a packed quartet. These matrices therefore bound H on all superpositions. Exact leading minors give above .55 per quartet, or .4668 under uniform choice.

Only the four flank exchanges can leave the success space. The ordered positions of the first four and last four charges identify which quartet moved, which end moved out and the original run. Each such output has one preimage and the exchange includes its reciprocal write. Their orthogonal contributions give an off-diagonal norm at most twice g times the largest selection probability w. By positivity on misses, the mean at success probability p is at least

    p × (two-quartet floor) − 4g w √(p(1−p)).

This allows coherence between successes and misses. The checks reserve .00012 for terminal errors including switch bias. Resolution of p itself must be included in its lower limit.

**Two controls at release.** Each uses a supplied reflection mapping the two incoming lines to two orthogonal targets, as in the [two-column control](free_sector.md). The targets are orthogonal to the launch because their left groups are present. Keep the positives in two alternating colour triples. The pulse and switch allowances are the [same as before](charged_reach.md), including a pulse vector error below .000035. Each intended separation then misses on less than 10⁻⁸ of trials.

* **Compact P.** Put the three positives at 0…2, uppers at 3 and 451 and the quartet at 452…455. Put its lower at 453 or 454. The electric price is 11/108. Even adding 9π/2 for exchanges leaves a mean return above 22 since h ≥ 446 × 9/108. Moving the outer triple removes the long incoming electric segment.
* **Wider N.** Give each neutral quartet ten places at its own end. Sum equally over all placements and lower positions. Include the upper uniformly among the six remaining places of the left or right ten. Positions 10…445 are certainly vacant in both ideal targets. In each ten the mean squared-cut sum is 22. Every internal exchange is even except two positives, which occur with probability 6/90. The inner edge has an occupied end with probability 4/10 or 5/10. The two targets cannot mix under one link exchange. The resulting H is below .835 and the suppliers recover above .03.

The comparison identifies a penalty for **tight packing** on N under this measurement. It leaves the cost of preparing and resetting the instruments outside the account. A freely formed pair of diffuse fragments could still pass a long-gap test. Neither permanent separation nor binding of three persistent constituent tags, physical species or a common mass scale follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.floating_split"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_floating_split"
~~~
