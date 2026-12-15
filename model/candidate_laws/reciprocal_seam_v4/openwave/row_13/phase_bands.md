# Can a separated preparation reproduce the free return phase?

**One sweep can agree exactly. Two distinguish the preparations at every age.** On the charged N and P guides a supplied separation reproduces the entire complex one-sweep return on the two original lines. It also preserves the neutral-sector probabilities. Yet all three tagged groups are separated for the next 21 counts. A second delay distinguishes even the full twelve-dimensional space used to make the control.

[Inputs and measurements](phase_bands.json) · [Calculation](phase_bands.py) · [Independent checks](test_phase_bands.py) · [Earlier compact groups](three_returns.md)

## 2a · One more comparison

Use the [Level 202 path](front_gap.json), radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Park 1557807087 with the upper on N or lower on P. Number the others 0…455 from 1557807085 to 1557806862. Keep the exterior zero, faces parked, all electric writes and the priority matchings A…G. Supply the [two low lines](free_pair_gap.md) X at 446…455 before A. Allow any superposition or mixture. Each holder counts continuing records, including waits. After release there is no intermediate survey or drive.

On fresh copies use the [coherent bypass](free_return.md) with the same phase compensation 7×446 k²/108 per sweep, k=0 on N or −3 on P. Call the compensated free sweep F. Select a delay of one or two sweeps with equal probabilities. Apply the extra phase z or z² respectively, z=(8+15i)/17. Score the destructive port +1 and the other −1. Count all trials.

    Mean M = −Re(z⟨F⟩ + z²⟨F²⟩)/2.

| Preparation | N | P |
|---|---:|---:|
| Original pair, any input | >.369 | >.309 |
| Any combination of the separated controls below | ≤.25125 | ≤.25125 |

Both bounds persist after any number of free sweeps because the comparison commutes with F. For a stop partway through a sweep conjugate F by that prefix, i.e. run the next seven visits starting at that offset. The bypass and phase standard are supplied. Randomizing the relative phase erases the difference. The settings and preparations were chosen after exploring the calculations.

The receipt gives the two matrices X†FʲX in real and imaginary parts times 10¹⁰. At the first opening C the member entering 445 encounters the next outward link only at B of the second sweep. A departure there cannot return in time. The calculation retains that stay amplitude. The check propagates both extra places explicitly and agrees to 10⁻⁹. The smallest score eigenvalues are .369919 and .310226 to six decimal places. Each score matrix can also be reconstructed from the two input lines and equal combinations with relative phase 1 or i. Absolute mean error .0002 per probe including numerical, preparation and reference uncertainty costs at most .0008 in operator norm by the two-by-two row sums. These are required tolerances. Even a separate .01 error per arm on the final mean comparison leaves a gap.

## 1 · A control with no sharp flanks

Each of four columns W has the same nine ordered ranks. Write C for a positive, U for an upper and L for a lower. Use CCU, CCL, CLC on N and CCU, CCU, CLC on P. Use the [joint even ray](separation_work.py) on the three pairs of positives in the colour singlet. The receipt lists each rank's allowed places. Use uniform positive amplitudes for U. The four places of rank seven label the four columns. Ranks one, two and four use the square roots of weights below.

Grow the full support of each rank whenever an active contact can take it outward, from seven counts backward to 28 forward. Even these enlarged intervals have a vacancy between every two ranks. For every vector in

    D = span{F⁻¹W, W, FW}

the [three sign and group tests](tagged_open.md) therefore succeed at any chosen count 0…21. At least 24 vacancies separate adjacent triples and at least 22 remain at either wall. Read the ranks and signs on separate launches from the fringes. The groups may spread internally. Their members do not need to touch or remain compact. The inverse visit in this definition specifies the launch, with no backward operation during flight.

For a rank at x let Δ be the jump in squared field across that rank. Summation by parts gives electric price −Σ Δx/108 with zero field on the right. The ranks stay ordered, so each Δ is fixed. Their evolutions factor into independent single-rank turns with these linear potentials and exchange generator π(I−Swap)/4. This includes the electric waits. It holds on the indicated cones even with coherent alternatives for each position.

For ranks one, two and four use lags three, two and one sweeps respectively. On each rank none of its three listed starting places can reach another by its chosen lag. Let a,b,c be the three complex diagonal returns. Use weights proportional to

    Im(conj(b)c), Im(conj(c)a), Im(conj(a)b).

All normalized weights exceed 1/4 by 128-bit interval arithmetic. These areas put the weighted sum exactly at zero. Consequently W†FʲW vanishes for j=1,2,3, each through a different rank. The twelve columns in D are orthonormal. At lag four, the product of the absolute returns of ranks five, eight and nine bounds ‖W†F⁴W‖ below .005. Every other factor is a contraction. The tests recheck with dense single-rank exponentials.

## Why the first delay misses the split

Let T=X†FX. The norms on N and P are .67439 and .67734. Even .002 operator error leaves both below 1/√2. For C=√2 T form the unitary

    V = [ C             √(I−CC†) ]
        [ √(I−C†C)         −C†   ].

Unitarity follows by the singular value decomposition. Write E for the first two columns of the four-dimensional identity. Prepare

    Y = (F⁻¹ W V/2 + W/√2 + F W V†/2) E.

Then Y†Y=I and Y†FY=E†VE/√2=T exactly. This is a construction for any exact T in that norm range. Using an approximate T transfers its error directly to the matched matrix. Reversing the signs of both outer terms reverses the whole first fringe, leaving the separation guarantee intact.

The [neutral removal comparison](free_sector.md) gives ‖Bx‖²=2 on N and 4 on P, and ‖B²x‖²=12 on P. Indeed the U supports have lengths two on N, one and three on P. Single removals from different supports have orthogonal outputs. Removing both gives twice the product of the amplitude sums. The same norms hold throughout D. Removal commutes across every turn, leaves all charged factors intact and preserves the three zero overlaps and the orthogonality of the rank-seven choices. Thus the probabilities of K=B†B agree with X. This matches the two separate measurements, without claiming equality of fringes conditioned on K.

## Why the second delay works

Write a unit vector in D with four-component coefficients u,v,w on the three consecutive translates. Ignoring only the fourth return, the score is exactly

    (1 − ‖u + conj(z)v + conj(z)²w‖²)/4.

The missing term is −Re(z² u†W†F⁴W w)/2. Its magnitude is at most .005/4. This proves the table for all combinations, even without imposing first-fringe agreement.

There is also a limited all-age exclusion. The score operator lies between −1 and 9/16 by maximizing −(cos θ + cos 2θ)/2. Shift by one and multiply by 16/25 to obtain a binary effect. Its hit rate is at least p=(1+M_min)16/25 on the original pair and at most q=1.25125×16/25 on D. Resolve the inner product between a free input and its normalized projection onto D into the two effects. Cauchy–Schwarz bounds the projection probability by (√(pq)+√((1−p)(1−q)))². At any sweep boundary this is below .990 N or .998 P even allowing .0001 terminal error. A coherent projection onto D is a supplied extra test. This weak ceiling applies only to this specified family, not to every two-gap outcome.

## 2a · What the suppliers pay

At launch X and Y are orthogonal under every K projection by their disjoint charged supports. The [two-pulse reflection](free_sector.md) in the normalized differences on each K sector prepares Y for every input on X. The control is tailored to the calibrated pair. It trades the original preparation for a separated one. It does not show spontaneous production of the three tags.

Use the [same bank convention](charged_reach.md#1--how-the-two-suppliers-compare-their-records) for both pulses together and all switches. Count mean supplier loss on all attempts from before the pulses to the chosen active matching. In radians per continuing record this is the current mean price less the incoming A mean, within the bank tolerance. The enlarged cones bound the N electric numerator below by 1070, and the P numerator above by 1496. Exchange adds between zero and 9π/2. Using the [incoming bounds](diffuse_flight.md) gives at each stop through 21

* N debit above 1070/108 − .928 − .02 > **8.95**.
* P return above 446×9/108 − 1496/108 − 9π/2 − .02 > **9.15**.

The .02 allowance covers vector error .000035 on the pulse and .000025 through the switches, price range 167, and .00012 terminal price uncertainty. P releases part of the parked field cost. This is a signed comparison of supplied preparations including their switches. Transient capacity, phase apparatus and reset work are outside it. Neither sign measures internal binding. The [OW-04 persistence proof](../row_04/SCOPE.md) has a different, equal-charge preparation. A free threshold over all channels, common rest standard and mass ordering remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.phase_bands"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase_bands"
~~~
