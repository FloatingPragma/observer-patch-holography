# Can one receiver price a charged transition from its occupancy alone?

**1950 recovers .00925917 to .00925935 radians per squared electric unit per count.** This interval comes from six charge frequencies on each of two preparations. It predicts a separate phase of the transferred pair, including its deficit, and the change in a two-probe reading on another guide.

[Simulated frequencies](source_meter.json) · [Reader](source_meter.py) · [Five-word control](test_source_meter.py)

## 2a · A closed pulse and two waits

Use the [16-holder formation](../row_02/charged_pair/formation.md) at Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep its strict source, exterior, packed word, alternating cuts f, −3−f and one 1951–1950 opening. Repeat just the [holding matching](../row_02/charged_pair/gap.md) on eight cells. The holders compare continuing counts including waits after the opening. These calculated follow-ups supply the preparation, choice and alignment of contacts, record horizon, circulation controller and ideal charge detectors.

On each fresh trial read only whether 1950 holds a lower. Read at counts 0,1,2, then on three more sets of copies after the following operations.

1. Wait a binomial number of holding counts, the sum of 160 independent fair bits.
2. Do the same, then add j=27 to the cut 1950–1938 by the closed integer circulation listed in the receipt. Visit once and undo the circulation. The return path avoids all holding links. Opening and closing are external operations at the visit boundaries.
3. Repeat step 2 and wait a second independent binomial duration.

No detection during propagation. A failed transfer can never fill 1950 on this matching. Divide the five later rates by the first rate to get conditional probabilities, retaining every attempt. The cell on the left evolves independently. On the right the lower starts at the inner position. Define Z=+1 there and −1 on the outer position. Write x,z,y for the last three conditional means of Z.

## The energy comparison

Let the right cell have a two-level generator with gap Ω, scalar part unknown, and let r be Z on the lower-energy line. The initial sharp transfer has population difference r in the two lines. The random delay suppresses off-diagonals by |cos(Ω/2)|¹⁶⁰. The conditional one-visit transfer away from 1950 exceeds .49, so this factor is at most .51⁸⁰. Even for two waits the error in each bounded mean is below 10⁻²⁰.

Denote by P the transition probability between these lines during the pulse, equal in either direction by two-dimensional unitarity. Then x=r² and y=x(1−2P). The mean increase on returning to the original generator is rΩP. Independently, on the mixed cell the two electric readings f and f+3 shift by j. Expanding their squares adds a scalar minus 3jχZ to the generator, where χ is the common electric coefficient. Other paths contribute constants. The pulse preserves this modified generator. Subtract the opening and closing prices to obtain

    P=(x−y)/(2x),    work/χ=3j(z−x),    G=Ω/χ=|work/χ|/(√x P).

Thus a measured transition, including its population imbalance, sets the work scale in squared-field units. This assumes the electric pulse law. It does not use the unpulsed detuning, a phase detector or an energy ladder. Neither cost of the controller nor mechanical work independent of that law is measured.

For the conditional transfer-away probabilities t₁,t₂ at counts 1 and 2, cos Ω=t₂/(2t₁)−1. Divide every positive lift by G. Assume 0<χ≤1, not the shortest phase. With absolute input errors 10⁻⁹ including rounding, interval arithmetic permits 54 branches on each field and just one common band on f=−1,0. A 25% stronger pulse at −1 alone leaves all unpulsed timings unchanged but yields no common band. Rates beyond the search ceiling are untested. There is no count of experimental repetitions.

| f | Work/χ | G | Predicted packed gap | Separate phase |
|---|---:|---:|---:|---:|
| −1 | 1.11122 | 169.658–169.687 | .00024556–.00024562 | .00024559 |
| 0 | 3.27344 | 169.882–169.887 | .00220888–.00220898 | .00220893 |

The inferred diagonal difference in electric units, sign(work)√x G, recovers 3 and 9 within .00028. Reversing both the field preparation and the pulse gives −3 and −9 and reverses the work. Given the registered positive exchange and the [matched cell cancellation](../row_02/charged_pair/gap.md), the exchange coefficient is Ω√(1−x)/2. The packed word lies Ω(1−√(1−x)) above the lowest transfer. The table tests this on the separate signed detector within its isolation windows. With .0002 added per equal active pair during holding, the six rates stay fixed but the packed gap increases by .0004 because two cells cease to be equal. In contrast a uniform fee per lower shifts every branch by eight fees and escapes even that phase comparison.

**Held two-probe check.** Transfer χ to the [Level 1 instrument](mutual_price.md) with its own phase reference and equal count convention. The predicted change from four to seven shared links is K₇/K₄=exp(−6iχn). Through n=512 the unit interval costs below .00027 radians. Both preparations and all three input mixtures or lines agree at all seven simulated stops. The extra price on 32–35 gives over .0019 radians of error per count. This checks a common incremental interaction. It neither supplies physical momentum dependence nor fixes an energy of adding a stock, a production threshold or an absolute baryon mass.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.source_meter"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_source_meter"
~~~
