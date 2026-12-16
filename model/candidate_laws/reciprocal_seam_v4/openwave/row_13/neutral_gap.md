# Is the first exposed seat really vacant?

**Yes on a charged arrival at 445 on write three.** For any mixture or
superposition of the two original low lines, this event has probability
above **.372 on N and .401 on P**. A local test using that same arrival
can distinguish vacancy from a neutral upper in repeated trials.
It needs one held reference and no transport into the detector.

[Replay](neutral_gap.py) · [Rates](neutral_gap.json) · [Checks](test_neutral_gap.py)

## 2a · Which arrival

Use the [charged opening](charged_floor.md) and its [456 mobile
seats](front_gap.json), Level 202 r7904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The seven-layer release has parked faces and the same companion
and exterior. These are calculated follow-ups using the particle
team's neutral-reference idea on a different registration.

Stop after C3 without an earlier question. Ask whether X at mobile
445 (1557806145) records charge +1 or −3 in thirds. Through B2 all
mobile stocks are on 446…455. Contact 445–446 first acts at C3,
before 446–447 at D4. Thus a charged X leaves its old vacancy at Y,
446 (1557806147). There are charged holders on both sides.
The cut after X has residue 1 on N or 2 on P modulo four.

The [independent B9 bound](neutral_width.md) gives an upper bound p
on the probability of an upper at 444. Two half-probability hops
imply upper weight at Y on B2 at most 4p. Equal vacancy order on the
low lines gives vacancy weight at most 4p/m for m=1 or 2 uppers,
respectively. Both signs at Y transfer to X with amplitude above
.705. Different arriving charges are orthogonal. Thus the vacancy
event has probability at least .705² times [1−4p(1+1/m)].
Use the [rounded bounds](neutral_width.json) plus 10⁻⁹ and subtract
another .000021 for the terminal projector under the same 10⁻⁵ norm
allowance. This is a first opening at the outside link, without a
first-hit claim about the rest of the guide.

## 2a · Test the vacancy by charge alone

Keep R = 1557806146 parked, vacant and independent, with zero outward
readings. Its [registered contact](../../../reciprocal_seam/openwave/row_04/phase-aperture.json)
to Y has priority 32. The archive supplies the contact. The vacant
preparation is supplied. Freeze the other stocks and release just
YR then XY (priority 45) in alternation. Each of X,Y,R counts continuing
records including waits from this new appointment. Keep all reciprocal
writes, including the electric wait on the inactive link. With a the
incoming cut 0 or −3 and c the arrival charge, the initial readings
on YR,XY are 0,a+c. Fixed outward sums at X,Y,R are −a,a+c,0.
No given charge has been erased or added.

On fresh copies X asks once whether the charge is back. The terminal
probabilities after 32 detector writes are

| Inventory | Arrival | Vacancy at Y | Upper at Y |
|---|---:|---:|---:|
| N | +1 | .458120 | .524288 |
| N | −3 | .072947 | .526347 |
| P | +1 | .658474 | .509161 |
| P | −3 | .222401 | .510028 |

The first column of rates is the held prediction. An upper at Y is
a changed detector input with the same charges. For a control park a
known upper at R instead, then book a whole YR swap after C3. It moves
the upper to Y and leaves R vacant. Four detector writes already
separate each pair. The longer appointment was selected for contrast.
An absolute error below .033 per calibrated rate separates the pure
cases given the arrival sign. Swapping the known reference from vacancy
to upper reverses the columns. An independent hidden fair reference
makes them identical. No single charge return identifies a vacancy.

## 2a · A joint prediction without sorting by arrival sign

Count one if X has charge at C3 **and** charge again after four
detector writes, zero otherwise. Keep every attempt. In the control
move the upper from R as above. The four detector writes use their own
matching after three flight writes.

| Original two-line span | Arrival alone | Joint with vacancy | Joint with upper | Upper minus vacancy, matched launch |
|---|---:|---:|---:|---:|
| N | .3746–.4807 | .0433–.0550 | .0470–.0605 | +.0036 to +.0057 |
| P | .4040–.4645 | .0609–.0703 | .0512–.0590 | −.0115 to −.0096 |

The arrival ranges overlap. With the vacant reference a threshold of
**.058** separates the joint probabilities. The control changes them
in opposite directions. This distinguishes the two prepared families,
including their different incoming electric cuts. It gives no ordering
of their rest masses.

**Derivation.** On separate copies the two lines, their normalized sum
and their normalized sum with relative phase i give four probabilities
of charge c at Y. Call the corresponding two-by-two effect M(c).
A and B leave the charge at Y unchanged. No extra measurement enters
the flight. Let h(c) be the C3 hop probability with half price difference
c(2a+c)/216 and let r(c) be the calibrated four-write return probability
from the [table](neutral_gap.json), using the chosen reference.
The joint effect is the sum of h(c)r(c)M(c) over c=+1,−3.
The charge question separates the alternatives and the detector acts
identically on every positive colour. Electric waits outside the
isolated reader are common within each branch. Use r=1 for arrival
and the difference of the two r values for the matched contrast.
For four probe probabilities A,B,X,Y in the order above the endpoints
are z ± √[((A−B)/2)²+(X−z)²+(Y−z)²] with z=(A+B)/2.
Thus every mixture and coherent combination is covered.

The [low-line reconstruction](free_pair_gap.md) supplies the inputs.
Allow .000021 per probability for the same launch norm error and
numerical allowance, twice that for differences. The table rounds
these bounds outward. Below .0018 additional absolute error per rate
the threshold and both contrast signs survive. For example, reserve
.0007 for calibrated systematic errors and .001 for sampling.
Ten million independent trials per setting bound both sampling errors
by .001 except with probability at most 4 exp(−20) for one matched pair.
This is a sample budget for the proposed experiment.
The fast checks use the four charge readings, independently sum the
detector paths, and verify the missing neutral weight against the
[B9 report](neutral_return.json). The full replay regenerates the
charge readings from both source spectra.

**Later openings.** A destructive extension requires booked routing.
Given any terminal charge layout choose one exposed zero, e.g. the
first, send it to Y and an existing lower to X. Put the other charges
in 447…455 and fill the remaining places with zeros. Adjacent full
[exchanges](../../SPEC.md) realize this permutation, updating every
cut. The tree and fixed exterior force the same detector inputs as
above. Charge-only selection and routing must preserve the target
letter. These extra costs and clock records follow the stop.

For the two rates v and u in a chosen row, score each selected trial
by (return bit − v)/(u−v), scoring zero on all other attempts.
The mean estimates the joint probability of selection and an upper.
Subtract from the selection frequency for a vacancy. Indeed every
reader operation preserves the total number of uppers in the three
sites, so the return effect has no cross term between the two inputs
even with a coherent spectator. The response is independent of the
positive colour. The [recurring floor](charged_floor.md) applies to
the sum of those two probabilities. Their separate late-time floors,
binding energy and mass remain open.

From RER, use one BLAS thread for the full replay.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.neutral_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_neutral_gap"
~~~
