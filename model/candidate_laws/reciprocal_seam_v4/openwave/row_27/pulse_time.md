# Can a receiver measure switching work before the source settles?

**On a specified four-holder guide the answer is yes, in fourteen matched counts per trial.** Two preparations give identical joint position tables at every unpulsed stop through count 17. They also agree on every conserved sweep population and on the average price of the first sweep. Yet switching from contact B to C changes the price by +.30895 on one and −.30895 on the other. A pulse at 925 and terminal reports at 950 recover both signs and predict later readings.

[Rates and withheld reports](pulse_time.json) · [Construction](pulse_time.py) · [Checks](test_pulse_time.py) · [Six stationary stops](remote_work.md) · [Three action derivatives](../row_26/visit_balance.md)

## What the observers do

Use the [same junction](remote_work.md#what-the-two-holders-do) on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each address. One colour and one neutral upper occupy four holders with every electric write included. Use the same fixed exterior and aligned continuing local records. A, B and C visit 917–925, 917–950 and 919–917 respectively. The tests are simulations on those contacts.

1. Prepare a fresh copy. Let i full sweeps pass. At 925 apply either +π/2 or −π/2 on just one alternative, chosen from colour, upper or vacancy. Keep no record of which alternative was occupied. The colour phase acts equally on every colour orientation and can use the incident electric reading. A vacancy phase is equivalent up to a common phase to marking both occupied alternatives with the opposite sign.
2. At 950, after another 3j+2 counts, report colour, upper or vacancy. Keep every trial. Use the colour and upper frequencies **separately for each pulse sign**. The two frequencies fix the vacancy rate.
3. Use all nonnegative i,j with i+j ≤ 4. Each trial ends by count 14. This takes 90 settings, each requiring repetitions. A second version omits the vacancy pulse and uses i+j ≤ 5. It takes 84 settings and at most 17 counts per trial. Neither version needs a stationary input, a parked reference arm or a random delay.

These are supplied phase plates and timings, separate from the registered free exchanges. The readings estimate prices on **unpulsed copies**. Independent direct checks use the mean electric square divided by 108 and the odd exchange frequency times π/2 at each visit. Taking earlier sharp readings on the same copy changes the experiment.

## Why the receiver suffices

For every setting take the indicator of each terminal answer back through the visits and pulse by conjugation. Put the identity first and stack the real and imaginary coordinates of these effects as the rows of M. Use the same coordinates for a desired reading Y. The rows of Y M⁺ multiply the vector of frequencies starting with 1. The [test](test_pulse_time.py) checks that Y M⁺ M reproduces Y to within 10⁻¹⁰ in Frobenius norm. This bounds the absolute error on any normalized input in the sector, including coherent superpositions and mixtures.

Both matrices span the 144 real directions of the Hermitian operators on the twelve placements. Their least nonzero singular values exceed .0091 and .0432 respectively. The receipt uses ascending i then j, labels in the listed order, negative then positive pulse, colour then upper outcome. Divide the stored rates by 10¹⁰. For each target, an error ε in each rate changes the forecast by less than 399ε at 14 counts or 76ε at 17. These bounds assume the stated calibration of pulses and dynamics. They exclude uncertainty in the model itself. The numerical identity on operators is the test of the receiver. No global clock or independent access to the input is required.

## A pair that defeats position readings

Use the difference C−B of the unpulsed visit price operators pulled back to launch. Subtract its orthogonal projection on the span of all sharp unpulsed placement indicators at counts 0 through 17, the twelve sweep line projectors, the initial price A and the mean of A,B,C. Scale the Hermitian remainder D to operator norm .9. The two supplied mixtures (I±D)/12 are positive and normalized. This selects a demanding contrast with no fit to the receiver rates. The exposures at 20 do not enter the selection or the span of the decoder inputs.

| Quantity inferred on the two preparations | Plus | Minus |
|---|---:|---:|
| A, radians per matched count | .666073 | .666073 |
| B | .511599 | .820546 |
| C | .820546 | .511599 |
| Stationary mean | .666073 | .666073 |
| Stationary C−A | 0 | 0 |
| Colour at 20 | .245012 | .254988 |
| Upper at 20 | .272998 | .227002 |

For the last two reports use a positive phase on the upper at launch and read 950 at count 20. Direct propagation from the placement swaps and electric writes checks all unpulsed tables, all pulsed rates and both predictions. At ε = 10⁻⁶ the two protocols separate even the closer held pair. The equal stationary values show why averaging alone loses information about work during motion.

## Can the same instrument finish earlier?

At 925 an arbitrary local diagonal phase commutes with B and C. Slide it to just before the next A. The outcome at 950 commutes with A and C. Slide it back to the last B. If the phase acts after that B, the unpulsed rates suffice. Through count 13 the last usable B ends at count 11.

Include all unpulsed reports from launch. At each allowed placement of the pulse the most general diagonal phase changes a terminal indicator M by a sum of cross terms. For each pair of distinct alternatives r,s take the Hermitian real and imaginary parts of Pᵣ M Pₛ and transport them back to launch. These span the effect of every phase choice. Together the earlier measurements have numerical rank 131. Project the stationary mean off that span and build two mixtures as above. All earlier rates agree within numerical error while the stationary means differ by **more than .093**. With just a single colour or upper phase of arbitrary angle, the corresponding rank through 16 counts is 133 and the gap exceeds .071. Zero and ±π/2 span the constant, cosine and sine terms for that restricted phase.

These are numerical horizon tests for a repeatable unknown input, a single local diagonal phase per trial and one terminal reading at 950. Other detectors, multiple interventions or a known preparation can change the bound. A common price shift per count remains invisible. Neither the sign change nor the later signal identifies gravitational stress, a light path or absolute rest energy.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -W error -m "$p.pulse_time"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_pulse_time"
~~~
