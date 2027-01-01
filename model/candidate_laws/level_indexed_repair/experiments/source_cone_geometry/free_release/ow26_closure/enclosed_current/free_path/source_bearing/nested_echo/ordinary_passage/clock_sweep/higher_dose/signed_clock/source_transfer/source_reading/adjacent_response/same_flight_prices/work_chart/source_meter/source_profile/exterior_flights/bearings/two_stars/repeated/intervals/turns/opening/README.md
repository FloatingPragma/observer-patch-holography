# The initial neighbours distinguish two equally priced clocks

**2a and 2b · Bounded Level 202, seed 1477.** Two clocks agreed on P's
period, the original flight time, the least energy to predict every
operation at P and the different pulse frequencies. Both passed the
[later source comparisons](../README.md). They disagreed on how
long a payment could take between 7 and 16. **The order of three
payments at 1 and 2 excludes one of them** if we use the same clock
shape across preparations.

This comparison also bounds the total travel time on the second
link, even allowing different durations in its two directions.
It leaves a range of answers. All durations below refer to observers'
proposed periodic clocks.

## A test before buying the source

We chose 1 and 2 by inspecting their hands and doors, then
[announced the test](PLAN.md) before paying. Use a copy of the same
quiet opening **before** the 97-unit purchase at 5. Give seven units
each to 1, 2, 4, 6, 9 and 11. Keep their initial holdings and hands.
The [records](books.json.gz) agree in both sender orders through
settlement, including all 620 payments.

| Observer | First twelve codes | Contact with the other |
|---|---|---|
| 2 | 012345 012345 | issue 2, receive 3 |
| 1 | 345120 345120 | issue 0, receive 3 |

As on the later copies, rotate only the issue labels to start with
the first issue. Both observers now pay each other on their third
issue and hear from each other on their first receipt. Counting
operations from one, the matched payments give

    2.3 → 1.1 < 1.6 → 2.4 < 2.9 → 1.7

The span from 2.3 to 2.4 contains the span from 1.1 to 1.6.
The span from 1.6 to 1.7 contains the span from 2.4 to 2.9.
With positive delivery durations the two fractions spent from
third issue to first receipt must [sum to more than one](../../README.md#what-the-two-observers-agree-on).
This argument allows different local units.

Funding only 1 and 2 gives 162 payments. Their first twelve codes
lose the complete turns. Three matched payments still nest, now at
2.3 → 1.1 < 1.4 → 2.4 < 2.8 → 1.5. The control challenges complete
occupation. It cannot exclude clocks that allow omitted phases.

## Which assignments survive?

Keep the [six original releases][equal] with common flight d for
every delivery. Use phases in the order 0 through 5 with successive
gaps a,b,c,k,b,f and sum T. Transfer only these proportions to the
paid source copies, counting a complete occupied word as one turn.
The nested spans require **c > T/2**. A clock that allows extra
unobserved turns on the paid copies need not satisfy this test.

| Positions in T | Six phases | d/T | 7 and 16, two legs in units of T | c/T | Opening |
|---:|---|---|---|---|---|
| 15 | 0,1,3,10,11,13 | 3/15 | 2/15 | 7/15 | Fails |
| 17 | 0,1,3,12,13,15 | 4/17 | 4/17 | 9/17 | Passes |
| 19 | 0,1,3,13,14,16 | 4/19 | 4/19 | 10/19 | Passes |
| 19 | 0,1,3,12,14,16 | 4/19 | 3/19 | 9/19 | Fails |

The [reader](read.py) checks each candidate against the 115,971
earlier deliveries, both later paid comparisons and the 171 selected
returns under their stated transfer assumptions. Only the two
passing clocks extend to the occupied turns at 1 and 2. Other events
on the opening copy have free positive gaps. The original releases
require b > a and f > k. For positive integer slots the five gaps
outside c therefore sum to at least eight. The smallest possible c
is nine slots. The second row attains the **seventeen-position
minimum**. There is no assumption of minimum size in the law.

The new inequality also suffices for positive delays on any network
of the same occupied turns with alternating lanes. Let the first
issuers start at zero and the first receivers at −T/2. Every receipt
then follows the corresponding issue by at least c−T/2. This
constructs compatible origins on these records. No observer needs
to know the origins.

## Predicting travel on a different contact

Compare fractions of local periods, normalizing the periods to the
same T. Count **transit only**, excluding time spent waiting for
the reply. On the original apparatus the two legs cost 2d. On the
later copies 7 pays on 1 and hears on 4, while 16 pays on 2 and hears
on 3. The [sum of the two delays](../README.md#when-the-return-count-would-measure-time)
is Δ. Adding the phases cancels both origins.

    2d = c+k−f
    Δ  = c−a−b−f
    2d−Δ = a+b+k

Since c exceeds the sum of the other gaps, Δ > b+k.
Since b > a, the difference 2d−Δ is positive and less than 2Δ.
This gives a sharp prediction over the tested timing family,

    1/3 < Δ/(2d) < 1.

For sharpness the reader allows ties only at the following limits.
Use T = 6. The phases 0,1,2,5,5,6 give (2d,Δ) = (3,1).
The phases 0,0,0,6,6,6 give (6,6). Both satisfy all weak timing
inequalities. On the large network use the half-turn offsets above.
Each single-grant path can be dated using the next forwarding phase.
Normalize to the same period and interpolate either limit with the
strict seventeen-position assignment. Order, transfer equalities and
phase dates are linear for these fixed turn counts. Every interior
mixture is strict and the ratio varies continuously. For the original
flight alone the third limit 0,0,0,3,3,3 gives d = 0. Every original
fraction 0 < d/T < 1/2 remains possible. The bound on the ratio
does not fix a distance.

## A cost in energy, conditional on the predictor

Use the [closed predictor at P][clock]. A fixed measurement on fresh
copies must answer the operation code with certainty at every actual
operation on the tested turns. The Hamiltonian is time independent
and bounded below. There is no further input. E is the predictor's
mean energy above its lower bound. It is distinct from any energy
assigned to the travelling signal.

Measure durations temporarily in h/E. The [sharp-answer bounds][speed]
give k ≥ 1/4 for two distinct codes. The unequal gaps a,b of 012
give a+b > 1 and hence b > 1/2. The gaps b,f of 450 likewise
give b+f > 1 if unequal. If equal, 2b > 1 already suffices.
Thus the five gaps outside c cost more than 9/4. Also
2d > a+2b+2k > 2. Restoring units gives

    ET/h > 9/2       Ed/h > 1.

The discrete clocks give sharper answers. For N positions the
reader finds actual different answers at every separation from 1
to N−1 slots. The [uniform moment bound][energy] gives minimum
ET/h = (N−1)/2. If P must also answer whether a receipt is absent,
ask at the six positions per turn on turns 25–88. The word repeats
every eight turns and every lag 1 through 8N−1 has a distinguishing
pair. The minimum rises to (8N−1)/16. Equal populations in coherent
superposition on N or 8N consecutive Fourier levels attain these
bounds, with the readout chosen for that preparation.

Both nineteen-position proposals therefore cost exactly 9 for
codes and 151/16 including absences. The new contact separates them
without using an energy estimate. Measuring the energy of an
independently prepared excitation still requires a physical link
between the excitation and this prediction task.

Run `python3 -IBS read.py` for the comparisons. Run
`python3 -IB acquire.py` with the native simulator to rebuild both copies.

[equal]: ../../../../../../../../../../../../../../../../../../../../../../../../../collective_current/phase_transport/paired_clock/period_bounds/dispatch/rate_error/EQUAL.md
[clock]: ../../../../../../../../../../../../../../../../../../../../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/CLOCK.md
[speed]: ../../../../../../../../../../../../../../../../../../../../../../../../../collective_current/phase_transport/paired_clock/three_axes/contacts/SPEED.md
[energy]: ../../../../../../../../../../../../../../../../../../../../../../../../../collective_current/phase_transport/paired_clock/return_phase/ENERGY.md
