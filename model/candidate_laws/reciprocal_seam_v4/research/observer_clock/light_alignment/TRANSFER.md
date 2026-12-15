# What does one charged arrival pay?

**The receivers at 1239/1238 and 1244/1247 recover the same
work contrast.** They can predict this contrast at zero current
from [moving pulses](REFERENCE.md). Assigning one common speed
to all the pulses fails. The price of a change in charge number
remains undetermined.

[Test design](TRANSFER_PLAN.md) · [Experiment](transfer.py) ·
[Switches](supplier.py) · [Checks](test_transfer.py) ·
[Algebra](Stationary.lean)

## What is being transferred?

Use the [registered ten-holder guide](GUIDE.md) on Level 4,
release `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [native preparation](../../../openwave/row_02/three_cells.py)
fixes the complete exterior for each f. The lower carries
−3 thirds. The three parked colours at 1, 2 and 3 supply
the compensating charge. Each location includes its matching
electric writes. All results below are small calculated follow-ups.
The qubits, gates and work stores are supplied observer apparatus.

On matching A the pairs, in order, are 1207/1204, 1192/1236,
1239/1238, 1244/1247 and 1245/1237. B serves the intervening
links. Use one continuing record per visit including a wait.
Apply the [clock comparison](GUIDE.md) on separate copies.
The calibration mixture I/10 also survives each nonselective
dephasing below. The timing of gates between visits is supplied.

The active A price on each occupied pair is

    H = r I − g X − d Z,    w² = g²+d²,    prices r ± w.

Here Z is +1 on the left, X exchanges the placements and writes,
g = π/4, 2d = (6f+9)/108 and r is the mean electric price plus g.
Use radians per write throughout. Multiply a work number by six
for the [bridge convention](../../../dynamics.py). Calibrate
the two prices from electric squares and exchange signs. The
absolute price of the exterior cancels.

Start in the low port at 1207/1204. Exchange the two energy
labels with a source qubit of spacing 2w. Supply a Fourier
transform across the five identical pairs and the relative phase
π+k per pair. This commutes with the A price. The source
coherence selects a travelling branch from the
[sharp contact](../../../openwave/row_23/guide_price.md).
The source is left empty. Evolve A then B on the full open
path and switch back to A. At the selected receiver exchange
the occupied energy label with an empty qubit of the same
spacing. Leave a miss alone. This involution commutes with
the sum of guide and qubit prices on the full twenty-dimensional
space. Each receiving pair can perform its comparison on separate
copies. The flag distinguishes a low arrival from a miss.

Write q for the **unconditional** probability of a high arrival.
At either interior pair, low and high arrivals sum to 1/5 in
the undisturbed experiment. The deposit per unit incident weight
is T = 5(2w)q. Tabulate the half difference E of T between
the two branches. On fresh copies measure the electric squares
and odd exchange directly. Restricted to a pair, the sum of
these mean prices less the low price times the hit probability
agrees with (2w)q. The [checks](test_transfer.py) include
misses and the original [current reader](../../../openwave/row_26/turn_pitch.py).

For example, at f = −1, k = 0 on the positive branch the
source pays .79534145. The two switches together pay .15902323.
The five receiving stores collect .95436468 in total. The
controller contribution depends on the open ends. Reading the
source energy before release leaves its mean payment unchanged
and changes the reconstructed current from zero to .00011052
pair spacings per write. Initial coherence matters.

## Can the controllers record the bill?

Use the [conserving switch](../../../openwave/row_13/switch_receiver.md)
and [whole-price comparison](../../../openwave/row_23/action_bank.md)
with **fresh** stores on each side of both switches. One ladder
per distinct price e has spacing e. There are two A prices and
four B prices, including both waiting ends. On the old side
raise the ladder for the occupied price. On the new side lower
the ladder for its occupied price. Each operation is controlled
by a whole spectral projector. Equal-price alternatives keep
their coherence. The composition preserves the total price
between settings. With a distinct setting flag exchange the
input subspace and its image, acting as the identity elsewhere.
This gives a finite reversible extension.

On rungs 1 through N supply amplitudes
√(2/(N+1)) sin(πj/(N+1)), with empty guards 0 and N+1.
Each ladder moves at most once. Its initial mean is known.
Read its final histogram. The negative sum of the changes
in mean rung times spacing is the controller payment. No
initial sharp measurement is made. The calculation compares
this receipt to the total of all five arrivals less the source
debit at each setting. Fresh preparations supply phase at the
switch. Resetting those preparations and running the controls
have no independent cost model here.

For two different active prices the spent stores have inner
product a = cos²(π/(N+1)), the square of a one-rung overlap.
Summing the cross terms therefore implements

    D(a)ρ = aρ + (1−a) Σᵢ PᵢρPᵢ.

Use overlap a on the first A side and b on both B sides.
The last A bank may be sharp because the receiver projectors
commute with A. For B-link charge readings immediately before
and after the B visit the result is affine separately in a and b.
For the final stores it is affine separately in a and b².
Indeed B evolution commutes with the B projectors and
D(b)D(b) = D(b²). The first bill needs only a. The second
has the same dependence as the final stores.

Use N = 1 or 5, giving 0 or 3/4, independently for a and b.
The four corners determine the value at (1,1) by
[linear interpolation in each variable](Stationary.lean).
On a coordinate with upper setting h the weights are 1−1/h
and 1/h. The sums of absolute product weights are 25/9 for
cuts and 115/27 for stores. These signed combinations estimate
the unmetered records. No individual paid trial has perfect
coherence. N = 3 on both sides gives the independent intermediate
test. All cut, bill and store predictions agree within 10⁻¹²
on both branches of the two primary fields. Direct enumeration
of the joint rungs checks the reduced channel independently.

## Which velocity?

At each receiving pair read the left holder before and after B
on separate copies. Divide its gain by 1/5 and by two writes.
The other end of the incoming B link loses the same amount.
At f = −1 on the positive branch the two central pairs give

| Pitch | Current in pairs per write | Excess E |
| ---: | ---: | ---: |
| 0 | 0 | .00982049 |
| .025 | .20407392 | .01202655 |
| .1 | .33311128 | .02945977 |
| 1 | .32959413 | .28319413 |
| 2.4 | .17032334 | .68834818 |

At pitch 2.4 the excess is larger and the current smaller
than at 1. This ordering also holds at f = 0 and −2.
It excludes a strictly increasing energy function of this
speed on the whole tested branch, for every common additive
origin and positive change of units. The sharp paid switches
alone give zero B current, a control against treating their
deposits as undisturbed travelling prices.

Adding .413 to every one-lower location leaves the recovered
deposits, switches and currents unchanged. All trials already
contain one lower. Even a perfectly calibrated transfer of
its internal energy leaves this common price free. The zero
pitch is a stationary point of an interior dispersion. The
[open path](../../../openwave/row_30/end_action.md) has its own
stationary modes.

From the repository root run

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment
python -B -m "$m.transfer"
python -B -m "$m.supplier"
```
