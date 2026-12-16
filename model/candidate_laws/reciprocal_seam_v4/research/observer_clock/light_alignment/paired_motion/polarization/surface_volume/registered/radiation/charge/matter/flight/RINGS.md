# What moves through the depth contacts?

**A scan at one contact predicts the probability of return
to a translated pattern. The electric field at that contact
also changes in the predicted direction when the receivers
do no filtering.** These are two different experiments.

[Return settings](PLAN.md) · [Electric settings](ELECTRIC_PLAN.md) ·
[Full spectrum near the threshold](arrival.py) · [Current](electric.py)

## Forecast from a local spectrum

Use the [full three- and four-layer rings](../README.md#how-accurate-is-the-linear-cost).
Prepare the neutral ground and transfer one spin-up lower
at layer zero. Retain the single-site spectral weights
per attempt, the higher unresolved outcomes and the blocked
fraction. Use work windows (0,.024) for rest and (1,1.59)
at depth four or (1,1.70) at depth three for motion.
The interval choices use the free shell separations and
the previous rest bounds.

In the spin-count block reached by addition, each first
pitch has six free states. An extra up occupies that
pitch in four configurations of the zero slots. An extra
down uses one configuration. A down vacancy uses one
more. Reversing the charge gives the same count. The other
states in the free zero shell can also split at low work.
The [ring bounds](../BOX.md) give the lowest work and a
lower bound on the next one above .024. In this block
there are just two zero-shell states. The next one costs
at most a+3m by the same compression.

At fixed pitch the electric perturbation is positive
and at most 4Lκ max G, below .417 and .223 for L = 4
and 3 respectively. The free first energy is
e = 2c sin(π/L). Two nonzero excitations cost at least
2e. The extra pitch π at depth four costs 2c. Subtract
the neutral shift in [0,a]. These bounds place twelve
levels in the moving window and exclude every other
level there. The calculation checks the counts by
diagonalizing across momentum sectors.

A trial on one site has the same energy-resolved weight
at opposite momenta. In the real ring basis conjugation
interchanges them. The homogeneous input amplitude from
the resting window is therefore recovered by multiplying
the local return by L. Each first pitch is recovered by
multiplying the return from the second window by L/2.
With local probabilities pⱼ form

    A = L Σ_rest pⱼ exp(−itEⱼ)
    B = L/2 Σ_moving pⱼ exp(−itEⱼ).

The forecast for offset l and sign s is
|A + exp(2πisl/L) B|²/4. The detector bins have
width 10⁻⁶. A bound on the amplitude error is
L(7δ+t × 10⁻⁶/2)/2 for frequency error δ. One rest
level and at most twelve travelling states give
the factor seven. This includes bins with no detected
events. For predicted amplitude z and error h use
(2|z|+h)h on the probability, then add the independent
trial radius.

## Release and recover

Launch in the normalized sum of uniform and travelling
orbitals. Choose the active rail for the charge sign.
After one interval attempt the reverse transfer in the
translated pattern, requiring the original neutral
sample. The [calculation](arrival.py) evolves the actual
occupation amplitudes using a sparse matrix exponential.
Use both the ideal selected windows and a second trial
without work selection. Record blocked launches, excluded
frequencies, failed returns and accepted returns separately.

| L | Local rest weight | First moving work | Local weight there | Right | Left | Right without filter | Left without filter |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | .249987 | 1.161241 | .382813 | .825164 | .042288 | .825128 | .042278 |
| 3 | .333328 | 1.420699 | .546749 | .830854 | .031814 | .830850 | .031818 |

Neither moving window is a single line. At L = 4 the
line at 1.186424 has local weight .045861. At L = 3
the line at 1.436622 has weight .076196. Both signs of
charge give the same active probabilities. Reversing
the pitch interchanges left and right. At zero delay
the two sides agree. The opposite rail gives equal
selected probabilities on both sides, .005082 and
.001073 respectively. All 112 sampled selected returns
agree with the local forecasts within their propagated
radii. The [tests](test_flight.py) include the
undisplaced control.

At each pitch the field wave has angular frequency
4 asin(e/4). Use the [impulse calibration](DRIVE.md)
for c. The first moving bin squared minus resting work
squared lies above e² and below the squared wave frequency
in both rings. For every resolved line the direct
wave comparison excludes equality at the bin precision.
These depth comparisons use a different geometry from
the [lateral boxes](FLIGHT.md). The sign of a discrepancy
need not transfer.

## Signed current with no final projection

In the second experiment put the input pattern one step
behind or ahead of plane zero. The same spin-up store
exchange gives amplitudes Tg and (I−T†T)g from the
neutral preparation g. T raises or lowers the normalized
input orbital. Keep both branches. Read the outward
electric sum in thirds and the store latch at plane
zero before release or one field interval later. With
local excess r and total excess q on that branch, the
outward sum is −3(r−q/L). The latch gives q. Include
the uniform return term in reconstructing r.

| L | Contribution on transfer, behind / ahead | Contribution on block, behind / ahead | Total difference | Outward difference |
| ---: | ---: | ---: | ---: | ---: |
| 4 | .426240 / .038111 | .011419 / −.011419 | .410967 | −1.232902 |
| 3 | .563695 / .034000 | .007206 / −.008931 | .545832 | −1.637496 |

These are unconditional means at positive pitch for
addition. Reversing charge or pitch reverses the difference.
Both differences vanish before release. In the frozen
control keep the electric operator but omit material
hopping during the wait. Every local number histogram
then stays fixed.

Independently sum the directed one-body hopping operators
from each neighbour into both rails at plane zero, with
both spin signs. Call the sum J. For the local excess
operator R the code checks [R,H] = J−J† on both number
blocks. The diagonal electric work commutes with R.
Thus the integrated change is the integral of
2 Im ⟨J⟩. The [numerical comparison](electric.py) uses
32 Gauss points and agrees within 10⁻¹⁰ in each branch.
The signed field differences resolve transport even
after counting blocked projections that disturb the
neutral sample. They do not reconstruct a distinguished
trajectory of an individual particle.
