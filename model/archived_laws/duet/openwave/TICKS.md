# What advances the phase?

**2a · Observer 2 reads the same two turns after different numbers of
ticks at 0.** The relative sign within the upper doublet travels to 2
with no extra phase from those ticks. A second preparation spanning
two different hand scores gives a shift of **−0.163627 radians per
extra ready answer**. A wait changes the visibility and leaves the
angle unchanged.

## Reading the same contact sequence

Use the [vacancy release](RELEASE.md), with the partner at 2 in $e_3$.
Match the first questions touching homes 0, 1 or 2. Before the two load
comparisons allow a specified sequence of reserve questions on 6–0.
Home 6 offers to pay 0 but has nothing above the floor. Require 6 ready
and record 0 as ready (R) or waiting (W). Nothing moves in either case.
The next question touching those three homes is the successful 0–1
vacancy move. The first subsequent question touching 1 or 2 is the
successful strict 1–2 repair with setting 0. The two turns and the
receiver's first tick are identical across comparisons. Other offers
are unrestricted.

**2b · Agreement.** Match local lists afterwards. Home 0 supplies its
answers and its transfer tick. Home 1 matches the transfer and the strict
repair. Home 2 reports its ordinary phase answer. The order of unrelated
records drops out. This uses joint histories, unlike the [unconditional
first answer](RELEASE.md#2a--the-receivers-own-test).

**1 · Preparation and control.** On the original upper plus preparation
$(e_3+e_4)/\sqrt2$, outcome 4 has probability 0.174726 for every
sequence below. The added comparisons act as scalars on the doublet.
For the positive control prepare $(e_0+u e_3)/\sqrt2$ at 0 for each
of $u=1,i$. This changes only the preparation. At 2 use the native
phase outcomes, marginalising over all work answers. Write
$D(u)=P(0|u)-P(3|u)$ conditional on the matched questions and
$Z=D(1)-iD(i)$.

| Earlier answers at 0 | Transfer tick at 0 | Sequence probability for two scores | $D(1)$ | $D(i)$ | Change of angle of $Z$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| None | 1 | 0.001483 | −0.633905 | −0.207005 | 0 |
| W | 1 | 9.81 × 10⁻⁷ | −0.573463 | −0.187267 | 0 |
| R | 2 | 7.66 × 10⁻⁶ | −0.582037 | −0.302471 | −0.163627 |
| RR | 3 | 3.98 × 10⁻⁸ | −0.513158 | −0.384380 | −0.327254 |
| RW or WR, each | 2 | 4.82 × 10⁻⁹ | −0.553889 | −0.287843 | −0.163627 |

[Executable comparison](ticks.py) · [All probabilities](ticks.json).
These are calculated branch probabilities to the displayed precision.
Even the most common sequence is rare. No frequency estimate from
sampled trials is claimed. Both choices of $u$ have the same sequence
probability. The calculation includes offer selection and readiness.
The two unused phase answers at the other homes are summed out because
the strict partner is entirely in the upper doublet and the odd read
acts on the other hand.

## Derivation and limit

At 0 each R multiplies the upper to lower amplitude ratio by
$\exp[(1/2-i)\beta\gamma]$. Each W multiplies it by a positive real
factor. These diagonal filters commute. The remaining two operations
have fixed settings. They act separately on the two blocks, including
the strict sign with the pure upper partner. The work meter contributes
real weights. At even home 2 the difference of projectors 0 and 3 reads
twice the real part of the cross term between levels 0 and 3. The two
source phases recover its two quadratures. Consequently $Z$ changes
by a positive factor times $e^{-i k\beta\gamma}$ for $k$ extra ticks.
The [specification](../SPEC.md) fixes $\beta=1/16$ and
$\gamma=(3+\sqrt5)/2$ independently of this comparison. The executable
checks the angle and the upper-only control to $10^{-12}$.

This reading is a phase difference between supplied hand scores. The
extra ticks all occur at the sender before the first move. The model
would produce this phase on that hand while it stays home. The receiving
comparison thus demonstrates transport of a prepared clock reading.
[OW-02, OW-03 and OW-30](README.md#three-open-readings) still require
a selected excitation, independent rest-energy calibration or spatial
phase information appropriate to each row. No Compton frequency, speed
or mass follows from the number above.

The [return experiment](RETURN_CLOCK.md) lets Duet's own measurement
start the clock. It compares work and phase while summing over the
ordinary offers, including waits and intervening turns.
