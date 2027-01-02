# How far apart must the two wave numbers be?

**2a · OW-03 and OW-30.** At two grants each for U and V on the same mounting, U records either **0110011001** or **1010101010**. One rotating phase with a connected response arc requires different frequencies in these trials. A single mode of the same massive field would also require different wave numbers. Neither conclusion needs the absolute price of a grant.

[Six cases](CLOCK.md) · [Direct returns](TIMING.md) · [Exact intervals](bands.py) · [Missed dates](DETOUR.md)

## What one detector can tell

Assume calibrated intervals $\Delta=2q$. Fold $\omega\Delta/(2\pi)$ turns to its distance $x$ from the nearest integer. This permits arbitrarily many missed turns and either direction. Allow any starting phase and one connected arc of positive response per preparation. A threshold on one sinusoid allows this even with unknown gain and offset.

At a proposed $x$, plot the phases around a circle. Coincident points must agree. The ones must be consecutive in circular order. That also suffices since the arc can end between points.

| U's readings, also valid with bits complemented | Allowed $x$ in turns |
|---|---|
| 01100 | $(0,1/3)$ |
| 10101 | $(1/3,1/2]$ |
| 0110011001 | $(2/9,2/7)$ |
| 1010101010 | $(4/9,1/2]$ |
| 2018, fourth release, dates 1 through 11 then 13 and 15 | $(6/13,1/2]$ |
| 2018, third release, dates 1 through 15 then 17 and 19 | $(8/17,1/2]$ |

Number the five points from zero. In 01100 the arc containing 1 and 2 must avoid 0 and 3. The short arc works until point 4 enters at $x=1/3$. In 10101 the arc of zeros containing 1 and 3 must avoid 2. That leaves room to exclude 0 and 4 only above $1/3$. Four readings would allow both at $2/5$. The circular order can change only when two phases coincide. The [checker](bands.py) tests every rational boundary of denominator up to the span in intervals and a point between consecutive boundaries. The last two rows use actual companion readings including triples, with no samples on skipped dates.

## What this rules out

**OW-03.** No function of the two bills alone gives a sharp frequency for that detector across the preparations. This holds for bills (2,2) and (1,2) even with both suppliers off. Separately, in the singly funded trials, bills (2,1) and (1,1) both give ten alternating answers. Their frequencies in turns per interval differ by **less than 1/9 modulo one**. If a grant meant an energy difference $\epsilon=\pi\alpha/T$ with $T=2\Delta$ and these were single frequencies $\omega=E/\alpha$, that difference would be **1/4**. The [14-dimensional fit](CLOCK.md) assigns the price difference to a difference of means. Level spacings govern the oscillations.

**OW-30.** The ten-mark records at equal price require a separation greater than $4/9-2/7=10/63$ turns per interval. Folding cannot increase distances. If each preparation carries one mode of $\omega(k)=\sqrt{\mu^2+c^2 k^2}$ with the same gap and speed, then $|\omega(k_a)-\omega(k_b)|\le c\,\big||k_a|-|k_b|\big|$. An independent measurement must therefore satisfy

$$
\frac{c\Delta}{2\pi}\big||k_a|-|k_b|\big|>\frac{10}{63}.
$$

This bound tests a single mode per trial. A superposition, two response arcs or a different clock transfer could evade it. A quarter-turn clock with a second harmonic at the detector can give both sequences. The records do not yet measure these wave numbers or select a physical dispersion.
