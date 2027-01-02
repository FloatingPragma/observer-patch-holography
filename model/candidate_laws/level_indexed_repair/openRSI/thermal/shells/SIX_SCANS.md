# Two launch weights predict a set of clock contrasts

**2a and 2b · OW-26/27 and [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/).** Can observers 19 and 40 use the way a light ray turns to predict the contrast of an interferometer? On two sets of three preparations they can make a conditional prediction with just two hold lengths. There is no need to measure a signed phase, count the intervening cycles or put a clock gate on one path. In one example the three proposed clocks have **disjoint answers**.

The signed records establish the count ratios. The launches, proper duration matching and fringe readings are measurements to make. The examples of contrast are synthetic. The [OpenRSI review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16888) checks a visibility theorem and leaves the requested experiment open. Here the applied clock comparison is also conditional.

[Replay](six_scans.py) · [Clock interference](../../clock/VISIBILITY.md) · [Detuning controls](DETUNING.md) · [A test on a different triple](CONTRAST_ONLY.md)

## Register the three comparisons

Use the cleared Level 202 opening 1486, command, shift and route zero, thresholds 113 and 118. In [one series](TANGENT.md) assign X to 3 and the balance of 1040 to 10. In [the other](WIDE.md) assign Y to 8 and the balance to 23. Repeat 104 times without resets. Use each priority separately.

| Label here | X | Receipts at 19 and 40 per purchase | Y | Receipts at 19 and 40 per purchase |
|---|---:|---:|---:|---:|
| a | 1040 | 216, 96 | 780 | 432, 192 |
| b | 520 | 156, 156 | 520 | 312, 312 |
| c | 0 | 96, 216 | 260 | 192, 432 |

On all twelve records either 3 or 10 reconstructs the endpoint totals from its local postings. Check them against the two endpoint books. Compare within one series first. Repeat with the other series as a test of transfer. No equality of raw fringe phases between series is required. These are **different preparations** from the seven trials of [the earlier comparison](FRINGE.md).

Let $x_i$ be the proper duration at 19 per unit of proper duration at 40 on a stationary interval. Keep clock gains fixed. The rows below give x up to a fixed common multiplier. Write L and R for the counts at 19 and 40. The third proposal uses the [local price](MARK_PRICES.md) of 20 per receipt and 19 per count learned from the other station. The replay checks its strict inequalities and repeated increments on all 104 purchases of each of these twelve records. Matching those increments in duration is a separate hypothesis.

| Proposed clock | $x_a,x_b,x_c$ | Weight at 40 | Weight at 19 | $s=p/q$ |
|---|---|---:|---:|---:|
| $\sqrt{L/R}$ | $3/2,1,2/3$ | $4/13$ | $9/13$ | $2/5$ |
| $L/R$ | $9/4,1,4/9$ | $16/97$ | $81/97$ | $4/13$ |
| $(20L+19R)/(20R+19L)$ | $256/251,1,251/256$ | $251^2/(251^2+256^2)$ | $256^2/(251^2+256^2)$ | $251/507$ |

**What to measure geometrically.** At each endpoint measure the [initial turn of a tangent light ray](TANGENT.md) in each preparation. For these three turns form the weight $(P_b-P_c)/(P_a-P_c)$. The [static vacuum comparison](FRINGE.md#what-the-launches-determine) at fixed radii and cosmological term gives the weight of $x^2$ at 40 and of $1/x^2$ at 19. Each displayed triple is $(h,1,1/h)$, so these weights are $1/(1+h^2)$ and $h^2/(1+h^2)$. They determine the rate weight $s=(x_b-x_c)/(x_a-x_c)=1/(1+h)$. Test both turns. Require resolved denominators. Retain every compatible hypothesis, including the possibility that none of these three fits.

The rational weights are exact predictions of the respective calibrations. Rounding a measured launch weight to a nearby rational would invalidate the inference with unrestricted winding.

## Six readings and a finite test

Use a balanced internal clock on two paths and leave it unread. Hold one path at 19 and one at 40. For each preparation measure normalized squared spatial contrast W against a nonzero equal-evolution reference. Compare a zero hold with a fixed proper hold T on 40. Keep transport, splitting and recombination matched. Check losses, overlap and the [clock calibration](../../clock/VISIBILITY.md#records-and-test). Use a fixed nonzero gap. Stabilize the relative phases within each scan.

In turns take $W=(1+\cos(2\pi y))/2$ with $y_i(t)=d_i+f(t)+\nu x_i t$, where the offsets may depend on the preparation, the shift f is common and the frequency $\nu$ is positive. For each reading take both signs of $\arccos(2W-1)/(2\pi)$. Write $\Delta_i=y_i(T)-y_i(0)$ modulo one. Withhold b at T. For each choice of signs on the other five readings predict

```math
y_b(T)=y_b(0)+\frac{p\Delta_a+(q-p)\Delta_c+j}{q}\pmod 1,\qquad j=0,\ldots,q-1.
```

Fold each result to its distance from an integer and convert back to W. The prediction is exact for this model with free positive frequency. Subtraction removes the offsets, then interpolation cancels the common change in f. Conversely choose any lift of $\Delta_a-\Delta_c$ giving a positive slope when divided by $(x_a-x_c)T$. Changing this lift by whole turns changes the prediction by $p/q$ per turn, reaching all q branches because p and q are coprime. Choose the common change to match c, then choose the three offsets at zero. An independent frequency or phase calibration can exclude some branches.

## A control that separates the three predictions

Suppose the three zero holds give W equal to one and a and c at T give $1/2$ and 1. The first five measurements would then predict the following **principal angles in turns** for b at T.

| Clock | All possibilities |
|---|---|
| Square root | $1/10,3/10,1/2$ |
| Linear | $j/13$ for $j=0,\ldots,6$ |
| Local price | $j/2028$ for odd j from 1 to 1013 |

Indeed $\Delta_a=\pm1/4$ and $\Delta_c=0$ modulo one. The first two sets are separated by at least $1/130$ turn. The least separation from the third set is $1/10140$. These distances include every winding and both orientations. Contrast decreases strictly on this half turn.

**Resolution.** Around those five exact readings allow simultaneous principal angle errors up to e per reading. Each predicted angle moves by at most $3e$, since the two changes each move by at most $2e$ and have positive weights summing to one. Folding cannot increase the error. Thus the two sets of possible true target angles for the first two clocks stay separate for $e\lt 1/780$. For disjoint bands of reported targets at the same precision use $8e\lt 1/130$. Replace $1/130$ by $1/10140$ to separate all three.

Individual outcomes can be more decisive. A reported W of one at b misses $q\Delta_b-p\Delta_a-(q-p)\Delta_c=0$ modulo one by half a turn for the square root. A reported W of zero misses by half a turn for the linear clock. These rejections persist for simultaneous errors below $1/40$ and $1/104$ turn respectively on all six readings, since the absolute coefficient sum is $4q$. Convert actual W intervals to angles with the inverse cosine, including the reference error.

**What can break the test.** No common T follows from having 104 purchases. The local price assigns different durations at 40 to one purchase in these three settings. Require independently matched holds and stationary transfer from the launch measurements. Include differential phases, dispersion and mismatched durations in the error budget. For example an error in s contributes at most $q|\delta s|$ times a bound on the absolute unwrapped a versus c advance to the congruence error. With no such bound, arbitrarily small changes of s can defeat a winding test. Use the [field controls](DETUNING.md) for a specified nuisance. An unrestricted extra shift tracking the rate can imitate a change of clock.

Run **python3 -IBS six_scans.py** for both funding routes, the three predictions and the exact separations.
