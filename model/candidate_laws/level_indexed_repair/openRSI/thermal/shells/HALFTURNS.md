# A one-bit clock test at 40

**2a and 2b · OW-26/27 · bounded opening 1486.** Could one freely running two-level clock at 40 predict a bit of the marks delivered from 19? On the proposed stationary rate contrast, reproducing 93 certain answers takes at least **2,041 half-turns**. At equal rates the same answers take only **153**. Both minima are attained on the two endpoint books. The clock's period can be calibrated independently. If the measured count of half-turns is below 2,107 and the static interpretation holds, there is a stronger prediction for the change in the initial acceleration of a released probe.

[Carried marks](FRONTS.md) · [Stationary comparison](ENVELOPE.md) · [Exact replay](halfturns.py) · [Release assumptions](RELEASE.md#what-must-be-true-of-the-records)

## The question and the clock

Use command, route and shift zero at thresholds 113 and 118, on the first lap. Buy $X=312$ or $728$ at 3 and $1040-X$ at 10 together after clearance. Compare each priority separately. Use 40's local receipts 1 through 93. For a mark from 19 subtract 19's starting number and clip negative values to zero. Ask **is this number 2 modulo 6?**

In either preparation the bit starts at zero. To identify the change dates and the associated starts, use $i=0,\ldots,30$,
```math
 C_i=1+3i,\qquad E_i=3+3i+(i\bmod2).
```
Here $E_i$ is the change and $C_i$ the receipt that 19 acknowledges on the intervening path. The [actual reports](fronts.json.gz) give a new mark $2+3i$ at $E_i$. Every $C_i$ is at least two receipts before its $E_i$.

Use [the elapsed-time assumptions](ENVELOPE.md#a-decision-from-40s-dates) on both preparations. Equal local pasts give equal local elapsed readings through these prefixes, and the ratio of stationary conversions is $q=15/11$. In units of 40 the dates at 19 have form $s$ on 728 and $qs-\phi$ on 312. This tests the square-root duration hypothesis within the trials. The paths may wait.

**Added measurement.** On identical copies at **one** preparation read one fixed binary detector on a free clock at 40. Stop a different copy for each receipt. The detector gets no mark, receipt number, laboratory instruction identifying the answer, or phase reset. The clock starts alike on all copies and evolves undisturbed up to each read. Require reproducible physical sampling dates corresponding to the receipts. The other preparation needs no detector because 40's elapsed dates are assumed common. This is a proposed independent test. The marks determine which bit to predict. They supply no physical clock.

## A cost without a limit on dimension

On an autonomous evolution with all resources producing the clock answers included, let $E$ be the mean energy above a lower spectral bound in 40's proper units. Let T be the duration from 40[1] to 40[93]. If all answers are certain,
```math
 E T/(\pi\hbar)>245.64 .
```
Indeed at $C_i$ and $E_i-1$ the bit is opposite to its value at $E_i$. The two positive gaps ending at $E_i$ are distinct zeros of the same spectral average, since distinct certain outcomes of a fixed measurement have orthogonal supports. The [two-zero theorem](../../phase_marks/QUARTERS.md#two-distinct-zeros) gives E times their sum greater than $16\hbar/3$. Each width from $C_i$ to $E_i$ thus costs more than $8\hbar/3$. The central seven widths are disjoint. Each of the twelve remaining mirrored pairs enlarges the enclosed duration by at least a factor q by the [pair inequality](ENVELOPE.md#a-decision-from-40s-dates), with intervening gaps only helping. This gives $7q^{12}8/(3\pi)\gt 245.64$. The [donor test](BOUNDARY.md) uses different detectors and apparatus. These costs cannot simply be added.

## A sharp two-level test

Now take an isolated two-level clock with a nonzero energy spacing $\hbar\omega$. One half-turn takes $u=\pi/\omega$. A fixed detector's probability of a one is $p_0+v\cos(\omega t+\theta)$, with $v\ge0$ after a choice of origin. This follows by evolving the two diagonal and two off-diagonal matrix entries. It also holds for mixed inputs. Obtaining both zero and one with certainty forces $p_0=v=1/2$. Therefore each gap in units u is a positive integer, odd on a change and even on a repeat. Conversely the equal superposition of the two energies, measured in its initial basis of plus and minus superpositions, realizes all such lists starting at zero. Its mean excitation is $\hbar\omega/2$. Certainty also forces this mean since antipodal samples must be orthogonal.

Write $c_i,e_i$ for the dates of $C_i,E_i$ in these units and $w_i=e_i-c_i$. Set $c_0=0$. Each $w_i$ is odd and at least $3+2(i\bmod2)$. For odd i the gap from $e_{i-1}$ to $c_i$ is positive even, at least two. For even $i\gt 0$ the two entries coincide. All other receipts can be inserted two units apart after $c_i$, leaving an odd final gap.

Define the width of the allowed phase interval, scaled by eleven,
```math
 L=\max_i(4c_i-11 w_i),\qquad H=\min_i(4c_i+15 w_i),\qquad W=H-L .
```
With positive travel and no specified floors, [the phase test](ENVELOPE.md#a-decision-from-40s-dates) is exactly $W\gt 0$. For integer dates W is even. Here are the least final dates when requiring $W\ge s$. The first row is a relaxation used for the error test.

| s | Least $e_{30}$ | One choice of phase integer K |
|---:|---:|---:|
| 0 | 2035 | 3913 |
| 2 | 2041 | 3937 |
| 4 | 2107 | 4821 |

**Proof by finite integer comparison.** Require $L\le K\le H-s$. For each i choose the earliest possible $c_i$ after the previous end. Take the least odd width meeting
```math
 w_i\ge 3+2(i\bmod2),\qquad 11w_i\ge4c_i-K,\qquad 15w_i\ge K+s-4c_i .
```
This gives the earliest end for each fixed K. Indeed the three real lower bounds on $e_i$ have positive slopes $1,15/11,11/15$ in $c_i$. Rounding the maximum up to the required parity preserves monotonicity because $c_i$ has fixed parity i. Induct on i. For an end below the claimed minimum M the first row of comparisons requires $-11M\le K\le15M$. The [reader](halfturns.py) covers this whole integer range. On any subinterval use the **largest** K in the second inequality and the **smallest** in the third to bound every end from below. Discard an interval when that bound reaches M, otherwise bisect. The three searches exclude all smaller totals. The choices in the table attain the three integer minima.

For the two positive widths the replay reconstructs all 186 marks with strictly positive travel in each direction. These are sharp bounds for the endpoint comparison. They impose neither a measured travel time nor a timing of the remaining entries of the exposure. At $q=1$ take one half-turn on each of the 31 changes and two on the other 61 gaps. All marks fit, giving $31+2\cdot61=153$.

## Predicting a release without using one to date the clock

Suppose $T/u\lt 2107$. Then $W=2$ and $T/u\ge2041$. Under [the static spherical and transfer premises](RELEASE.md#what-must-be-true-of-the-records) let $a=F_{40,312}J_{312}$ and $b=F_{40,728}J_{728}$ be the minimum traversal times in 40's units. The two lower travel times in each preparation shrink the phase interval by [the known amount](ENVELOPE.md#a-decision-from-40s-dates), giving
```math
 22(a+qb)/u\le W .
```
This necessary inequality allows the optical minima to be reached. If P is the proper duration of the complete 728 exposure at 40, then $P\ge T$ and the corresponding 312 duration is $\sqrt q P$. Hence both values of $D/J$, namely $\sqrt q P/a$ and $P/b$, are at least $22\sqrt q (T/u)/W$. This uses the stipulated whole-exposure durations and the same rate comparison on the recorded interval. For the station t with the larger fractional lapse drop and higher-mass preparation H, the [release inequality](RELEASE.md#proof) gives
```math
 \boxed{\tau_{t,H}|\Delta A_t|>11\sqrt q\cdot2041\cdot(3/8)\log q>3049.26.}
```
Here A measures initial inward acceleration of local proper range on release. The time multiplying the acceleration change is the exposure duration at t. Either mass ordering can be tested. This predicts a difference between two releases under the metric hypotheses. It does not convert purchases to inertial mass or establish a gravitational coupling.

## What if a read can fail?

Suppose each bit is correct with probability at least $1-\epsilon$, $\epsilon\le1/10002$. The measurable two-level contrast must have $2v\ge1-2\epsilon$ in the sinusoid above. Relative to the correct extremum the probability loss is at most $\epsilon$. A phase distance x in half-turns to that extremum, $0\le x\le1$, satisfies
```math
 2v x^2\le v(1-\cos\pi x)\le\epsilon.
```
Thus every date is within $1/100$ of its parity lattice after one common shift. **Require an independent resolution check** that successive equal-bit samples are spaced by more than $0.02u$. Without it repeats can collapse onto one rounded date. Changes already round to different dates.

Nearest lattice dates now give an integer list as above after translation. Each endpoint defining L or H moves by at most $26/100$ before that translation since it combines two dates with coefficients 15 and 11 in magnitude. Translation leaves W unchanged. Therefore the rounded width differs from the actual one by at most $0.52$. It is even and nonnegative, so $T/u\ge2034.98$. If $T/u\lt 2106.98$, the rounded width is at most two and the actual one at most 2.52. The same argument gives
```math
 \tau_{t,H}|\Delta A_t|>22\sqrt q\,(2034.98/2.52)\,(3/8)\log q>2412.91 .
```
These bounds require a calibrated gap and an isolated oscillation. A detector allowed to read the mark directly answers every question with a static lookup. Coupling the pilot to the payment programme or using a different preparation at each stopping date would also invalidate the inference. The equal-rate comparison remains available until the stationary conversion is established independently.

Run **python3 -IBS halfturns.py**. The rational checks use the two recorded priorities, the finite phase search, explicit date lists and outward-rounded constants.
