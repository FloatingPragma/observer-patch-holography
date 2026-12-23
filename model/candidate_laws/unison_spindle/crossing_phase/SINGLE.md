# Can home 29 bound the turn without the other home?

**2a · Observer measurements.** The setting selected in the
[repeat plan](REPEAT.md) has an extra useful property. On a
simplex grid, the switched detector at home 29 alone loses at
least 0.152 in plus probability per radian shifted away from
opening. Check a continuous bound of 0.149 with the exact
reported inputs. Use only a new sample. The grid calculation
uses no detector outcomes.

At the same Level 2 booking L2-40234002 repeat the whole
settlement on 2,048 new hand streams 896 through 2943. Require
all ordinary histories to match and replay all the detector
records. Use only the switched sign at home 29 at write 21.
Report the count and its one-sided lower bound on mean
probability by Bernoulli relative entropy at error 0.001.
No optional stopping. The size is set for a gap of about
0.039 in probability between ordinary opening and the bound
at half a turn of the calibrated clock step.

Convert to an upper bound on the mean low angle outside
the opening for arbitrary nonnegative splits with calibrated
total. Include the numerical allowance. Compare to half the
step. Keep either outcome. No assumption of the same split
in both directions or at different detector phases enters.

**2b · Shared events.** This is a fixed preparation and one
chosen comparison. The receiver can use its own sign.
The delivered records at 0 and 319 identify the same write
and hand. A shared physical duration and the final law are open.

## What that one probability measures

On this setting write $p_*$ for the switched plus probability
at 29 at the ordinary opening, and $p$ for its value at any
nonnegative allocation of the same low turn. Keep the high total
fixed. The [ball calculation](interval.py) at 256 bits gives

$$
 0.121960<p_*<0.121961,\qquad
 p_*-p\ge 0.149\,(B+D+C).
$$

Use the [same divided difference](IDENTIFICATION.md) with
coefficient −1 on the even basis at 29 and zero everywhere
else. Home 29 normally uses the odd basis. On the 325 by 11
nodes the lower endpoints exceed 0.1515. The remainder is at
most $8t^2/(24\cdot10^2)+9t/(8\cdot24^2)$, below 0.002.
The bound compares each split to the opening on this simplex.
It is not a derivative bound between arbitrary timings.

Let $\bar p$ be the mean of the conditional plus probabilities
of the 2,048 independent detector trials at that home. They
may differ from trial to trial. For $\lambda>0$ the product
of the moment generating functions is at most
$(1+\bar p(e^\lambda-1))^{2048}$ by concavity of the log.
Optimizing the exponential tail bound gives
$\exp[-2048\,D(x\|\bar p)]$ for an observed fraction at least
$x\ge\bar p$, where $D$ is binary relative entropy. The
[reader](single.py) inverts this upper tail. If the lower
confidence endpoint is $l$, then the mean turn after opening
is at most $(0.121961+\epsilon-l)/0.149$ for the numerical
probability allowance $\epsilon$. The same bound applies to
the mean link contribution since the closing turn is
nonnegative. No other home’s signs are used for that estimate.
