# What constant delivery would require of two clocks

**2a and 2b · bounded Level 202, seed 1486.** On each of 224 trials,
constant delivery from 19 to 8 requires two recurring intervals to
swap which takes longer at least **56 times**. If their duration
ratio drifts monotonically instead, delivery takes longer than on
the preceding payment at least **28 times**.

[Preparation and archives](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/QUESTION.md)
· [Verifier](ratio.py) · [Separate pulse experiment](TURNAROUND.md)

## One trial, three comparisons

Use ordinary priority, shift zero, direct to 10, hold, wait 69.
Match signed tickets by direction and ordinal. Number the 160 payments
from 19 to 8 by $k$. Read each word **after** the first local entry
through the last, ending with issue and booking of payment $k+1$.

| $k$ | 19 reads `012` | 8's entries | 8 reads | Start at |
|---|---|---|---|---|
| 86 | 301–304 | 258–260 | `34` | Reply from 8 to 19 |
| 87 | 304–307 | 260–264 | `1234` | Payment 87 |
| 90 | 316–319 | 275–277 | `34` | Reply from 8 to 19 |

Consider any translation to comparable additive durations with positive
local gaps and positive issue-to-booking delays. Write $D_k$ for that
delay from 19 to 8. Compare the duration $A$ of `012` at 19 with $Z$
of the final `34` at 8. At 86 and 90 the matching reply takes $E>0$,
so $Z=E+A+D_{k+1}>A$. If $Z/A$ at 87 is at least the smaller of
those two ratios, then $Z>A$ there too. With $X$ the duration of
`12` at 8, this gives

$$
D_{88}-D_{87}=X+Z-A>X.
$$

## Repeat within every trial

Now use just the final `4` for $Z$. Keep replies immediately followed
by the booking, so $Z>A$ again. Keep all 79 gaps with no reply at 19.
Each includes extra entries at 8 before the final `4`, taking $X>0$.
Here $D_{k+1}-D_k=X+Z-A$, so constant delivery requires $Z<A$.
These two cases alternate signs at least 56 times after filtering.

If $Z/A$ is nondecreasing, every no-reply gap after the first retained
reply gives an increase exceeding its own $X$. There are at least 28.
For nonincreasing ratios, count before the last reply instead, at least
77. At least 27 are bracketed on both sides. The comparison needs no
shared clock origin or conversion across trials.

**Increasing clock readings alone allow both alternatives.** On all
eight signed books in each trial the verifier constructs one translation
with every delivery taking one unit, and another with $A=3$, $Z=6$
throughout the 159 gaps. These are order controls in arbitrary units.
The ratio restriction needs an independent clock test. Delivery includes
handling through booking, so a longer delay need not mean longer travel.

Run `python3 -IBS ratio.py` to check both archived digests, preparations,
tickets and controls. The 224 settings give 196 distinct sets of books.
With simulator dependencies, `python3 -IB ratio.py --native` first
repeats the seed 1486 acquisition in both traversal orders.
