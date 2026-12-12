# What does the same crossing cost before and after repair?

**Three signed prices determine the fraction transferred.** The neighbours
at 726–1049 already have both visitors needed to ask the question.
Both outcomes of the specified repair match an endpoint price. A half
gives the midpoint. These are calculated readings on a new booking.
The electric rule supplies the endpoint result.

[Design](DESIGN.md) · [Route and prices](visits.json) · [Replay](resident.py)
· [Real arithmetic](Price.lean) · [Controls](test_prices.py)
· [Mean prices](INVERSE.md) · [Return counts without prices](../bridge_line/README.md)

## What the neighbours have

Level 3 of `20261203-electric-seams-v1`, seed 2026120113, manifest
SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`.
Removing the enrolled contact 726–1049 leaves 726 with just its two
leaves 727 and 732. No face circulation crosses this bridge. The stored
starting loads along 732–726–1049–1051 are double, vacancy, double,
vacancy. At rank 8, 1051 stays vacant. The two receipts at rank 9
are 24 and 18. The recorded sharp change at 726 is −3 thirds, with
the opposite sign at 1049. Four further services there through
rank 13 are quiet. Ranks order the appointments. The archive's terminal
comparison uses 726–727.

## What to book

On a fresh copy stop before the opening and again after those services.
The two bridge owners compare the signed change in the bridge's electric
work for **one outward crossing of a double into a vacancy**. Record the
intermediate price. Adding the return trip would erase it. Other links,
private material costs and work done by the apparatus are excluded.
Use the same meter calibration throughout.

1. **Opening price $P_0$.** Exchange 732 with 726 and 1051 with 1049,
   then exchange 726 with 1049. Read that last crossing. Undo all three
   exchanges in reverse order.
2. **Parent price $P_D$.** On the original holdings exchange 726 with
   1049 and back. Read the return, again from 726 towards 1049.
3. **Product price $P_j$.** Allow ordinary repair. Repeat step 1
   whatever the result. Count both weak orders and both private coins.

These 14 extra full exchanges restore every participating stock and
link to its value at each stop. No other primary service changes this
bridge. The test needs the price on a sharp outcome, or its distribution
over repeats. The two orders have equal probability, so their mean
alone would give the midpoint for **every** split.

## What the readings establish

Use the vacancy as zero. Let the double have response $d$, and $j$ be
the amount transferred to 726. The initial oriented link reading $f$
can be arbitrary. The three prices are $P(f),P(f+d),P(f+j)$ where

$$P(x)=s[(x-d)^2-x^2]+z.$$

The [exchange rule](../../../SPEC.md#electric-seams) shifts the bridge by
$-d$ in all three measured passages. The price meter uses a quadratic
electric term in one common unit. Subtracting gives $P_D-P_0=-2sd^2$.
A resolved difference establishes that the parent and meter are live.
Then [resident](Price.lean) proves over the reals

$$\frac{P_j-P_0}{P_D-P_0}=\frac jd.$$

For the endpoint question alone, any independently established common
injective signed price function suffices. Equal prices imply equal
arguments. At $f=d/4$ with zero offset, taking absolute values would
mistake a half for zero even though the endpoint magnitudes differ.
A charge-dependent surcharge or a change of background between stops
would also invalidate the inference.

In the [replay](visits.json) $s=1/18$, twice the stationary work unit
of the [four-contact comparison](../wall_scale/README.md), $z=f=0$
and $d=-3$. The raw prices are as follows.

| Assignment | $P_0$ | $P_D$ | $P_j$ for 4 at 726 | $P_j$ for 5 at 726 |
|---|---:|---:|---:|---:|
| Specified | ½ | −½ | ½ | −½ |
| Thirds | ½ | −½ | 1/6 | −1/6 |
| Quarters | ½ | −½ | ¼ | −¼ |
| Halves | ½ | −½ | 0 | 0 |

The controls change the electric assignment in **both** repair and
swaps. A further 522 rational trials vary split, order, background
and gain, including a dead meter. With measured prices denoted by hats,
absolute errors bounded by $\epsilon$ and a positive denominator,

$$|j/d|\le
\frac{|\widehat P_j-\widehat P_0|+2\epsilon}
     {|\widehat P_D-\widehat P_0|-2\epsilon}.$$

Substitution of $\widehat P_D$ for $\widehat P_0$ in the numerator
bounds $|1-j/d|$. Finite precision cannot rule out arbitrarily small
nonzero transfers.

## From one transfer to two disjoint records

Assume the same two weak responses everywhere, additive on the parent,
so the other product carries $d-j$. Either endpoint equality leaves
one whole and one zero. Further strict service needs a double and a
vacancy. Quiet service leaves a single intact, full exchanges move it
whole and face updates leave its divergence unchanged. On the
[matched release](../CHARGE_SECTOR.md) the two disjoint cut observers
can never each record half the unit. See the flagship's region residue
and the [gain and cut proof](../../premises/choice_ledgers/README.md).
This implication is limited to the stated operations and calibrated
cuts. The resident prices themselves need no absolute Gauss preparation.

The archive contains no intermediate price receipts. The calculated
endpoint equality uses the same charge placement as the
[electric writer](../../../coupled/electric_run.cpp#L98-L110).
No argument from reciprocal service yet requires that equality.
The distinction matters for [OW-01](../REVIEW_20261213.md).

## Reproduce from the research repository

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.bridge_price
p=model/candidate_laws/reciprocal_seam/openwave/row_01/bridge_price
.venv/bin/python -B -m "$m.resident" | diff - "$p/visits.json"
.venv/bin/python -B -W error -m "$m.run"
.venv/bin/python -B -m "$m.infer"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$p"
(cd Lean && lake env lean -j 2 -DwarningAsError=true "../$p/Price.lean")
~~~
