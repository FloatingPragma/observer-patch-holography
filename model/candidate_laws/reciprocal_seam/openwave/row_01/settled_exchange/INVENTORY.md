# When can a regional charge change by half a weak exchange?

**Compare the same set of stations with one weak single at each station
in both records. Every sharp change is a whole multiple of the exchange
gap.** This holds for arbitrary real upper and lower responses $u,l$.
The gap $g=l-u$ must be nonzero to serve as a unit.

In the [Level 1 replay](readings.json), observers 1 and 3 calibrate the
gap by exchanging the two products of a completed strict service and
then undoing the exchange. Observers 25 and 66 repeat the comparison.
The two pairs measure the same magnitude, 3 raw units. A separate exchange
between 1 and 25 changes the first pair's sum by $-3,0,+3$ on 4, 8 and 4
of the 16 equally weighted alternatives. The second pair reports the
opposite. These are [fresh preparations on the recorded chart](DESIGN.md).
Each observer compares its own successive receipts. The [cut identity](../ChargeSector.lean)
uses a balanced opening so that a sum at the boundary reads the charge
inside. An average over alternatives can fall between sharp readings.

## What the strict service changes

Use the vacancy as zero and the additive double response $d=u+l$.
Take the difference from a specified pair of equal singles in the
same order at the same two sites.

| Reference | Double and vacancy before service | One of each weak single after service |
|---|---|---|
| Two upper | $(l,-u)$ | $(g,0)$ or $(0,g)$ |
| Two lower | $(u,-l)$ | $(-g,0)$ or $(0,-g)$ |

Before service the first row can give any two real numbers $x,y$ by
taking $l=x,u=-y$. With $l=-u\ne0$ both sites carry exactly half the
gap relative to the upper reference even though the double has zero
charge. These are alternative response laws. In the deployed law
$(u,l)=(0,-3)$, that raw comparison already gives $(-3,0)$.

A separate diagnostic subtracts $\alpha$ times the load from every
reading, including the reference. At $\alpha=d/2$, both pre-service
**residuals** against the upper reference are $g/2$. Their raw readings
are unchanged. After service each site and its reference have the same
load, so the subtraction cancels for **every** $\alpha$.

On any equal-sized sets of weak singles, with any sharp arrangement as
reference, the change is $g\,\Delta N_L$, since every increase in the
lower count replaces an upper. This excludes either sign of half the
gap. Identification of the gap with the vacancy-referenced parent is an
extra condition. Solving $g=d$ or $g=-d$ gives exactly $u=0$ or $l=0$.

## What if other stocks cross the boundary?

Let $C$ count colour singles, all with response $c$. Put
$W=N_U+N_L+2N_D$, $K=N_L+N_D$ and $J=2C-3W$.
Every $\Delta$ means observed minus reference. Additivity gives

$$
\Delta Q=c\,\Delta C+u\,\Delta W+g\,\Delta K.
$$

Fixed $C,W$ suffice without trace balance. More generally, $\Delta J=0$
is equivalent to $\Delta C=3k,\ \Delta W=2k$ for an integer
$k=\Delta C-\Delta W$. Then

$$
\Delta Q=g(\Delta K-k)+k(3c+u+l).
$$

With trace balance $3c+u+l=0$, the last term vanishes. Without it, all
equal-index inventory comparisons are multiples of $g$ exactly when
the trace itself is such a multiple. Three colours and a double versus
empty slots measure the trace. In the replay they leave the same region
together with net change zero. In a different trial three colours leave
while a double enters. The index changes by $-12$ and the observed
change $-6$ happens to be a multiple of the deployed gap.

**The condition on $J$ is exact for a guarantee across all trace-balanced
responses.** If $\Delta J\ne0$, choose $g=1$,
$u=(-3c-1)/2$ and $l=(1-3c)/2$. Then

$$
2\Delta Q=c\,\Delta J+2\Delta K-\Delta W.
$$

Choose $c=(\pm1-2\Delta K+\Delta W)/\Delta J$ using a sign with
nonzero numerator. This gives one signed half with nonzero colour and
parent responses. It changes the response assignment while retaining
both inventories. It predicts no such half on the deployed table and
makes no claim that the process reaches every inventory.

[Inventory.lean](Inventory.lean) proves these implications, including
`universal_exclusion_iff` and `gap_matches_parent_iff`. The
[replay](replay.py) checks the preparations and the actual alternatives.
From the research repository root run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/settled_exchange
(cd Lean && lake env lean -j 2 -DwarningAsError=true "../$p/Inventory.lean")
~~~
