# Can a fresh reply reveal an axis hidden from a single question?

**Janus Scatter · 2a · Observer measurements.** Yes. Give an input direction a fair random sign. Every axis then gives fifty-fifty first verdicts on all twelve requests. Even the whole pair of signed replies has the same distribution. But the next route and a later direction can distinguish groups of axes. Clearing the private flag [required for a faithful repeat](SHARP.md) leaves this effect almost unchanged.

[Reader plan](AXIS_PLAN.md) · [Reader](axis.py) · [Counts](axis.json) · [Checks](test_axis.py)

The operational question concerns a proposed description in which an input is completely specified by its twelve first contrasts. An observer retaining the input itself can of course distinguish the axes. Exclude that record and all copies from the comparison. The final law remains open.

## A sign computed from the hidden axis

Use ordinary openings with the positive hand. At each home use slot 0 on entry 1. Keep the two other incoming directions collinear. This fixes the initial route from the three incoming signs alone. Write $p$ for the selected signed input, $m,b$ for its first and second signed answers. Keep $D=b\cdot(m\times p)\ne0$. Let
$$
d=1/\sqrt5,\qquad v=\mathrm{sign}(m\cdot p)p,\qquad
s=\mathrm{sign}(b\cdot(m\times v)).
$$
The target $s$ is unchanged under reversing $p$. Given $m,b$ on distinct axes, exactly four input axes survive. Two give each target sign. The [pair probability](../janus_turn/ENTROPY.md#one-input-and-two-replies) is affine in $p$. Averaging over either sign of any axis therefore gives $(1+m\cdot b)/144$ for the signed pair. Thus the four surviving axes are equally likely even given the pair. The probability of retention is $(1/6)(5/6)(4/6)=5/54$.

## How the next route distinguishes them

The selected vote $T$ equals $\mathrm{sign}(D)$, so $sT=\mathrm{sign}(m\cdot p)$. For fixed $p$ and each $m$ oblique to it, summing over the eight allowed $b$ cancels every term linear in $b$ because they come in antipodal pairs. The two classes $m\cdot p=\pm d$ have five directions each with weights proportional to $1\pm d$. Consequently $\mathbb E[sT]=d$ in the retained population. This is an average over $m,b$.

The companion votes have mean $\eta=\sqrt5/72$ each and product mean $\eta^2$ even conditional on the selected directions. Given their inputs the comparison draws are independent, and the two [tie signs](SIGNAL.md) are pairwise fair even with these directions fixed. Using the three-vote majority formula and $\mathbb E[s]=0$, the route $\delta$ on entry 2 gives
$$
\mathbb E[s\delta]=(1-\eta^2)d/2.
$$
Without the private flag the same sum over $b$ works, and $\eta$ becomes zero. The predicted score would **increase** to $d/2$.

Now hide the route. Call the incoming directions at entry 2 on slots 2 and 1 respectively $l,r$. Use the fresh signed first answer $a$ sent on slot 0. Locating the page uses the tag. Scoring uses only $s$ and three directions. Since the expected answer is a third of its input,
$$
\mathbb E[a\cdot(l-r)\mid l,r,\delta]=\delta(1-l\cdot r)/3.
$$
Under ordinary openings the computations at distinct homes on entry 1 use disjoint incoming pages and independent fresh draws. At either neighbour the sent direction is uniform by rotation symmetry. The two directions are independent of each other and of the selected computation. Thus the predicted second score is one third of the first.

## What the books say

The alternative tested here is that, given the companion condition and the disclosed data in the test, the axes retain the independent uniform law over the surviving four choices. This holds for independent input lotteries if replacing their axes cannot affect the joint fresh reports used in the test. It is stronger than absence of a correlation in one marginal.

| Homes | Retained | Route score | Null threshold | Direction score | Null threshold |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 463 | 0.23542 | 0.14807 | 0.12644 | 0.11965 |
| 80 | 3,709 | 0.26233 | 0.05232 | 0.07615 | 0.04267 |

Both scores exceed the [planned thresholds](AXIS_PLAN.md) on both screens. The predicted means are 0.22339 and 0.07446. The thresholds test the hidden-axis alternative. They are not error bars about the predictions.

For either weight $w$ in the plan, fix the retained indices, the signed pairs and the weights. Under the alternative each target sign remains a fair coin. The conditional moment generating function of $\sum s w$ is the product of $\cosh(tw)$, bounded by $\exp(t^2\sum w^2/2)$. The two-sided tail at the stated threshold is at most $2/160$. The union bound needs no independence between the four tests or between neighbouring weights. The test reuses existing bookings. It rules out that compression of the disclosed data on the specified preparation. It gives no evidence against a reader that retains the input or an apparatus that can consult it.

## Which route is left if the lotteries must agree?

Consider a restricted repair with the Scatter word format. Keep the pulse code, fixed incoming sign labels, the first answer law at each slot and the majority rule on the three second signs whenever all three comparisons are tied. Keep the original opening route on degenerate triples. Require that replacing an input by an equal lottery on either orientation of any axis give the same distribution of **joint fresh reports**, with the other inputs fixed. Include the route, signed first answers and pulse labels in that comparison. Exclude the earlier inputs and their copies. This is a proposed condition on a reduced description. Agreement on the twelve means alone does not imply it.

* At the first entry take a lottery on an axis already present in another slot. Both orientations force the degenerate route, the product $U$ of the three incoming signs. Substituting any other axis must leave this certain. Neither branch can then differ from $U$.
* Fix any signed first answers $m_0,m_1,m_2$. Consider the event that these answers occur **and** the next route differs from the majority of the three second pulse signs. Use independent input lotteries on the axes of those answers. Only the branch with incoming directions exactly $m_0,m_1,m_2$ can give those answers. There all three votes tie geometrically, so the event has probability zero. Replace the three lotteries one at a time by arbitrary axes. The event stays impossible. Every branch has positive lottery weight, so no individual input triple can give it positive probability.

Hence the next route must always be that majority. This fixes the reported route, not the private votes. With the [pulse code](CAPACITY.md) its mean is $-U/2$ since each sign is fair and their product is $U$.

## What this costs in memory

Combine those routes with the [forced second reply](SHARP.md) under faithful repeats. Use independent fresh comparisons and keep only the stated label transport, active signed directions and routes as inputs to the next service. With no further use of stored inputs this realizes the required lottery equivalence. Given the sign history, the routes are fixed. Each incoming direction $p$ contributes the factor
$$
\frac{(1+p\cdot m)(1+m\cdot b)}{144}
$$
for the two signed answers. The separate request orientations are fair given the signed answers. The masks use no directions. Summing over the two input orientations removes all dependence on the chosen axis. This establishes equivalence for all subsequent newly authored words by composition, excluding forwarded copies.

There is an exact loss even with all the new words pooled. With the same independent sign preparation, vary just one signed opening direction $p$ to $p'$. Each comparison has transition matrix $K_{ij}=(1+i\cdot j)/12$ on signed ports. The twelve directions have zero mean and second moment $I/3$, so
$$
(K^n)_{ij}=\frac{1+3^{1-n}i\cdot j}{12},\qquad n\ge1.
$$
Only the second answer continues. Conditional on the sign history there is one path because the routes permute the contacts. At active entry $r$ the affected first answer is $2r-1$ comparisons from the opening. The remaining outputs of that entry and later ones use the same conditional rules given this answer. Thus the total variation for all newly authored words starting at $r$, even with the sign history disclosed, is
$$
9^{1-r}\frac1{24}\sum_j|(p-p')\cdot j|\ \le\ 9^{1-r}.
$$
With the history hidden the bound still holds. This calculation concerns the restricted correction. It rules out using that path alone for strong late directional memory. The sign labels have different dynamics. It says nothing about a field reconstructed from other records, a unit of time or a particle mass.

## Replay

Set `KERNEL` as in the [replay guide](README.md#replay). From the repository root run

~~~sh
m=model.candidate_laws.janus_scatter
python -m "$m.axis" "$KERNEL"
python -m "$m.axis" --report
~~~

Both majority series matched their original digests and independent Python settlements on every booking. The [archive](axis.json) gives the target sign, route, codes for the two dot products and multiplicity. Codes ±2 mean ±1 and codes ±1 mean ±$1/\sqrt5$. The report uses the archive.
