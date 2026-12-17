# Two cuts at a time recover the centre comparison

**2a · Terminal readings.** At count two of the [occupied nine](../row_14/README.md),
let $L,M,R$ be the rightward electric readings after seats 3, 4 and 5
in thirds. The [registered homes](../baryons/GUIDE.md) are 1557804864,
1557804352 and 1557806464. On matched fresh copies record $LM$, $LR$
or $MR$. Each pair denotes two readings from one trial. Keep every
outcome. Use the same preparation, orientation, exterior and continuing
clock alignment. This test needs no joint read of all three cuts.

## Why two extra coincidences suffice

The first four charges sum to $L$. Put $a=M-L$ and $b=R-M$.
The nine hold six charges $+1$ and either one zero and two $-3$ (N)
or two zeros and one $-3$ (P). Enumerating these compositions gives
26 possible triples on each arm, irrespective of the observed rates.

1. At fixed $L$, the six unordered pairs of charges have distinct
   sums $-6,-3,-2,0,1,2$. Thus $LR$ gives each unordered total.
2. Keep one vertex per possible charge and an edge per unequal pair.
   After subtracting equal pairs, $LM$ gives the total leaving each
   vertex. A vertex with one edge left fixes both orders on that edge.
   Removing such edges leaves only triangles. Each triangle has one
   free circulation, adding equal amounts along $-3\to0\to1\to-3$
   and subtracting them in reverse.
3. The triangles occur at $L=0,4$ on N and $L=3,4$ on P.
   After subtracting solved contributions, the $MR=(0,1)$ coincidence
   fixes one edge of the first triangle and $MR=(1,2)$ fixes one of
   the second. No other ambiguity survives.

The ranks before and after those coincidences are 24 and 26. The 17
$LR$ and 13 $LM$ cells share six $L$ totals. With normalization one
can send 16 $LR$ entries, omit one $LM$ entry per $L$, and add the
two coincidences. These 25 independent scalars are minimal for linear
measurements of arbitrary normalized tables on this support. A model of
the preparation can impose further restrictions.

## Which coincidence affects the sign?

Use the [one-contact forecast](../row_14/README.md#a-held-prediction-from-one-earlier-histogram)
with the separate premise that the ordinary bins stay fixed across
the contact. An unread $M<0$ mark changes only pairs whose two orders
give different signs in that binary test. At $L\ge3$ every possible
middle reading is nonnegative. Thus $LM,LR$ suffice for the forecast
on P. On N only $MR=(0,1)$ is needed in addition.

To see necessity on N, take the $L=0$ triangle. Put probability $1/4$
on each forward order and $1/12$ on each reverse, then reverse the
weights. Both tables have the same $LM,LR$ and $MR=(1,2)$. Write
$p_d=[(\pi/4)\sin w_d/w_d]^2$ with $w_d^2=(\pi/4)^2+(d/216)^2$.
The two marked centre means differ by
$(2p_9-8p_8/3)/6<-0.055$ in charge units. This comes from the two
switched edges $(-3,0)$ and $(1,-3)$, with $p_9<p_8$.

The control admits ordinary bin invariance for this one visit. In
each pair block give the first order conditional weight $u=3/4$ or
$1/4$. A relative phase can cancel its ordinary change $p(1-2u)$
when $(2u-1)^2\le1-p$, since the interference amplitude is
$2\sqrt{p(1-p)u(1-u)}$. Here $p\le1/2$. Mix the three blocks,
keeping the same spectators within each block. This is a control on
the allowed support, without assuming either table is a selected
stationary line.

[Decoder](pairs.py) · [Exact column checks and controls](test_pairs.py).
Omitted input cells mean zero. Restore any deliberately withheld
marginals by their known totals first. Integer and rational data use
exact comparisons. Floating inputs allow roundoff of $10^{-12}$ times
the largest input. This checks consistency, without a sampling model
or a correction for noisy rates.
