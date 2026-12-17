# Can a single sweep price the two cores?

**OW-14 · 2a.** The N and P profiles can keep the same shell signs
while the ordering of their excitation prices reverses. There is a
separate problem even with the preparation left free. Among sums of
arbitrary charge-table scores and independently weighted dressed odd
rates at each stop of one sweep, **only constants on each arm are
conserved** under the numerical bounds below. The test allows scores using the entire nine-site charge
layout, including joint correlations.

[Experiment](sweep.py) · [Receipt](sweep.json) · [Tests](test_sweep.py)

## What the observers compare

Repeat the [flat split experiment](UNIFORM.md) without the random
delay. The [registered homes](../baryons/GUIDE.md) come from v5 job
20261216-v5-r13952-02, shot zero. The manifest digest is in the receipt.
The preparations are follow-ups. Park stock 4 at the tenth home on N,
stock 5 on P. For each of the 252 equally likely sharp charge layouts
on the first nine homes put the six positives in two alternating colour
triples in positive rank order. The initial cuts are cumulative
charges in thirds. Supply isolation, a zero exterior and the
[registered release](../../SPEC.md#release-and-detection) on the eight
path contacts, without the shortcut or face turns. Count the matched
layers (6,2), (7,1,5), (4,0), (3) including waits by each holder.

Use fresh copies for every stop. At each of four consecutive counts
measure squared electric cuts divided by 108, including the parked
cut, and on separate trials π/2 for each odd answer on an active
dressed swap. Add to obtain $D$ in radians per sweep. The odd analyser
is supplied. Subtract the same-arm reference from randomizing the
triples over their ten partitions. This mixed reference is invariant.

| Starting count | N excess | P excess | N minus P | N centre | N outer pair |
|---|---:|---:|---:|---:|---:|
| 28 | 1.098962 | 1.087942 | +.011019 | +.023126 | −.068397 |
| 56 | 1.084058 | 1.089993 | −.005935 | +.023002 | −.068783 |

**2b.** All seven [World receivers](../world/README.md) agree on
contact radii 4,3,2,1,0,1,2,3,4 around 1557804352. At both starts,
the first three N shells are positive, the last two negative, and all
P shells positive. Errors below .006 per shell and .001 per price
including each reference preserve the results. These are required
precisions. The counts were selected in analysis. No global time,
proper distance or rest frame is inferred.

One matched pair shows how large the drift can be. The N layout
in thirds is $(1,1,0,1,1,1,-3,1,-3)$. On P swap seat 6 with the
companion at 9 and set the corresponding cuts. Their first two sweep
means are 10.73349 then 9.01724 on N and 12.74619 then 10.86823 on P.
These were the largest absolute first differences among the sharp
layouts in each arm. Any conserved Hermitian reading must differ from
$D$ by more than .85 in operator norm in each arm. Otherwise its
constant mean on the two dates would be within .85 of both answers.

## Could a fixed change of weights repair conservation?

Allow every real score of the charge layout and every edge's full
odd projector $O_j=(I-S_j)/2$ on separate copies at each offset
0 through 3. Include inactive edges as extra possible questions.
Even allow all these readings again at offset 4. Coefficients can
differ by arm, edge and offset but must repeat on the next sweep.

* At offset 0 keep 251 layout indicators besides the constant. At each
  later offset group layouts agreeing on all cuts outside the preceding
  layer. The group indicators pass unchanged through that layer,
  so one layout indicator per group reduces to preceding readings and
  the other members. Keep 123,162,123,70 new indicators successively.
* Across a visit of edge $j$, the combination $E_j^2/108+(\pi/2)O_j$
  is conserved exactly. It commutes with the remaining terms because
  other active edges are disjoint and only visit $j$ changes cut $j$.
  Remove each odd rate just after its own visit. This leaves 25 odd
  coefficients before closure and 32 with closure.

Keep the launch tag for each sharp layout. Row $(i,n)$ of $M$
is the vector of retained rates on launch $i$ at sweep $n+1$ minus
that at $n$. There is no intermediate measurement. Both arms give

| Stops per score | Consecutive differences per launch | Matrix | Lower bound on least singular value |
|---|---:|---:|---:|
| 0–3 | 3 | 756 × 684 | .00070 |
| 0–4 | 4 | 1008 × 761 | .00000060 |

Conservation requires $Mc=0$. Only $c=0$ works. The reductions are
identities on the entire fixed-stock space, independent of colour.
The [v5 embedding](../row_13/README.md) is needed only to propagate
the split test inputs. Thus conservation on the full sector cannot
be rescued with another input. With just these launch tags, fewer
consecutive differences have too few rows to prove this rank.

This is a numerical certificate. For the computed matrix the test
constructs a left inverse $B$ and checks the Frobenius residual below
$10^{-5}$. Allow $10^{-4}$ on that residual, a factor 1.0001 on the
computed Frobenius norm of $B$, and absolute error $10^{-10}$ on each
propagated rate. For $m$ entries, a lower bound is

$$
(1-10^{-4})/(1.0001\|B\|_F)-2\cdot10^{-10}\sqrt m .
$$

This follows from applying $BM$ to a unit column and bounding the
rate perturbation in Frobenius norm. An empirical repetition must
replace the rate errors with actual uncertainties. The full test is
poorly conditioned on N. The result excludes fixed additive scores
in this class. It allows additional phase-sensitive questions,
conditional products of charge and exchange, and longer clocks.

## What survives?

For the sweep $U$, write $P_j$ for its distinct phase projectors.
Then $\sum_j P_j D P_j$ is conserved and agrees with $D$ on every
stationary input. Every unit vector in a single phase block is
stationary as a preparation, so polarization determines that entire
block. Conservation kills the other blocks. This proves uniqueness
under that calibration. The [delayed comparison](UNIFORM.md#what-orders-on-the-same-copies)
approximates this reading on the tested singlets. The split and mixed
means differ by more than .5 on each arm, excluding a constant.
It therefore cannot be replaced by the single-sweep scores above.

The conserved excess orders N above P by .193286. The choice of mixed
reference, the [recoil sign](RECOIL.md) and the [freedom to redistribute
charge price](../baryons/REACTION.md) still prevent a rest-mass
inference. The shorter test isolates a distinct failure of conservation
even before choosing how to compare the two arms.

Receipt rates and means use hundred-millionths, singular values and
bounds ten-billionths. Replay from the repository root

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
python -B -W error -m "$p.sweep"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_sweep"
~~~
