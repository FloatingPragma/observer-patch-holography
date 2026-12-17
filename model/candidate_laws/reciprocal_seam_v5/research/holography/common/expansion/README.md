# Can two observers measure expansion with the same detour?

**2a · Local reading.** On the registered Level 202 contacts, two observers compare each of two paths with a one-segment extension. The two observers use opposite extensions. In eight simulated trials the extension shifts each changed return by one active visit. **2b · Shared inference.** Multiplying two ratios of optical durations removes the two unknown mirror gains. If the readings are exact flight dates on uniform proper clocks and the detours have fixed comoving lengths, they exclude strict expansion over those intervals. If they only locate the first detectable visit, all 678 reported delays admit expanding, static and contracting guided models. The data supply no precise proper dates.

[Reader](echoes.py) · [Results](result.json) · [Finite identities](Loop.lean) · [Independent detector replay](test_echoes.py) · [Local chart](../../cycle/README.md)

## Which records enter?

Use [Level 202](../../../../cloud/receipts/level202-r13952/manifest.json), job `20261216-v5-r13952-02`, shot 0, SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [survey](../../../../openwave/echo/survey.json) SHA-256 is `8f25c1afc21997f6be24f2600d18d419a986f8d4ae94ff9d99b10650326ff171`. Add 1,597,150,000 to each short address. C is observer 0 at 1118.

Each [prepared path](../../../../openwave/echo/pilot.py) is an isolated tree with one label 5 among labels 1, blank internal fields and a common fixed exterior. Use the recorded primary. On copies compare the sender's terminal charge frequency with and without a local unread charge question at the last station's first arrival. Read the sender's first change in visits to its own transmitting contact after its first completed one. The contact registration comes from the archive. The interventions and terminal probabilities are computed follow-ups. The clock is a count of visits.

For each sender the two paths to the base mirror either take a short section or make a detour. Repeat both trials appending the next segment. The selection is retrospective. We find 363 quartets with distinct base delays. Of 373 ways to pair quartets appending opposite directions, six preserve first contact, sender's first layer and period within each quartet. All six use the same extension. The tests overlap. For the following choice the period has four layers on all eight paths.

| Sender | First contact, layer | Base mirror | Base returns | Extended mirror | Extended returns |
|---|---|---|---|---|---|
| 1117 | 1119, 4 | 1115 | 4, 8 | 1114 | 5, 9 |
| 1107 | 1106, 2 | 1114 | 5, 9 | 1115 | 6, 10 |

The [receipt](result.json) names each full path. An independent propagation of the two projected branches with no phase restart recovers all eight first changes. Their absolute sizes exceed .000647. The survey uses a numerical threshold of $10^{-10}$, with no finite-shot error bars. An error below .0001 per computed terminal probability would preserve these first changes at threshold .0003. The phase match checks the schedule at the source. No comparison here equates those layers or visits with a proper duration.

## One timing comparison

Let $a,b$ denote the optical duration between the two base receptions and between the two extended receptions at 1117. Use $c,d$ at 1107. Require reproducible emission and reception dates across copies. Assume the optical response to a given detour has an unchanged positive magnitude within each quartet up to a gain of the receiving mirror. The two gains follow the mirror across both senders. This gives the entire required premise on the four spans,
$$
(a,b,c,d)=(ux,vx,vy,uy),\qquad x,y,u,v>0.
$$
All sender and mirror offsets constant across either pair cancel. Different launch origins, detour lengths and positive conversions per sender are allowed. This premise is equivalent to $bd=ac$. For sufficiency take $u=1,v=b/a,x=a,y=d$. Either observer's ratio alone can always be absorbed into the unknown gain ratio. The reverse comparison gives one independent prediction, $d=ac/b$.

A physical example is a reciprocal path of comoving length $L$ at unit conformal speed. A fixed extension adds the same length to either prefix. Fixed additive optical lags cancel. Even a proper wait $w_j$ at mirror $j$ in the exponential family works. In optical coordinates $Y=(1-e^{-Ht})/H$ a wait maps $Y$ to $e^{-Hw_j}Y+(1-e^{-Hw_j})/H$. The reception date depends affinely on $L$ with slope $1+e^{-Hw_j}$. A fixed sender recording lag multiplies these slopes by the same factor on its trials. Changes of path caused by the extension, path-dependent delays or a varying dispersion can violate separability. This comparison alone cannot establish those calibration properties.

### What determines the sign?

Let $\delta_i>0$ be the proper duration of a visit at sender $i$, provisionally uniform within each quartet. For exponential expansion $b/a=e^{-H\delta_1}$ and $d/c=e^{-H\delta_2}$. Closure forces $H=0$, even with independent sender rates. More generally the optical differential is $dt/a_{\rm scale}(t)$. With a nondecreasing scale, shifting an equal proper interval forward never increases its optical span. One strict decrease violates closure. This applies only over the observed intervals under the timing premise.

**For arbitrary calibrated durations**, compare the four positive proper spans in the same order as $a,b,c,d$. Write $R$ for the product of the two extended-to-base duration ratios. Require that both endpoints in each extended interval are later than their counterparts. No cross-sender synchronization is needed. Within the exponential family the sign of $H$ equals the sign of $R-1$, even for independent unknown positive clock units.

Indeed integrate $e^{-Ht}$ over each proper interval. The product of optical span ratios equals $R$ at zero. Its logarithmic derivative is the sum of base means of $t$ minus extended means under the density proportional to $e^{-Ht}$. Each mean strictly increases when both endpoints move forward, since this removes the lowest dates and adds higher ones. Thus the product decreases strictly. As $H$ goes from negative to positive infinity, the later upper endpoints and then later lower endpoints give limits infinity and zero. This proves existence and uniqueness for the four-span equality at fixed clock conversions. Absolute rate and global geometry require more information.

If the dates have error at most $\epsilon_i$ in sender units, subtract $2\epsilon_i$ from each extended duration and add it to each base duration for a lower bound on $R$. Reverse these signs for an upper bound, retaining positive durations and endpoint order. Expansion needs the lower bound above one. With the first seven dates held exact, the eighth date would have to exceed 10. The [designed controls](result.json) give 10.0829053304 at $e^{-H\delta}=.99$ and 9.9227023618 at 1.01 with equal units. The clock labels are supplied only in these controls.

### A sufficient comparison for the de Sitter branch

Use the optical chart, calibrated current interval and rate agreement of [the pair-history proposition](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L21059). Under these hypotheses the [interval clock proof](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/OBSERVER_VOLUME_HISTORY.tex#L836) gives the following test on the two detours. The proper clock is fixed by the oriented modular readings, with $X=e^{-\kappa s}$ at each reception. Compute the product $P$ of extended-to-base differences in **X** at the two senders, always taking positive differences.

* For the expanding half-line optical dates are affine in $-X$, so $P=1$.
* For a finite interval the dates have form $B-A X/(1+kX)$ with $k>0$. For one sender write $(X_1,X_2)$ at the base and $(X'_1,X'_2)$ at the extension. Each $X'_j<X_j$. The optical ratio exceeds the X ratio by the factor $\prod_j(1+kX_j)/(1+kX'_j)>1$.
* The future half-line uses $B+A/X$ and the factors $X_j/X'_j>1$.

Consequently **$P=1$ forces the expanding half-line at both stations** by closure. $P>1$ rejects this clock model. For a lower confidence bound $P\ge p> X'_j/X_j=\alpha$, each factor is at most $1/p$, so $kX_j\le(1-p)/(p-\alpha)$ and the future half-line is excluded. For that station the corresponding metric factor relative to the expanding patch with the same tip and radius is at most $(1+(1-p)/(p-\alpha))^2$ forward from that mark. The [Lean proof](Loop.lean) checks the span identities and strict tilt used here.

Uniform modular steps at the observed visits instead give $P=q_1q_2<1$ for $q_i=\exp(-\kappa_i\Delta s_i)$. A finite interval can mimic equal spans by passing through a turn. For each sender take $q=.81$ and $kX_{\rm first}=q^{-5/2}$. Both spans are equal and the expansion rate changes sign. This is an exact control of the four-span condition alone. The measured visits have no identified current algebra, proper calibration or direct optical access. The [other guide phase experiment](../../clocks/expansion/README.md) uses different preparations.

## What if the signal arrives between records?

Suppose a first changed visit $m$ brackets the actual optical completion in $(m-1,m]$ in sender units. This requires a reliable prompt detector. Even granting uniform proper periods, equal emission epochs and a common per-link optical round trip $s$, the full delay table is ambiguous. These last restrictions serve to construct compatible alternatives. They supply no timestamps for the observers.

Set $q=e^{-H\delta}$ and normalize the first optical period to one. Write $Y_n=\sum_{j=0}^{n-1}q^j$. Every path with $m$ segments has measured delay $m$, and every length from 1 to 12 occurs. Thus the exact test of these brackets is
$$
\max_{1\le m\le12}Y_{m-1}/m < s \le \min_{1\le m\le12}Y_m/m.
$$
The [rational calculation](echoes.py) gives $0.945464719118 < q < 1.017256831229$ to the displayed precision. The receipt gives enclosing intervals for both endpoints. Below one the upper bound on $s$ comes from 12. Every ratio $Y_{m-1}/Y_{12}$ for $m\ge2$ decreases strictly with $q$ by splitting off the higher powers. Above one the upper bound is 1 and the largest lower bound is $Y_{11}/12$, by increasing increments. This proves the bounds are sharp in this restricted model.

| $q$ | $s$ | Delays in their bins |
|---|---|---|
| .95 | .76 | 678/678 |
| 1 | .95 | 678/678 |
| 1.01 | .98 | 678/678 |

A separate ambiguity survives even with exact marks if cadence is free. Assign optical dates $Y_n=n$ and transform to proper dates $-\log(1-Hn)/H$ for any $H$ with $12H<1$, taking $n$ at zero. All delays are unchanged. The same reciprocal guide lengths then give unequal proper increments.

## Guided lengths and direct distances

Each of the [16 placements](../../cycle/README.md) admits a Euclidean guide network with unit straight segments on the measured contacts. Scale each segment to $s/2$ and follow the prescribed path out and back. All 10,848 path sums agree. Among 105 pairs, 44 squared direct chord lengths vary across these placements, even though every minimum guided delay agrees. For 785 and 1104 the squared chord can be 3 or 5 in unit-segment coordinates.

**Direct geometric control.** Take only the 210 directed minima. Suppose distinct locations in a spatially flat comoving chart and one conversion per sender from exact minimum delay to direct comoving chord, allowing arbitrary sender rate and offset. The same sender must assign equal chords to equal readings. Consider these five ordered pairs.
$$
(1104,1105),\ (1112,1114),\ (1107,1118),\ (785,787),\ (796,1106).
$$
For any two pairs, the [ten comparisons](result.json) exhibit one pair whose two endpoints each report equal minima to the two members of the other pair. Both reporting points lie on the same perpendicular bisector. Hence their displacement is orthogonal to the other displacement. Five nonzero perpendicular directions are impossible in three dimensions. Quantitatively, for five unit displacement vectors the Gram matrix has trace 5 and rank at most 3, so its squared Frobenius norm is at least $25/3$. Some absolute dot product must be at least $1/\sqrt6$. This gives a tolerance test if an independent calibration bounds the squared chord differences and the two segment lengths. Uncorrected target offsets can break equal-chord inference.

**Static control with target offsets.** Even allowing nonnegative additive delays $b_i,c_j$ at each sender and mirror, suppose the chord is $\ell_{ij}=r_i m_{ij}-b_i-c_j$ with $r_i>0$. C has three unit-delay neighbours 1106, 1113, 1119 at pairwise delay two. Each has a further unit neighbour at delay two from C. On a measured two-step triple $i,j,k$ the triangle inequality gives $r_i+b_j+c_j\le r_j$. Applying this through each central edge in both directions forces equal rates and vanishing delays there. C must lie between each pair of its three neighbours at equal positive distance. A Euclidean point has a unique antipode through C, contradicting three such neighbours.

These exclusions concern the specified direct readers. The [surface reconstruction theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean#L93) uses an independently measured Gram table. Guided echoes alone supply neither that table nor the optical and clock premises of the branch test. A decisive comparison would calibrate four reception dates on each sender's continuing clock and verify the invariant detour response across the same preparations.

## Replay from RER

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.expansion
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/expansion
.venv/bin/python -B -m "$p.echoes"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Loop.lean")
~~~
