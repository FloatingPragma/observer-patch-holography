# A turn that preserves a reference direction

**Janus Normals · paired service · 1, 2a and 2b.** A home can predict a transverse response at its third question from the first two signed answers. In the effective qubit description the operation preserves the first projection and rotates the perpendicular part with a loss of contrast. The local rule uses neither a clock rate nor an angle of rotation. The price is a change on one in five repeats of the middle axis after an oblique pair. The final law remains open.

[Plan](PAIR_PLAN.md) · [Earlier exclusion](RESULTS.md) · [Records](paired.jsonl) · [Reader](paired.py) · [Checks](test_paired.py)

## 1 · A change on the poles that used to be invisible

The [earlier service](RESULTS.md) checked only the current direction $v$ for a tie with the private pole $u$. Its turn took the mean outside the qubit ball. In the paired service a third comparison with oblique predecessors $p,v$ checks both. Neither tied gives the usual sign from $v$. With just one tie, take the sign of $h(v\times p)\cdot u$. With both tied, take a fair sign. The two orientations $h=\pm1$ are design choices. The control $h=0$ uses a fair sign whenever a tie occurs. The signs of the other report and of the returned decision still follow the [same operation](law.py). The same settlement argument applies.

The choice to combine the two planes has a reason. To preserve the projection on $p$, change nonzero signs of $v$ only on poles perpendicular to $p$. Their contribution to a request on $p$ vanishes. No change of the final request or of the pulse alphabet is needed.

## 2a · Deriving the response

Take $a_0=p\cdot v=\pm1/\sqrt5$, $s=2/\sqrt5$, $e=(v-a_0p)/s$ and $f=(v\times p)/s$. Let $a,b$ be the two positive [normal projections](RESULTS.md#2a--predict-the-turn-and-its-cost-together) and $Z=5(a+b)$. The final signed reply is $r$. For a fixed request $q$ its verdict has mean $q\cdot R$.

Start with $R=v$ from fair ties on the current direction alone. The following two changes determine $R$.

* On the plane perpendicular to $p$, exactly four normals have nonzero projection on $v$. Their old sign sum points along $e$ by reflection of that pentagon of axes. Its dot product with $v$ is $2(a+b)$. Removing their contribution subtracts $2e/(5s)=se/2$.
* On either plane the four single ties contribute along $hf$. On each, the signed sum along that unit direction is $2\cos(2\pi/5)+2\cos(\pi/5)=\sqrt5$. The common normal is omitted from both sums.

Consequently, with $c=2\sqrt5/(sZ)=\tan(\pi/5)$,
$$
 R=a_0p+s(e/2+hcf),\qquad \mathbb E[r\mid p,v]=R/3 .
$$
Here $q$ is fresh and uniform for the second equality. With an aligned middle direction the earlier rule applies and $R=v$. The two separate signs are fair at fixed verdict by pole reversal. On the oblique comparison $R\cdot v=3/5$, so the next signed direction flips with probability $1/5$ given an axis repeat. Exact immediate repeatability of a single undisturbed question cannot describe this whole operation.

### What rotates?

At fixed first record $p$, the same linear map sends every state vector $v$ to
$$
 T_p(v)=(p\cdot v)p+\tfrac12(v-(p\cdot v)p)+hc(v\times p).
$$
It is a valid qubit channel. Mix rotations by $+\pi/3$ and $-\pi/3$ in the sense from $e$ toward $f$ with probabilities $1/2+hc/\sqrt3$ and $1/2-hc/\sqrt3$. Their sine and cosine means give precisely the map above. The probabilities are positive. Equivalently, turn the transverse part by $\arctan(2hc)$ and reduce its length by the factor $\sqrt{1/4+h^2 c^2}$. The turning services give 0.96804 radians in opposite senses and retain 0.88197 of the transverse contrast.

Conditioned only on $p$, the ordinary second comparison has mean $p/3$. Thus the effective reference has eigenvalues $2/3,1/3$. Both rotations preserve that reference and can be written as modular turns with parameter magnitude $\pi/(3\log 2)$. This decomposition is a consequence of the effective response. The private rule does not sample a modular time. Many distributions of turns have the same first Fourier moment. In particular a deterministic rotation cannot account for the lost contrast. The calculation does not establish a common time between different references or the modular dynamics of the written journal.

## 2b · Comparison after settlement

Home 0 and the highest home agreed after each settlement. The two collections are copies of one experiment. The [counts](paired.jsonl) cover 6,144 complete releases, each checked against Python settlement. Group the authors by the two earlier signed replies. The means project the last reply onto $p,e,f$ and the predicted unit vector. Widths for the first four scores and the flip fraction are simultaneous at 95 percent under the independent draw model. The printed widths include rounding.

| Homes | Hand | Group | Authors | First | Along $e$ | Along $f$ | Predicted direction | Width | Flips | Fraction width |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1 | Acute | 12391 | 0.15658 | 0.15420 | 0.21269 | 0.30569 | 0.03546 | 398/2099 | 0.04306 |
| 20 | 1 | Obtuse | 4718 | -0.15076 | 0.14693 | 0.22218 | 0.30603 | 0.05745 | 143/755 | 0.07180 |
| 20 | -1 | Acute | 12393 | 0.15161 | 0.14628 | -0.22757 | 0.31000 | 0.03545 | 403/2045 | 0.04363 |
| 20 | -1 | Obtuse | 4751 | -0.14547 | 0.13894 | -0.21766 | 0.29624 | 0.05725 | 166/795 | 0.06997 |
| 20 | 0 | Acute | 12173 | 0.15533 | 0.14311 | 0.00466 | 0.21102 | 0.03577 | 410/2048 | 0.04360 |
| 20 | 0 | Obtuse | 4842 | -0.14212 | 0.14830 | 0.00048 | 0.20536 | 0.05671 | 178/840 | 0.06807 |
| 80 | 1 | Acute | 49416 | 0.14888 | 0.15401 | 0.21184 | 0.30119 | 0.01776 | 1593/8314 | 0.02164 |
| 80 | 1 | Obtuse | 18829 | -0.14985 | 0.14685 | 0.21628 | 0.30132 | 0.02876 | 638/3168 | 0.03505 |
| 80 | -1 | Acute | 49202 | 0.14896 | 0.15133 | -0.21711 | 0.30368 | 0.01780 | 1662/8285 | 0.02168 |
| 80 | -1 | Obtuse | 18853 | -0.14437 | 0.14869 | -0.21636 | 0.29958 | 0.02875 | 665/3200 | 0.03488 |
| 80 | 0 | Acute | 49409 | 0.14662 | 0.14825 | 0.00216 | 0.20850 | 0.01776 | 1625/8178 | 0.02182 |
| 80 | 0 | Obtuse | 18812 | -0.14638 | 0.14822 | 0.00512 | 0.20831 | 0.02878 | 641/3130 | 0.03527 |

All sixty planned intervals contain their predictions. Both turning hands exclude zero transverse turn in both classes on both sizes. All twelve flip intervals exclude unchanged middle answers. The score for a pure rotation in the predicted direction would be $1/3$. All 80-home groups and the 20-home controls exclude it. The 20-home turning groups leave it unresolved. The controls retain the projection along $e$ but lose the signed response along $f$.

The [separate comparison](paired.py) takes the first 512 small-sphere releases of the **opposite** oblique class at the same hand. For each of twelve tests the prediction interval overlaps the corresponding second-half interval. For all eight turning comparisons that interval and its sign reversal are distinguishable in the new data. The four fair comparisons remain consistent with zero. This uses the plan's separate error budget. The comparison tests transfer of a mean across preparations. It does not show that a signal passed between the collectors.

**Remaining test.** A sequence of such turns requires another measured question and a rule for carrying the first reference through that sequence. These three replies cannot test the resulting composition. They supply neither a calibrated duration nor a particle mass. The [return service](RETURN.md) brings in a neighbour’s first answer to test two successive steps.

## Replay

Set KERNEL as in the [first replay](RESULTS.md#replay). The rows keep its histogram convention, in order of screen size, hand and half of the release. The service changes in [Python](law.py) and [the Collider operation](operation.mjs) are selected only for this experiment.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals
d=model/candidate_laws/janus_normals
python -B -m "$m.paired" "$KERNEL" | diff "$d/paired.jsonl" -
python -B -m "$m.paired"
python -B -m pytest -q "$d"
~~~
