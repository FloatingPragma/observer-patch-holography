# Can one clock conversion serve all three packets?

The angular comparison is conditional on the [Joint instrument](../README.md), including coherent recombination and Born sampling.

**No exact common factor survives the comparison.** On Duet Joint at level 0, the observers changed the background reserve and measured three different ratios of angular frequencies. The final law remains open. This test concerns the supplied detector family and two uniform backgrounds. It does not exclude other clocks.

[Plan](PLAN.md) · [Run](rest.py) · [Reports](rest.gz) · [Checks](test_rest.py) · [Current prediction](README.md)

## 1 · Substrate

Repeat the seven preparations with fresh strict repairs. In each, split the signal from 5 uniformly over the twenty homes. Apply no contact turn. Use the same two ring labels as in the [directional experiment](README.md). Call the normalized difference of those slots $f$ and the odd idle slot $u$. Both are uniform across homes in that ordering. Each detector uses the same construction at every price.

## 2a · Observer measurements and effective fields

The two contact weights are equal. Reflection negates $f$ and exchange negates it again, so one step leaves $f$ fixed. The odd slot belongs entirely to the rotating plane at zero turn. Its return amplitude at stop $n$ is $\cos(n\omega)$. The two experiments on separate copies are as follows.

1. Launch $(f+u)/\sqrt2$. Each home counts arrivals on $(f+u)/\sqrt2$, on $(u-f)/\sqrt2$ and outside the pair. The difference of the first two probabilities, summed over homes, is $\cos(n\omega)$.
2. Launch $u$. Count the odd slot against all other slots. The difference is $2\cos^2(n\omega)-1=\cos(2n\omega)$.

Use the [cosine inverse](../../duet_watch/ruler/read.py) separately on each detector over $[0,\pi]$. Across all seven settings both detectors have one surviving interval each. Denote the two inferred angles by $a,b$. All seven intervals for $b/a$ contain two. The calculation does not assume this ratio when inferring either angle.

Can one use the field difference $D(a)=2\sin(a/2)$ as an angular frequency on an additive clock? The second detector sees twice the phase per exchange. After conversion and division by two its reading relative to the first is

$$
\frac{D(b)}{2D(a)}=\cos(a/2)=\sqrt{\frac{y}{x+y}}.
$$

Here $-x,y$ are the roots inferred from [directions alone](README.md). This is exactly the ratio of angular inertia to work predicted by the uniform equation in the stated turn units. All seven **independently inverted** ratio intervals fall inside the corresponding directional forecasts and exclude one. On the preparation funded by repairs alone, directions predicted 0.98824 to 0.98905. The two rest counters gave 0.98864 to 0.98868. This finite identity explains why the work calibration succeeds and why applying it to every beat fails. It leaves the difference equation intact.

## 2b · Shared readings

For each funded packet compare the first detector with 20 opening halves per home to the same detector with 6, before the extra funding. The two backgrounds differ by fourteen spare halves per home after the debit. Match each payment separately. Both instruments use 65,536 independent detector draws per stop on copies without feedback. There are 700 binomial proportions, with tail $0.01/2000$ on each side. The simultaneous coverage is at least 99%. The [directional comparison](README.md) has its own 99% budget. Taken together the two experiments have at least 98% coverage by a union bound.

| Payment in halves | Angular ratio | Ratio of differences |
| ---: | ---: | ---: |
| 7 | 0.803350 to 0.803454 | 0.803477 to 0.803581 |
| 20 | 0.802449 to 0.802493 | 0.803500 to 0.803543 |
| 32 | 0.800763 to 0.800790 | 0.803508 to 0.803534 |

For positive ratios with smallest $L$ and largest $H$, any common conversion $C$ incurs maximum relative error at least $(H-L)/(H+L)$. At the optimum $C/L-1=1-C/H$, giving $C=2LH/(H+L)$. Intermediate ratios cost no more. Propagating the unrounded bounds puts the least possible worst error between 0.1596% and 0.1677%. This bound allows any choice of one positive factor.

The difference ratios all include $e^{-14/64}$, the ratio of the two stationary ready probabilities. So the hand predicts how the difference changes, while the angular measurements resolve a departure from that prediction. The two homogeneous changes measure a response to a reserve background. They supply neither a clock on a moving trajectory nor a gravitational redshift between independently ranged homes.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). It executes all steps through stop 4096 for each detector. Both platforms gave uncompressed SHA-256 25072fb3bd7baa0868eac55a8feedbfcad7664aa58bf50ea301b0e1eb132fa89.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.current.rest 3
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint/current/test_rest.py
~~~
