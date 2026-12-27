# Does the question in the middle matter?

**Janus Normals · return service · 2a and 2b.** Yes. On all three hands the reply back to the sender depends on what the other neighbour asked, even with its answer hidden. An effective single operation that can read that question remains possible. The final law remains open.

[Plan](SETTING_PLAN.md) · [Reader](settings.py) · [Independent releases](settings.jsonl) · [Checks](test_settings.py)

## What could the endpoints miss?

In the [return experiment](RETURN.md) the two inputs are $p,v$. Home 0 knows both before answering 3 on the larger chart. A reader who does not know 3's request can predict the entire reply to 8 from a **single** effective qubit channel $T^2/3$, a double application of the [paired map](PAIRED.md) with depolarization. For each last request this gives the same mean verdict as the return service. The signs split fairly at fixed verdict in either description. No analysis of those endpoints alone can separate the two accounts.

Now disclose 3's request $q$, keeping the answer hidden. The conditional mean of that signed answer is $q(q\cdot u)$ with $u=Tv$. Thus with $D=Tq(q\cdot u)-Tu/3$ the conditional mean of the final signed reply $t$ changes by $D/3$. Its average change is zero, but **the direction of change is predictable**. The all-request score is $D\cdot t$.

At fixed $p,v$ every reply independent of $q$ scores zero in expectation. In the actual service the mean is $\mathbb E[|D|^2]/3$. Indeed the twelve signed requests have second moment $I/3$ and fourth moment
$$
 \mathbb E[q_iq_jq_kq_l]=
 (\delta_{ij}\delta_{kl}+\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})/15 .
$$
Here the twelve choices are signed directions on six axes. One way to check the identity is to take the cyclic permutations of $(0,\pm1,\pm\phi)$ divided by $\sqrt{1+\phi^2}$. Products with an odd exponent cancel, and the two remaining moments are $1/5$ and $1/15$. Expansion gives
$$
 \mathbb E[D\cdot t]=
 \operatorname{tr}(T^\top T)|u|^2/45+|Tu|^2/135 .
$$
This is also the reduction in expected squared prediction error from using the setting, multiplied by three. The two predictors use the same calibration and the same measured inputs.

## What arrived on 80 homes?

The [same disjoint matching](RETURN_PLAN.md) on 4,608 fresh spheres gives these results. Every full settlement agreed with Python, including the final books at 0 and 79. The counts include each oblique pair once. Values following the means are simultaneous 95 percent half-widths under independent draws, including rounding.

| Hand | Oblique pairs | All requests | Predicted | Along $e$ for axis $p$ | Along $e$ for axis $v$ | Along $f$ for axis $p$ | Along $f$ for axis $v$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| +1 | 30,698 | 0.04956 ± 0.01362 | 0.05177 | −0.01771 ± 0.04990 | 0.08505 ± 0.04980 | −0.00519 ± 0.04990 | 0.12584 ± 0.04980 |
| −1 | 30,785 | 0.04999 ± 0.01360 | 0.05177 | −0.02172 ± 0.05029 | 0.09349 ± 0.04975 | −0.01081 ± 0.05029 | −0.12901 ± 0.04975 |
| 0 | 30,622 | 0.01471 ± 0.01364 | 0.01519 | 0.00176 ± 0.05007 | 0.08405 ± 0.05003 | −0.01286 ± 0.05007 | 0.00114 ± 0.05003 |

All 15 predictions fit. Both turning hands distinguish the two axis choices on each transverse component. The fair control leaves those subset comparisons unresolved. Its all-request interval just excludes zero. It still includes a measurement in the middle, so that last effect is expected. Turning the apparatus is unnecessary for a question to matter.

For a concrete remaining rival, at the announced $q$ project $Tv$ onto $q$ and apply $T$ to that projection. This single setting-dependent channel exactly reproduces the conditional final pages. The comparison rejects forgetting the question. It does not determine a unique underlying process, signal speed or elapsed time. The [phase comparison](PHASE.md) asks whether the same rotation could have occurred twice.

## Replay

Set KERNEL as in the [first experiment](RESULTS.md#replay). The rows store the two inputs, middle request axis, signed final direction and count. Align each ordered oblique pair to the canonical pair with the same inner product by a proper turn. Opposite intermediate requests give identical predictions. The checks verify that both reductions preserve all scores. The unused count covers aligned inputs. The digest covers complete unaligned Collider output lines.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals
d=model/candidate_laws/janus_normals
python -B -m "$m.settings" "$KERNEL" | diff "$d/settings.jsonl" -
python -B -m "$m.settings"
python -B -m pytest -q "$d"
~~~
