# Which records predict the next central charge?

**2a · A field measurement on fresh copies.** The holder at 1557804352
can predict a later local mean charge after one extra bit is written
and left unread. Each input shot needs at most two signed electric
readings. In ten comparisons the predicted and directly calculated
means agree to $10^{-11}$ e. This is a numerical comparison of two
routes through the same v5 law. The original archive contains no such
trial series.

**2b · Where the observers agree.** We use the [seven-receiver
reconstruction](README.md) for the ten named origins in the
[contact ruler](RULER.md). The source is Level 202 v5 job
`20261216-v5-r13952-02`, shot zero, manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Retain names and contact orientations even when positions project
together. Use local continuing comparison counts for the release.
The opening versions only locate the comparisons.

[Preparation and release](../row_14/README.md) · [New experiment](field.py) ·
[Paired observations and outcomes](field.json) · [Tests](test_field.py)

## From field readings to shells

Use the two supplied stationary preparations N and P on the isolated
nine with one parked companion. The eight exchanges keep the same
four-layer schedule. At count two take rightward electric readings
$E_i$ in thirds after each holder $i$. Fresh copies suffice. For each
contact radius $r=0,1,2,3,4$, the total charge in the ball in units
of e is

$$
Q(r)=(\langle E_{4+r}\rangle-\langle E_{3-r}\rangle)/3 .
$$

Use the calibrated left exterior $E_{-1}=0$. Keep the parked cut $E_8$.
Successive differences reproduce all ten [reported shell means](README.md#a-radial-prediction-that-survives-the-four-ambiguities)
within two billionths of e. [Finite proof](Radius.lean) `shellFlux`
uses the local balance rule. This is a check of a common calibration.
The local balance already relates both detectors.

## From pairs to an intervention

On the ordinary release at count two, compare cuts 3 and 4, or 3 and 5.
For cuts 4 and 5 ask only about the two coincidences (0,1) and (1,2).
The [pair proof](PAIRS.md) recovers the 26 probabilities for
$(L,M,R)=(E_3,E_4,E_5)$ on each arm. No colour, phase or charge label
enters this decoder.

On separate copies write the answer to $E_4<t$ at release without
selecting an outcome. This link waits until count three. At that
contact its exchanged value is $M'=L+R-M$. If the two values give
different answers, the two orders no longer interfere. With
$g=\pi/4$, $w=\sqrt{g^2+[(M^2-M'^2)/216]^2}$, the
[v5 transfer](../../SPEC.md#release-and-detection) changes the
contribution to the central mean by
$(M'-M)(g\sin(w)/w)^2/3$. Weight this change by the decoded
probability and add it to the ordinary mean of $(M-L)/3$.
For orders giving the same answer use zero change. This uses
[ordinary three-cut invariance](../row_14/README.md#a-held-prediction-from-one-earlier-histogram)
on these preparations. We also check it by a second pair read.

At count three the held copies report the local charge directly. Each
row below gives all distinct nonconstant ordered thresholds on the
arm. The baseline and means are in e. In each case both computations
give the displayed value.

| Arm | No extra bit | Thresholds in thirds | Means in threshold order |
|---|---:|---|---|
| N | +.008564 | −3, 0, 1, 4, 5 | −.019563, −.085469, −.033685, +.044389, +.011205 |
| P | +.152114 | 0, 1, 3, 4, 5 | +.148971, +.173680, +.177220, +.169317, +.152549 |

## What changes without the extra bit?

Between counts two and three, every single-cut distribution is fixed.
**Eight of the 36 pair distributions change** on both arms. At cuts
2 and 4 the total variation distance is .021347522 on N and .006794249
on P. Thus stationarity of the central triple cannot be extended to all
joint observations. The [four-stop clock](CLOCK.md) tests this distinction.

The receipt gives pair probabilities as decimals. Means, shell charges
and total variation distances use billionths. The checks cover numerical
roundoff on the declared preparation. A finite experiment needs its own
sampling bounds. The controlled bit, isolating the guide, preparing the
coherent lines and matching the clocks are supplied. No mass, gravity
or absolute time follows from the electric comparison.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.world
python -B -m "$p.field"
python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$p.test_field" "$p.test_pairs"
~~~
