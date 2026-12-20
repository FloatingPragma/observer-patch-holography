# Unison Clasp

**One comparison drives a hand and a closing meter.** On two routes
the meters resolve opposite changes of the probe's kinetic reading.
They predict 16 ordinary detector thresholds on separate settlements.
A current-dependent gain applied to both readings fits them exactly.
The preparation supplies power. Its physical source remains open.

[Unison Latch](../unison_latch/README.md) moves the quantum correlation
to the strict transfer itself and reduces the memory requirement.

## 1 · A powered comparison

Keep [Knot](../unison_knot/README.md), including its joint sign at equal
extreme loads, and change how the two offers drive the comparison.
Let $m$ be the incoming central level in [Loom units](../unison_loom/ACTION.md),
$x$ the raw mean minus $m$, $d$ the raw half-difference, $r^2=x^2+d^2$.
The spare goes to the lower address when $d>0$. The recorded change
of its load is $f\in\{-1,0,1\}$. Before the outcome, power the ray
$(x,d)/r$ to radius $R$. After the transfer keep its direction.

$$
R^2=r^2+1+2|m|,\qquad
{R'}^2=R^2-2mf-f^2 .
$$

The initial link uses the powered entrance angle. On every comparison
the outgoing coordinates $(x',d')$ give the port turn $d'/\sqrt3$ and
the closing reading $m_{\rm close}+x'$. That reading affects the next
appointments. There is no independent closing draw. The loop force
and drift are unchanged. [Code](law.py) · [Finite proof](Radial.lean)

The reserve is least among additive reserves depending only on $m$
that cover both directions for every nonzero radius. The map preserves
the sign of $d$. At fixed $f$ the change of physical coordinates is
invertible and preserves plane area. The sign still has the fresh
symmetry of the [raw comparison](../../../paper/executable_observer_construction.tex#L423).
The fair settlement argument applies when appointments precede fresh
offers and each edge receives service. A numerical tie stops the run.
Deliberately driven routes test responses, outside the random-start
settlement claim. Powered detector errors can be correlated.

For ordinary offers, the reference coordinates have independent
variance-three normal laws. Conditional on either winning side, angle
and squared radius are independent and the latter has exponential
mean six. Translating it up by $b\ge0$ gives precisely the reference
conditioned on squared radius at least $b$. Its relative entropy to
that same reference is $b/6$ nats. Conditioning minimizes relative
entropy among distributions with the stipulated support, by the
relative entropy chain rule. The drop between inlet and outlet is
$(2mf+f^2)/6$, twice the signed kinetic price. Differential entropy
itself is unchanged. This local information identity assumes a fixed
incoming comparison and branch. Maximum randomness of overlapping
histories and stationarity of physical balls require further premises.

## 2a · What 6 and 13 read

[Plan](PLAN.md) · [Opening](setup.py) · [Reader](read.py) ·
[Forecast](forecast.json) · [Separate observations](score.json)

A single returns to 0 on a short or long circuit. Home 0 reads and
resets it. Its hand reaches 6 on active write two. The reference
from 12 reaches 13. The free clock turns once and twice respectively
since reset or preparation, with $\pi/(6\ln 3)$ per active write.
The delivered contact words exclude a joint sign on these intervals.

Use two doublet analysers with calibrated port weight $v$.
Their plus probabilities have common centre $1/4$ and offsets
$\sqrt{v(1-v)}(\cos a,\sin a)/2$. Both the free doublet clock phase
and the central electrical phase drop out. The measured brackets
select $a$ on the supplied branch $(0,\pi)$. Reversing the common
input cancels the closing baseline. Half the difference gives $x'$.
The probe reading is $(x'^2+3a^2)/12$. For nonzero input, an
independent check uses the ratio of close and opening differences
to predict the angle under the radial hypothesis. At zero common
input, the angle alone tests the price.

| Reference 13 less moving 6 | Short | Long |
| --- | ---: | ---: |
| Predicted impulse | +1/12 | −1/12 |
| Envelope of four raw brackets | 0.083310 to 0.083348 | −0.083355 to −0.083318 |
| Envelope after the stated 0.001 perturbations | 0.0745 to 0.0921 | −0.0932 to −0.0735 |

All eight control intervals include zero with recoil removed at 6.
The reference is active 13. Its control preparation rotates a different
amount before the reference contact. The 256 paired cos trials include
index zero, which reuses the pilot stream. Remove that unchanged pair
as planned. Over the other 255 independent draws after the opening,
6 reports 100 versus 88 plus signs. The difference is 0.04706 against
0.04504 predicted. At 13 both arms give the same 86 plus signs.
The ordinary analyser uses both
blocks. All 16 held-out brackets overlap the forecast. The scans
control detector uniforms across complete trials. One sign alone
does not measure its probability.

## 2b · What can supply gravity?

In the short preparation keep the incident squared radius 9.67 and
change its split. The load words, visits and charge work agree.
The ordinary probability at 6 changes from 0.73630 to 0.53358.
Increase the second weight from half by $t$ and decrease the first
by $t$. The binary entropy derivative at zero is 0.11219 nats per
unit $t$. Retaining the label from the opening contrast gives
0.11399. [Calculation](score.py)

For either of these proposed entropy readings and an area and volume
based solely on the fixed counts, the entire slope survives at every
area gain by [blind transfer](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L105).
This excludes those identifications. A sign entropy need not equal
the entropy of a physical ball. The [stationarity theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2359)
requires independent proper volume, area and saturation hypotheses,
as distinct from the local kinetic identity. See also
[Jacobson's equilibrium argument](https://arxiv.org/abs/1505.04753).

## Random openings and reproduction

On 32 random starts, two consent immediately. The remaining active
histories contain 4,170 comparisons in 139 writes. Compared with the
control, 11 starts change an appointment list on the common prefix
and four change final loads. Each arm agrees internally across
schedules and receivers. [All-contact calculation](natural.py) ·
[Results and sensitivity](natural.json)

Allowing ±0.001 on each close alone separates the active response
from zero on 670 of 675 transfers. The measured total debit is
27.045 model units. The full field changes by 34.535, outside the
close-only intervals on 132 writes. The reserve supplied across
these preparations is 688.328. The decoder reconstructs the closing
baseline from the raw entrances and transfers. It assumes the radial
map. The reserve, reset, readout and free field budget remain open.

[Acquisition](acquire.py) · [Calibration records](fit.npz) ·
[Receipts](fit.json.gz) · [Test records](test.npz) · [Receipts](test.json.gz)

From the repository root, with the Collider checkout alongside it,
run the following commands. The acquisition verifies existing archives
on the generating environment. The tests allow numerical rounding
when comparing derived values.

~~~sh
p=model.candidate_laws.unison_clasp
python -m "$p.acquire" ../large-defect-collider fit
python -m "$p.read"
python -m "$p.acquire" ../large-defect-collider test
python -m "$p.score"
python -m "$p.natural"
python -m pytest -q model/candidate_laws/unison_clasp
cd Lean && lake env lean ../model/candidate_laws/unison_clasp/Radial.lean
~~~
