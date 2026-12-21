# Read the clock without knowing the journey

**The receiver can separate the three tick probabilities from
the effect of previous turns.** On two trips that repay everything,
observer 0's next answer depends on their order. The recovered ground
rate is .587870 in either order. On two six-move arrivals at 1, the
ground rates differ. Neither the price nor the path enters the decoder.

[Calculation](clock.py) · [36 checks and two anonymous examples](clock.json)
· [Different efficiencies on ready and wait](EFFICIENCY.md)
· [Preparation, contact matching and delivery](README.md).
Run from the repository root

~~~sh
python -B -m model.candidate_laws.duet.openwave.five_receivers.clock
~~~

These are calculated joint probabilities on the complete Duet L0
sphere. They test a measurable consequence of the declared instrument.
The selected histories are too rare for these numerical tolerances
to represent counting accuracy.

## 1 and 2a · Insert a refusal

Repeat the [six analyses](README.md) on a fixed moving history.
Use the same 24 launch settings and the same sign in three panels.

* **Baseline.** Begin analysis immediately upon arrival.
* **Ready.** Insert one extra load question on the external edge
  before the analysis. The external partner waits and the holder
  answers ready. Only the holder records a tick on this contact.
* **Wait.** Insert the identical question, with both waiting.

Use the setting of the eventual strict comparison for the extra
question. No load, edge, price or port turn changes on a refusal.
The partner stays on the same upper ray. In each panel record the
joint phase contrasts including the free proposal probabilities and
all prefix selections. In particular, do not divide by how often
each individual launch reaches the last question. The two inserted
panels use a common denominator. This is a comparison over repeated
openings, with the same continuation and phase convention throughout.

The receipt's `challenge` arrays give the real and imaginary parts
of these three $6\times6$ tables in the stated order, divided by
one common norm for readability. They can be passed directly to
`read`. The implementation checks one input and analysis per
inserted panel against the sequential comparator through settlement.

## Removing the history and the offer bias

Let $Z,Y,N$ be the three tables. For each fixed history the common
incoming response $X$ includes the launch axes and all preceding
filters and turns. The common outgoing analysis $L$ includes its
own unknown axes and the baseline row probabilities. With $F_R,F_W$
the ready and wait filters on the six cross components,

$$
Z=LX,\qquad Y=HLF_R X,\qquad N=HLF_W X .
$$

The positive diagonal $H$ includes the partner's wait probability
and the extra chance of getting the specified question. That chance
varies with the detector row because its pending homes differ.
Ignoring it would bias the inverse. Write $A=YZ^{-1}$ and $B=NZ^{-1}$.
The two filters act on the same split into two and four dimensions.
Each has two distinct values, so $F_R=t F_W+cI$ for some scalars.
Consequently $A-tB=cH$ is diagonal.

Obtain $t$ by the shared ratio of the off-diagonal entries, using
their least-squares projection. Require a nonzero off-diagonal
response and invertible tables. Divide $A$ and $B$ on the left by
$A-tB$. The results are similar to $F_R/c$ and $F_W/c$. Check both
multiplicities, equality of the two rank-four projectors and
idempotence. The program conditions the solve by dividing each
row in **all three panels** by the norm of its baseline row.
No knowledge of the offer lottery is required in this inversion.

## Three rates and two phase checks

Denote the corrected ready eigenvalues by $y_0,y_1$, and the
wait eigenvalues by $n_0,n_1$, in order of multiplicity two then
four. Define $z=y_1/y_0$, $w=n_1/n_0$ and $u=y_0/n_0$. On the
two-dimensional part the lower score is zero and on the
four-dimensional part it is one. Both compare to the same upper
score. For ready probabilities $p_0,p_1,p_D$, the two filter
magnitudes obey

$$
|z|^2=p_1/p_0,\qquad w^2=(1-p_1)/(1-p_0),\qquad
|u|^2=p_0p_D/[(1-p_0)(1-p_D)] .
$$

Thus $p_0=(1-w^2)/(|z|^2-w^2)$, $p_1=p_0|z|^2$ and
$p_D/(1-p_D)=|u|^2(1-p_0)/p_0$. The probabilities require neither
a known price nor an assumed exponential dependence on that price.
They use the complementary ready and wait filters, the common
upper ray and the identified multiplicities.

| Arrival from the same opening | $p_0$ | $p_1$ | $p_D$ | Inferred price |
| --- | ---: | ---: | ---: | ---: |
| Either order of the two refunded trips at 0 | .587870 | .625784 | .692378 | 8.5 |
| 0–1–2–3–4–0–1 | .754840 | .803523 | .889031 | 4.5 |
| 0–4–3–2–1–2–1 | .666144 | .709106 | .784567 | 6.5 |
| Nine-move challenge at 2 | .645649 | .687289 | .760429 | 7 |

With a unit lower gap, exponential readiness and the specified zero
of price, infer $b=\log(p_1/p_0)$ and $Q=-\log(p_0)/b$.
An independent readout of the relative advance per ready mark
is $-\arg z$. The same response supports two checks,

$$
-\arg z=b=.0625,\qquad
\frac{\arg u}{-\arg z}=\frac{\log(p_D/p_0)}{b}=2.618034\ldots
$$

Use the principal angles on this instrument. Other windings require
a separate unwrapping convention. The equality checks the amplitude
and phase parts of one local rule. An additional .01 radian lag on
score one in the ready panel changes the first comparison by .01
while preserving both ranks and the price readings.

**Detector controls.** An invertible change of input columns common
to the three panels and a common row gain on the two inserted panels
leave the decoded values unchanged. A quarter-turn on one detector
row after ready alone fails the consistency check. A common .01
radian phase offset on **all** ready rows passes the projector tests
but biases the upper phase gap by .16, leaving the upper rate gap
unchanged. A shift in the process and an identical readout offset
cannot be separated by this test alone.

## 2b · A local calibration

On these two histories at 0 the raw vacancy probabilities for a
score-one and upper launch are .663209 and .664679. Previous port
turns change the weighting of the three rates. The inverse separates
that change from a change of price. It requires stable analyses,
the same resolved history across panels and a shared convention
for the quadratures. Arbitrary mixtures of routes or an apparatus
that changes with the answer need their own test.

The recovered rate is per question of the named holder. Converting
between separated proper clocks, measuring range and identifying
a gravitational source all require additional comparisons. No
inertial mass or absolute unit of action is fixed here.
