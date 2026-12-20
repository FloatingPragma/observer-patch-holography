# What the repair and memory law must preserve

**Balance the two loads. Carry the phase of every comparison, even
when nothing moves. Keep two histories distinct whenever a later
observer can tell them apart.** That is the rule I would retain from
[Unison Latch](law.py). Its prediction for the next reading at 16
separates it from two simpler memories. Its connection to gravity is
a testable hypothesis. Spindle remains the reference.

## 1 · One concrete implementation

Here is the law used in the experiments, with each choice exposed.
The oriented screen and twelve ports are part of the construction.
After each opening the [priority rule](../unison_reply/law.py#L28)
uses the previous closes and signs to order the next local comparisons
before fresh offers. One active write gives the five-level hand its
[free turn](../unison_spindle/law.py#L13).

For ordered neighbours with loads $a,b$ and reported offers $l,h$ put

$$
 n=a+b,\qquad a'=\lfloor n/2\rfloor+(n\bmod 2)\,\mathbf1_{l>h},
 \qquad b'=n-a',\qquad f=a'-a .
$$

The fresh errors have the same continuous Gaussian law, so the odd
split is fair. No draw is needed to choose the two loads at even
total. The [fairness theorem](../../../paper/screen_microphysics_and_observer_synchronization.tex#L198)
constrains the load comparison. It leaves the response of the hand open.

On a seam with incoming central electric reading $m$ write
$x=(l+h)/2-m$, $d=(l-h)/2$, $r^2=x^2+d^2$.
[Use the same offer](../unison_clasp/law.py#L26) for the outgoing ray

$$
 (x',d')=(x,d)\sqrt{1+(1+2|m|-2mf-f^2)/r^2}.
$$

The outgoing ray sets the port angle $d'/\sqrt3$ and the residual
$x'$ in the close. Let $P$ be this port turn, $U$ the current link,
$X_U(v\otimes w)=U^\dagger w\otimes Uv$, and $\Pi$ the projection
onto the doublet. In each encounter apply

$$
 X_U^{|f|}(P\otimes P^\dagger)
 \left[I-2\,\mathbf1_{|a-b|=2}\,\Pi\otimes\Pi\right].
$$

The comparison acts even for $f=0$. The link receives the same $f$
through the [field step](../unison_loom/connection.py#L79).
Each changed home ending as a single measures at the close. Use
the recorded sharp analyser, condition the other hand on the result,
and reset the measured hand. Retain every unmeasured hand. Append
the words, settings, offers, closes, loop readings and actual signs.
Share immutable [previous versions](../unison/versions.py), with
consent and delivery as in the [executable law](law.py#L78). The
noise, power reserve, joint sign, link step, free turn and detection
protocol are specified choices. Nothing in this update computes
an area, a metric or an Einstein tensor.

## 2a · Which memory is indispensable?

The predictive minimum has a precise meaning. For a fixed set of
allowed future preparations and measurements, merge histories only
when every such continuation gives the same joint distribution of
future records. Any exact predictive memory must separate different
classes. With positive-probability outcomes the class updates by
conditioning and appending the new record. This describes a minimum
among deterministic summaries of histories for this family of
predictions. It neither bounds the number of classes nor fixes a
unique physical realization. It leaves the shared journal intact.

On opening 202612743 reverse the offers on 6–16 when both have load
one. The two [matched preparations](aperture/README.md) give identical
load words through settlement, identical earlier signs and identical
third-write offers and settings. At 16, on write three, the probability
of plus differs by **at least 0.35043**. The reconstructed idle port
turn followed by transport gives both readings. Erasing the turn or
resetting the hand misses both. Every predictor that merges these
pasts has worst-case absolute probability error at least **0.17521**.
One can instead store enough of the previous comparisons to reconstruct
the turn. These results do not single out the matrix implementation.

## 2b · Which additional requirement could force curvature?

A repair law has to supply the *same* boundary to three measurements.

1. Count the distinctions available to the exterior given each
   interior record. On [41 ordinary gates](stock/README.md) the
   ideal fair rule gives a saturated four-answer budget. On one
   gate [two outside homes](aperture/README.md) recover the same
   counts. Extending the reading by one later sign breaks this
   particular uniform count. A uniform choice among all distinct
   future journals would therefore give the wrong marginal on this
   controlled ensemble. It would also need access to future data.
2. Survey that boundary and its content with independent clocks,
   angles and ranges. At matched proper volume test whether the
   exterior capacity changes by $\eta\,\delta A$ with one calibration.
   A common whole-sphere radius misses the four-home contrast.
   [Two different interiors](crossing/INTERIOR.md) already fit one
   reciprocal crossing with that ruler. Their echoes disagree.
3. Check that the source weighing and geometric surveys refer to
   the same event. The [central comparison](crossing/CENTRE.md)
   eliminates the source amplitude from a curvature reading with
   two radii. Reserve the source, the third radius and another frame.
   If these identify the calibrated construction in the paper, use
   its Einstein theorem directly. Measuring the resulting weak pull
   separately is unnecessary on the domain of the complete proof.

The [premises catalogue](../REQUIREMENTS.md#gravity) specifies the
independent checks. The law is still a candidate because no single
delivered family here supplies all three measurements.
