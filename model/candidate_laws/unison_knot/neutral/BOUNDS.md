# How much rotation do the records require?

The [two-detector comparison](README.md) constrains a coherent
rotation even if the two port generators are left unspecified.
Converting it to energy requires a time step and an energy metric.
Neither comes from these signs.

## What the two-port hypothesis adds

With the calibrated ports, the [link kinetic cost](../../unison_loom/ACTION.md)
is $K=\operatorname{tr}(G^2)/10=0.24\eta^2$ for crossed p and q.
For matched ports it is zero on this link. This is the incoming
cost at 2–3 before the second transfer. It is distinct from the
source work of that transfer. The model predicts 0.0096 and
0.0384 at the two crossed strengths.

The [inversion](read.py) at 3 gives the following envelopes over
the choices of order and polarity. The first two columns use
controlled detector draws. The last column uses both sites after
checking the predictions at 9. It drops the two-port form of G.

| Magnitude of z | Inferred K | With 0.001 per probability | Lower bound with 0.001, broader class |
|---|---:|---:|---:|
| $\pi/6$ | [0.0095986, 0.0096017] | [0.0088280, 0.0104050] | 0.00466 |
| $\pi/2$ | [0.0383976, 0.0384039] | [0.0368104, 0.0400265] | 0.02055 |

The narrower intervals assume the calibrated direction of the
generator. To see why this matters, multiply U on the left by
a special unitary Z acting only on the triplet and fixing T.
Then $ZUD=UD$ and $(ZU)^\dagger T=U^\dagger T$. The two marginal
probabilities stay fixed. A [test](test_neutral.py) turns two
orthogonal triplet axes by opposite angles of 0.1 radian.
The principal logarithm gives a different K. This alternative
concerns the two readings alone. Other instruments can test it.

## A bound without a port fit

Assume the same incoming rays within a pair, half weight in each
block, a matched identity crossing, a common subsequent unitary at
9 and a crossed rotation $e^{iG/3}$ acting reciprocally. Let G be
any block diagonal Hermitian generator. Use the same projectors.
The phase scale, trace cost and attribution of the difference
to this crossing remain assumptions. There is no bound of this
kind if the preparation or readout is allowed to change arbitrarily.

For one block let $P(t)=|\langle r,e^{itG}x\rangle|^2/2$ and
$\sigma$ be the standard deviation of its generator in the unit
input x. Absorb the common return unitary into r. Differentiating
the expectation of the ray projector and applying Cauchy–Schwarz to
the centered projector and centered generator gives

$$
|P'|\le \sigma \sqrt{2P(1-2P)}\le \sigma/2 .
$$

The variance is constant during this rotation. Over the step 1/3
the absolute shift in $\arcsin\sqrt{2P}$ is at most $\sigma/3$,
including the endpoints by continuity. Write $\delta_i$ for the gap
between the two intervals of that angle at site i. The gap vanishes
when they overlap. In a basis beginning with x, the off-diagonal
entries of the first row and column contribute $2\sigma^2$ to the
trace of the squared generator. The two sites use different blocks.
Adding gives

$$
K\ge \frac95(\delta_3^2+\delta_9^2)
\quad\text{and}\quad
K\ge \frac{36}5[(\Delta P_3)^2+(\Delta P_9)^2].
$$

The [Lean lemmas](../Work.lean) check the second implication given
the two speed inequalities and trace bounds, and its averaging step.
The differential argument, apparatus assumptions, numerical brackets
and probability model are separate.

## What survives without controlled thresholds?

These [additional calculations](bounds.py) are retrospective.
Each uses a separate one-sided 95% construction under the indicated
sampling model. They reuse data and do not constitute independent
replications. The reported K is averaged over the four full-drive
crossed settings. There is no assumption that the four costs coincide.

* **Independent detector draws at 3 alone.** The two groups of
  640 give a difference of 0.1125. Hoeffding's inequality for
  independent bounded draws subtracts $\sqrt{\log(20)/640}$,
  leaving 0.04408. Relative to the common baseline probability
  1/4, the mean oriented shift is half that difference. Squaring
  after averaging gives a lower bound of **0.00349** on mean K.
* **Both detectors with paired draws.** At each site count changes
  in the predicted direction and against it. These counts were
  (68, 0) and (45, 0) in 1,280 pairs. The pairs are independent.
  Within a pair the two arms share draws. For each of the four
  counts invert the one-sided bound $\exp[-nD(f\Vert p)]$ at
  0.05/4, where f is observed frequency, p mean probability and
  D binary relative entropy. The bound follows by multiplying the
  Bernoulli moment generating functions and using concavity of
  $\log(1-p+p e^t)$ in p. This allows distinct probabilities.
  Subtracting the upper bounds on changes in the opposite direction
  gives lower contrasts 0.03315 and 0.01856. Squaring after averaging
  gives **0.01039** on mean K.

[Computed bounds](bounds.json) · [Raw counts and controlled brackets](read.json)

## Where the gravity implication stops

This comparison weighs a rotation in the specified model units.
The [source budget](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)
requires a supported source, a calibrated clock flux, the pressure
and boundary relation, and control of uncovered energy and residuals.
The charges and two travelling hands here do not provide those data.
A second observer's electrical response by itself cannot separate
a change of proper duration from transport. A common phase on each
block is invisible to these particular rays.
