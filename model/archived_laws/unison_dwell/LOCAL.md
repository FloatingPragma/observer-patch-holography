# Do home 0's hand and its first edge agree?

**2a and 2b · 18 December 2026.** [Action](action.py) allows a common
reserve of one half for a hand and one measured field displacement.
The value preferred by the early hand readings, 0.65, fails the later
directional displacement check. The hand has too few readings to resolve
the coefficient precisely. This comparison concerns two instruments.
It supplies no test of a freely falling body or physical area.

## Data and scope

[Local replay](local.py) uses all eight Action trials in the [plan](PLAN.md)
and the eight trials each of edge-only Dwell and the fixed reference.
[The report](local.json) gives both seals, hand events and per-run results.
Home 0 and the last home, 79 or 319, compare their active digests.
Within each trial the primary detector uses only home 0's three corner
rates, its hand and the two opening reports and closing report at its
first edge, slot 0 in the original face ordering. A supplied incidence
chart calibrates the signed row \(g\) on its two endpoints. The antipodal
control uses additional delivered reports.

The detector, all active writes, and separately the last \(T-\lfloor
T/2\rfloor\) writes were fixed before reading its scores. There is no
selection by rate, bit, transfer or outcome for the displacement test.
The hand reads only on its actual transfers. Its phase continues across
the scoring split. This is a follow-up on histories also used elsewhere.
The signed check and the joint grid analysis below are exploratory
extensions after looking at the full-window squared residual.

## Direct measurement without a hidden trajectory

Use the two active endpoint bits \(b\) from the preceding rates,
initially zero. For reserve \(a\), write \(d=1-ab,\ D=\mathrm{diag}(d)\).
Let \(Y=(\mathrm{lo}+\mathrm{hi})/2,\ Z=\mathrm{close}\), and \(r\)
be the two rate reports. With \(h=s=1/3\) test

\[
 q=Z-Y-hgDr,\quad
 V=2/s+(s/2)\|g\|^2+h^2\|gD\|^2/(2s),\qquad u=q/\sqrt V .
\]

By the [measurement sequence](../unison/candidate.py), the momentum after
the first kick appears in both the measured rate and the ensuing drift.
It cancels, including any recorded load impulse. The four remaining
terms are the closing error, minus the opening mean error, plus the
projected drift error, minus \(hgD\) times the rate error. Their variances
give \(V\). The opening difference that decides the load split is independent
of the mean error. Thus under the proposed drift \(u\) is standard normal
conditional on the past and the load path, which fixes the stop. Iterate
to obtain independent standardized residuals at the fixed edge. This
argument uses the stipulated independent Gaussian errors and the
unchanged noise per write. Conditioning on current or future rate
readings would generally invalidate it.

A supplementary check uses the direction of the active part of the rate.
The naive \(W=g\,\mathrm{diag}(b)r\) shares error with \(q\). Form

\[
 W_\perp=W+\frac{h\sum_j g_j^2d_j b_j}{2sV}q,\qquad
 z=\frac1{\sqrt n}\sum_{t=1}^n u_t\,\mathrm{sign}(W_{\perp,t}),
 \quad \mathrm{sign}(0)=1 .
\]

At fixed incoming drift momentum and past, the covariance of \(q,W\)
is \(-h\sum_j g_j^2 d_j b_j/(2s)\). Joint Gaussianity makes the corrected
direction independent of the residual. Hence \(z\) is standard normal
under that drift. These two tests use the same data. Their tails are
individual diagnostics. A zero tail in the JSON denotes numerical
underflow.

## Independent sign forecast and limits

For each actual home 0 hand sign \(s_j=\pm1\), the [X readout](../unison/versions.py)
gives probability
\((1+s_j\cos[(\pi/6)\sum_t (1-a\bar b_t)])/2\), summing since the
preceding reset and averaging the three face bits per write. Fit \(a\)
only on the early signs, on the grid 0, 0.05, …, 0.95. Carry that value
to later displacements and signs. The earlier [other-direction test](transfer.py)
uses rates to forecast signs on another level.

| Action, later 154 writes | Mean \(u^2\) | Two-sided chi-square tail | \(z\) | Brier loss, 14 signs |
|---|---:|---:|---:|---:|
| Declared half | 1.081 | 0.466 | 1.89 | 0.186 |
| Fixed | 1.461 | 0.000338 | −5.45 | 0.176 |
| Half, antipodal | 1.306 | 0.0128 | 1.46 | 0.181 |
| Early hand fit 0.65 | 1.200 | 0.091 | 4.18 | 0.250 |

The late fixed hand wins on Brier loss. On all 43 signs the half
prediction scores 0.116 versus 0.149 fixed. Across all 305 displacements
the half gives mean \(u^2=1.033\) versus 1.314 fixed. For the early
hand's point forecast the late directional tail is \(2.97\times10^{-5}\)
if that coefficient is taken as exact. The point forecast fails. Its tail
omits uncertainty in the early estimate.

For each grid candidate let \(L_a\) be its conditional likelihood for
the early signs given recorded rates and resets. Those signs have
independent readout noise and never feed back. For the true grid value
the ratio of the grid-mean likelihood to \(L_a\) has expectation at
most one. Markov's bound at 20 retains 0.35 through 0.95 for the 29
early Action signs. For the joint check use threshold 40, then require
the late directional two-sided tail at least 0.025. The union bound gives
at least 95% nominal coverage for a true common grid value on this
specified test. This calculation is per arm and exploratory.

| Arm | Later writes | Mean \(u^2\), fixed | Mean \(u^2\), half | Common grid values retained |
|---|---:|---:|---:|---|
| Action | 154 | 1.461 | 1.081 | 0.35, 0.40, 0.45, 0.50 |
| Edge-only Dwell | 220 | 0.950 | 22.630 | None |
| Fixed reference | 215 | 1.040 | 2.276 | 0, 0.05 |

The edge-only control varies the hand while leaving the drift unchanged.
The test detects that mismatch. The comparison cancels the kick, so it
cannot check a pin correction or the propagation operator. A local
controller that adjusts both instruments remains compatible with these
records. No unique metric or common proper time follows.

From the repository root with all three packet sets in one directory,
run the following. The first command prints the report.

~~~sh
python -m model.candidate_laws.unison_dwell.local /tmp/dwell-replay
python -m unittest model.candidate_laws.unison_dwell.test_local
~~~
