# Can receiver 0 predict the field pattern on one ordinary sphere?

**Yes for a conditional surface prediction.** On one new random
L2 Thread settlement, the signed transfers and the two first offers
on each edge predict a pattern in the loop readings. A rival with
the direct electrical response, a free offset and amplitude at
every detector and any one shared waveform misses that pattern.
A [separate test](README.md) shows how a change in the order of
two offers can preserve later contact lists.

[Plan](WAVE_PLAN.md) · [Opening](wave/manifest.json) ·
[Forecast](wave/forecast.json) · [Loop measurements](wave/answers.npy)
· [Scores](wave/results.json) · [Independent audit](wave_audit.json)
· [Reproduction](REPLAY.md)
· [Replication with other electrical calibrations](FRAME.md)

## 1 · 2b · Which history?

L2-1602001 uses the ordinary initialization, with no conditioned
signs, swaps or injected fields. All 320 homes ran through consent
in 33 active writes. Home 0 sealed at 57. The [runner](wave_run.py)
uses the pinned Collider and checks an opposite legal service order.
The copies delivered to 0 and 319 agree. They count once.

Each origin advances $\pi/(6\log3)$ on the reference clock per
active write. We compare reports by origin write number. The
receiver checks those histories at seal. No simultaneous cosmic
time or light propagation rule enters the comparison.

## 2a · A prediction with the answers withheld

On writes 1 through 11 each of 162 corners gives two complex loop
readings. Use their four real components, 648 rows with 11 columns.
The [first export](wave/first.npz) contains the opening offers at
1, ordered partner lists and closing meters. The [journal](wave/contacts.json)
gives transfers. The wave predictor uses only the first offer
differences, recorded geometry and transfers. The closing meters
enter a separate intervention screen. The forecasts and screen
were committed before the answers were scored.

* **Surface prediction.** Convert the first offer differences to
  measured link turns in the supplied port basis. Compute the
  ordered trace around each corner before the transfer on each
  write. Carry the accumulated signed transfers and the force
  from adjacent loops to the next turn. [Prediction code](read.py)
  uses a separate implementation of the link update. This is
  the finite interaction being tested. The detector law, port
  geometry and coefficients are supplied.
* **Rival.** Start with identical first turns. Retain the direct
  electrical rotation from every measured transfer. Omit the
  loop force and let the remaining real signal in row i be
  $b_i+a_i f(t)$. All offsets, all signed amplitudes and all
  eleven values of the common function are free.

These are two conditional accounts of a single history. We take
the subsequent transfers as given. This test does not predict
the future charge path from the initial record alone.

### Test in sixteen coordinates

Subtract the rival's fixed electrical prediction from the readings
and remove each row mean. Divide by $\sqrt3$, the instrument
standard deviation per real channel. Do the same to the surface
prediction. Use the leading four left and four right singular
vectors of the latter as the [fixed projection](wave_predict.py).
Its right vectors are orthogonal to the constant time direction.
The surface model predicts a diagonal matrix. The measured
singular values of the projected data are shown as a check.

| Direction in decreasing order | Surface prediction | Measured |
| --- | ---: | ---: |
| 1 | 32.47 | 33.22 |
| 2 | 24.85 | 24.40 |
| 3 | 16.96 | 16.16 |
| 4 | 11.57 | 11.64 |

[The actual test](wave_score.py) checks the whole matrix,
including the off-diagonal entries. Its squared error is
**11.205** on 16 degrees of freedom, upper tail 0.797.
The best possible rank-one residual is **992.081**, far above
the prespecified 1% upper threshold of 26.217.

For this inference the noise in the four real loop coordinates
is independent Gaussian with variance 3 before scaling. The
program samples it after the turn. Neither the later priority,
the contact history nor consent depends on those errors.
Conditional on the inputs the projected noise has 16 independent
unit normal coordinates. Any fixed rank-one signal has three
orthogonal right null directions. Restrict the matrix to those
directions. Its squared norm has a chi-square law with 12 degrees
of freedom. The sum of squares of the smallest three singular
values minimizes over those restrictions. This gives an upper
bound on the rival's tail even though its waveform is unknown.

The [independent calculation](wave_audit.py) uses the opposite
ends' words, a closed expression for the direct rotation, Helmert
time contrasts and eigenvectors of a Gram matrix. It checks both
deliveries. Under the stated error model the distance of the
projected mean from rank one is at least **26.37** in scaled
units at 99% coverage. Model tails refer to ideal detector errors.
They do not measure frequencies of pseudorandom seeds.

## Could a common complex wave be rotated differently at each corner?

**A retrospective check on the same record.** Undo the cumulative
central rotation from the measured transfers before centring.
If $g_s$ is the signed edge gain on write s, each corner's
oriented sum of $\sum_{s<t}(t-s)g_s$ gives a number J. The
two phases are $J/9$ and $-J/6$. The [reader](phase_wave.py)
verifies that the inverse rotations make the direct electrical
prediction constant. This transformation preserves isotropic
quadrature noise under the same conditional assumptions.

Allow an arbitrary complex offset and complex amplitude for
each trace and one common complex time function before that
rotation. After centring the real matrix has rank at most two.
Rebuild the four directions on each side from the derotated
surface prediction. [The squared residual](wave/derotated.json)
after the best rank-two fit is **479.96**. The same null-space
bound now uses 8 degrees of freedom. The surface error is
11.24 on 16. This follow-up reuses the readings and is exploratory.

## Limits

The additional search for a matched reversal preserving every
appointment to 11 found **zero** eligible changes among the first
100 attempts. We kept the empty selection and did no intervention
on this start. There is no sign-specific result here.

Different waveform delays, more modes, other local dynamics and
rivals with different noise or feedback assumptions remain open.
A finite surface interaction explains this comparison. It supplies
no independent evidence of a third spatial direction, a quantum
continuum limit, gravity or particle species.
