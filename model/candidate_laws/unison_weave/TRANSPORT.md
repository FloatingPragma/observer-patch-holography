# What reaches another home?

**1 · Transport and 2a · measured response.** In the [eight unlaunched
settlements](manifest.json), homes 0 and 79 or 319 compare records by
origin write. Earlier turns predict a sign at a different home. The sign
then predicts a later scalar rate away from the source. A separate test
rejects identifying each instantaneous turn with the link in the gauge
paper's noiseless field step.

[Reader](transport.py) · [Results](transport.json) · [Checks](test_transport.py).
Run from the repository root.

~~~sh
python -B -m model.candidate_laws.unison_weave.transport
python -B -m pytest -q model/candidate_laws/unison_weave/test_transport.py
~~~

## Before reset

Retain every active [carried path](hands.py) ending away from its last reset
or opening, with age at least two. A crossing requires a load change at both
ends. Every final recipient of a moving hand therefore reads and resets
it at the end of that write. All earlier writes on this path were quiet,
with three local turns each. Compare the received sign with three alternatives.
Drop just those earlier port turns or reverse their order, keeping the age
and all final appointments and swaps. The third alternative keeps hands
at their addresses and reconstructs the local age and turns there.

| Panel | Signs | Gain over dropping earlier turns | Over reversing them | Over staying home |
|---|---:|---:|---:|---:|
| L1 | 467 | 151.34 | 63.90 | 128.76 |
| L2 | 6,565 | 2,429.90 | 997.24 | 2,058.16 |
| L2 without L2-8303 | 2,777 | 1,009.27 | 349.93 | 894.05 |

These are conditional log likelihood differences in nats using actual
signs and the supplied coherent hand calibration. The route and read mask
use the loads and the signed contrasts. No sign values or rates enter
the probabilities. These are retrospective controls on the same records
as [the response tests](RESPONSES.md). The evidence supports memory
carried to another home within the last write. A carrier cannot make one
crossing now and another next write without intervening reset.

## After reset

Fix openings of the loads, ballots and all admitted contrasts
\(z=\sqrt s(\mathrm{lo}-\mathrm{hi})/2\). They determine the active length,
routes and read sites. Both outcomes reset to the same ray. Neither the sign
nor the scalar rate feeds the next turn. By induction each sign probability
depends only on the path since reset and each sign uses an independent draw.
Thus the signs factor conditionally. This uses the full contrasts. Omitting
their magnitudes can leave common causes for two hands.

In contrast the gaining home's sign marks the load impulse. Given the
contrasts and signs, the joint raw rate law depends on them only via the
signed transfers and length. The common positions cancel from the
contrasts and all scalar recoil and read noises remain independent of
the sign draws. Many pulse histories giving the same signed drives
therefore give exactly the same conditional rates.

Use the [Arc chart](../unison/round_screen/geometry.py), weighted difference
matrix G, \(K=G^\top G+m^2I\), \(h=s=1/3\). With zero mean opening, the
conditional rate response at lag l to edge kicks J is \(F_l(K)G^\top J\),

\[
 F_0=I,\qquad F_1=I-h^2K,\qquad F_{l+1}=(2I-h^2K)F_l-F_{l-1}.
\]

This follows by eliminating position between [successive rates](../unison/candidate.py).
Distance is corner graph distance to the nearer of the two source
corners. Split predictions into immediate, later within one hop, and
distant. The last part starts at least two writes later by polynomial
support. Fit the signed and ordinary transfer responses simultaneously
in each range, six coefficients in that order, to the raw rate column.
All other analog readings are marginalized. Neither observed rates nor
position averages enter the six predictors.

| Panel | Rates | Distant signed gain ± model SE | Distant ordinary gain ± model SE | Cost of dropping distant signed, refitting all others (nats) |
|---|---:|---:|---:|---:|
| L1 | 2,688 | 0.924 ± 0.106 | 0.029 ± 0.106 | 37.71 |
| L2 | 179,982 | 0.988 ± 0.021 | −0.012 ± 0.024 | 1,102.16 |
| L2 without L2-8303 | 28,674 | 0.975 ± 0.036 | −0.007 ± 0.041 | 368.83 |

The exact conditional Gaussian calculation whitens each mode from opening
variance 1.5, adding kick variance \(s\lambda/4\) per half, drift variance
\(s/2\) and read variance \(1/(2s)\). The [tests](test_transport.py)
compare the calculation with dense joint noise and individual impulses.
Errors presume that calibration and independent runs. Dropping a response
column tests a transfer function with the same noise. The surviving scalar
effect carries the classical mark through the supplied wave dynamics.
It cannot distinguish continuous internal directions at fixed mark.

## Can the instantaneous turns themselves be propagating links?

Try the direct identification even on contacts without exchange. Use
\(U_s=\exp(i z_s H_{p(s)})\) from lower to higher home, inverse on reversal.
For a fixed oriented face f let \(W_f\) be the ordered product and
\(C_{sf}\) the oriented incidence. The observable candidate
\(q_f=(\det_3 W_f)^5\) survives frame renaming by loop conjugacy and a
common fifth-root ambiguity on each link. It is calculated from contrasts
under this identification. There was no separate Wilson loop detector.

The [gauge paper](https://github.com/FloatingPragma/observer-patch-holography/blob/aa211021c45ffabd7c3a63a81e2bfc1b12d80810/paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L813-L882)
uses \(U'=U e^{hE}\), \(E'=E-h\nabla V(U')\) in
**eq:gauge-step** before **thm:first-order**. Taking block determinants
twice eliminates even an unknown initial electric reading,

\[
 q_f''=(q_f')^2\overline{q_f}\exp\left[
 -5h^2\sum_s C_{sf}\operatorname{tr}_3\nabla_s V(U')\right].
\]

The proposed direct links instead give
\(q_f''=\exp(5i\sum_s C_{sf}z_s'')\). Before a newly admitted write those
contrasts are fresh independent standard normals. On an m-edge face
the conditional mean is \(e^{-25m/2}\), so any predictable unit forecast
has conditional squared chord error at least \(2(1-e^{-25m/2})\) in
expectation. This statement conditions on admission, never on the
later stop or a selected crossing. No fixed deterministic potential can
give that noiseless recurrence for this decoder.

For a numerical check take the paper's Wilson choice
\(V=\sum_r(1-\Re\operatorname{tr} W_r/5)/A_r\),
\(A_r=\deg(r)/6\) and metric \(-\operatorname{tr}(XY)/5\).
Varying one link along \(i\,\mathrm{diag}(2,2,2,-3,-3)/5\) gives

\[
 \operatorname{tr}_3\nabla_s V =
 i\sum_r C_{sr}
 \frac{2\Im\operatorname{tr}_3 W_r-3\Im\operatorname{tr}_2 W_r}{5A_r}.
\]

The gradient uses the specified lift and was checked by finite differences.
At corner 0 with \(h=1/3\), the **1,159** overlapping triples have mean
squared chord error **2.03015** and minimum chord error **0.00216**.
The first triple of each run already misses by at least **0.216**.
The counts include every active write available for a triple.

This excludes the direct instantaneous link reading for that step.
A noisy or collective connection remains open. It needs an independently
calibrated electric reading, Gauss balance and a prediction of later
frame-invariant loops at fixed scalar drive. The [two carried pentagons](GAUGE.md)
alone do not provide those comparisons.
