# From a random turn to the next measured loop

**The first turn has an exact circle heat kernel. The same link
remembers a force after repair.** On 60 independent random starts
with a second write, the first opening predicted the direction of
the remaining change on 56, after removing the measured transfers.
Those transfers also improve the second loop forecast by 23.60
natural log units. This matters for a proposed string interpretation
because joining turns along a contour and advancing the physical
record test different operations.

[Initial plan](HEAT_PLAN.md) · [Full runs](random_runs.py) ·
[Deliveries](random.npz) · [Seals](random_receipts.json) ·
[Reader](heat.py) · [Results](heat.json) ·
[Repeat plan](DRIFT_PLAN.md) · [Repeat driver](validation_runs.py) ·
[Records](validation.npz) · [Seals](validation_receipts.json) ·
[Results](validation.json) · [Independent checks](test_heat.py)

## 1 · Two consecutive panels without conditioning

Run Relay from random initialization to complete consent on L0 with
the pinned Collider and the opposite legal order. Validate all twenty
receivers. Run both acquisitions again to check the archives.
Receiver 14 reads one copy of each measurement after consent.
Each origin counts $\pi/(6\ln3)$ per active write. No imposed turns,
holds, releases or source choices.

| Seeds | Settled | No write | At least one | At least two | Active writes | Seals |
|---|---:|---:|---:|---:|---:|---:|
| 202612220–315 | 96 | 17 | 79 | 67 | 390 | 1,920 |
| 202612316–411 | 96 | 7 | 89 | 60 | 341 | 1,920 |

All 192 commitments differ. Empty starts have no meters. Consent
after the first contacts determines whether a second write occurs.
This can select on the opening. The first close error cannot affect
that selection. Keep the first-turn averages over **all** first
writes. The second readings below condition on availability.

## 2a · A heat kernel with the measured angular operator

For each first turn let $z=(lo-hi)/(2\sqrt3)$ using the actual
opening meters. The instrument supplies independent standard normal
$z$ on the 30 edges. The two block determinants of the calibrated
[turn](../../unison_loom/law.py) are $e^{iz}$ and $e^{-iz}$.
The first character and all its harmonics obey
$\mathbb E[e^{inz}]=e^{-n^2/2}$ for integer $n$. Independent
disjoint path segments therefore compose by convolution at time
one half per edge with the circle Laplacian convention.

There is a stronger identity. Let $B$ be the signed ring incidence
with columns oriented consistently. Then for any integer vector $m$
of ring multiplicities,

$$
 \mathbb E\,e^{i z^\top Bm}=
 \exp[-m^\top Lm/2],\qquad L=B^\top B .
$$

The earlier [angular reconstruction](../exchange/DEPTH.md) measured
this same operator from controlled **later** trace responses, up to
the column orientation. The reader checks its integer form against
every new active diagram. The null vector says a uniform multiplicity
makes the whole closed boundary disappear. Adjacent rings share
one edge with opposite signs. Joining them gives eight surviving
factors. Subtracting them leaves a doubled edge and squared length
twelve. Treating these two faces as independent would give ten
in either case.

| Cosine moment | Exact | Initial mean ± SE | Repeat mean ± SE |
|---|---:|---:|---:|
| One turn | 0.60653 | 0.60388 ± 0.00881 | 0.60290 ± 0.00849 |
| Second harmonic | 0.13534 | 0.13459 ± 0.01394 | 0.12205 ± 0.01328 |
| Pentagon | 0.08208 | 0.03357 ± 0.02156 | 0.08694 ± 0.02151 |
| Joined | 0.01832 | 0.01228 ± 0.01539 | 0.04077 ± 0.01181 |
| Subtracted | 0.00248 | −0.00250 ± 0.01709 | 0.00864 ± 0.01327 |

Average within each sphere first. The scatter includes a low initial
pentagon and a high repeat join. These small panels have limited
power for the difference between $e^{-4}$ and $e^{-5}$. The exact
identity is an implication of declared Gaussian turns and checked
incidence. It does not measure a physical area or an edge temperature.

## Is the next write just another heat step?

The first electric close $y$ has the central mean $f+F$ and
independent variance three. Here $f$ is the measured signed gain
from the contact words, and $F$ is the predicted projected loop force
from the first two opening meters per edge. The triplet determinant
turns through $(f+F)/3$ on the drift. Thus a noisy estimate of the
cosine of the true increment is $e^{1/6}\cos(y/3)$. Its mean was
$0.98734\pm0.00529$ then $0.97898\pm0.00711$. The estimates of the
next single-link cosine, using $z+y/3$ with the same correction,
were $0.60356\pm0.01515$ and $0.59364\pm0.01532$. Marginal similarity
can conceal a different conditional law.

After inspecting the first panel, fix this comparison before the repeat.
Compute $F$ from the opening via the [independent trace decoder](../../unison_loom/reader.py)
without reading the electric closes or the stored gauge variables.
Take one sign per history,

$$
 \operatorname{sign}\sum_e F_e\sin((y_e-f_e)/3).
$$

A centred heat increment independent of the opening, after subtracting
the recorded gain, has conditional reversal symmetry. The same holds
for its convolution with independent symmetric meter noise. The
statistic is odd, so a nonzero sign is fair under this null, even
allowing a different diffusion time at each start.

| Predictor and outcome | Initial positive | Repeat positive |
|---|---:|---:|
| Full force against gain-subtracted change | 64/67 | 56/60 |
| Negative oriented sine of the determinant loops alone | 56/67 | 42/60 |
| Full force, gains left in the close | 60/67 | 53/60 |
| Gain against force-subtracted change | 62/67 | 58/60 |
| Zero predictor | no decisions | no decisions |

The primary one-sided repeat tail is $4.54\times10^{-13}$.
This excludes centred conditional increments on the specified
measurement. A diffusion with drift, a different variable or a
different preparation is a separate question. The sign alone
does not select a unique interaction.

## Predict the other instrument

On write one reconstruct the first turns from the measured contrasts
and predict the four noisy ring trace channels. To predict the next
trace channels, take the first gain and the derivative of the oriented
loops, then drift once. The independent reader uses prefix and suffix
products and a Taylor exponential. No fitted coefficients and no
hidden links enter. The supplied port projectors, trace precision,
gauge calibration and the actual interaction formula enter explicitly.

For each rival sum its squared meter error minus that of the forecast,
divided by six. The new-turn rival uses the second recorded opening
difference. Frozen links, omitted gain and omitted loop force make
the other comparisons. No second trace enters any forecast.

| Log likelihood advantage | Initial | Repeat |
|---|---:|---:|
| First traces over identity | 957.24 | 1,044.18 |
| Second over fresh turns | 640.07 | 598.65 |
| Second over keeping first links | 132.34 | 131.46 |
| Second over omitting the measured gain | 42.41 | 23.60 |
| Second over omitting the loop force | 127.35 | 130.85 |

The post-score test independently checks the transfer from the other
endpoint, reconstructs the projected force using trace meters with
their generator errors removed and checks the change by reversing
the central phase on the second traces. The generator audit supplies
no results to the scoring functions. A [separate raw-meter test](SCALAR.md)
dispenses with turn reconstruction and keeps all the measurement noise.

## 2b · Which part of the OPH string route does this address?

The [heat-kernel sector theorem](../../../../paper/tex_fragments/PARTICLE_TECHNICAL_SUPPLEMENT_PORT.tex#L376)
assumes a quadratic Casimir generator and a one-sided sector trace.
A Fourier coefficient of an opening angle is different from the
probability of a measured electric representation. This experiment
establishes only the circle transform of the opening and how disjoint
turns compose. A single port creates a rotation on a chosen ray in
each block. It does not sample a central heat kernel of the full group.

The [OPH worldsheet argument](../../../../paper/tex_fragments/DERIVATION_TECHNICAL_SUPPLEMENT_PORT.tex#L445)
then requires the appropriate sector weights, collar sewing and a
distinct controlled large-rank sequence for the
[Gross–Taylor expansion](https://arxiv.org/abs/hep-th/9301068).
Neither the number of ports nor the number of homes is this rank.
Independent face weights on this opening would miss the shared turn.
A fair next test would identify measured sector projectors, verify the
multiplicities on both sides of one cut and predict a second sewn
cut with its shared link integrated exactly once. This leaves the
critical dimension and a model of matter open.
