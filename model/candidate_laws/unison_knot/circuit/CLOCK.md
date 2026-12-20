# Two hands separate clock advance from electrical phase

**Home 6 can infer the sign of electric work from its returning
hand on a calibrated branch.** Its free turn stays the same on
both routes. A second hand at 13 registers twice the advance.
We checked the predictions on 676 further complete settlements,
including 640 with independent draws after the first active read.

[Plan](CLOCK_PLAN.md) · [Run](clocks.py) · [Deliveries](clock.npz) ·
[Seals](clock_receipts.json) · [Decoder](clock_read.py) ·
[Frozen forecast](clock_read.json) · [Tests](test_clocks.py)

## 1 · Whose hands?

Use the [last exit](DETOUR.md#a-withheld-reading-at-6) on two
controlled L0 openings, 202612657. Home 0 reads and resets a
hand after write one. On its first appointment of write two
it gives the hand to 6, which reads it at the close. The first
transfer level f on 0–6 was zero on the short route and one on the
long route. Both return gains are −1.

Home 12 had a single throughout the first write. Its hand goes to
13 in the first appointment of write two. That seam had zero first
transfer. Both travellers avoid the joint sign over their respective
intervals. We followed reciprocal contacts and checked the same
offers, meters, words and appointments in each repeat of a given
route. Every run reached consent, reproduced under opposite service
and delivered the same active history to all twenty receivers.

## 2a · Read two angles

The [clock](../../unison_spindle/law.py) splits the triplet input
as $\alpha n+\beta b$ along its axis n and perpendicular direction
b, with positive coefficients. Let d be the first doublet coordinate.
Up to an overall phase the effective hand is

$$
(\alpha n+\beta e^{-i\theta} b+e^{-i\phi}d)/\sqrt2.
$$

Use $(n+v)/\sqrt2$ and $(n-iv)/\sqrt2$ as plus rays for v = b
and d. With r equal to $\beta$ and 1 respectively, the pair of
probabilities is

$$
(P_c,P_s)=\frac{\alpha^2+r^2}{4}(1,1)
           +\frac{\alpha r}{2}(\cos x,\sin x).
$$

Invert the two pairs for $x=\theta,\phi$. The reader checks their
radii before bounding the angles. It receives only four probability
intervals per hand. Port geometry, preparation, the full turns and
a phase branch are calibrated. No transfer, route, work meter,
seed or simulator field enters this inversion. The 144 settlements
use 18 controlled bisections per route and setting. Their precision
requires repeated preparations and control of the detector draws.

The inferred advance is $6\theta/\pi$ in units of
$\pi/(6\ln3)$ on the origin clock. With doublet frequency ratio
$R=(3+\sqrt5)/2$, the [link action](../../unison_loom/ACTION.md)
gives $\phi=R\theta+5f/18$. The common electrical phase cancels
between the two triplet directions. Thus $18(\phi-R\theta)/5$
gives f. Only then do we compare with the recorded transfers.

| Receiver and route | Advance in active turns | Inferred f | With 0.001 per probability, f |
|---|---:|---:|---:|
| 6 short | [0.99998, 1.00003] | [−0.00017, 0.00012] | [−0.0741, 0.0737] |
| 6 long | [0.99998, 1.00003] | [0.99983, 1.00011] | [0.9274, 1.0724] |
| 13 either | [1.99997, 2.00002] | [−0.00012, 0.00018] | [−0.0756, 0.0758] |

For return gain −1 the source-first work at 0–6 is $1/12-f/6$.
Even at the larger allowance its inferred range is [0.07105, 0.09568]
on short and [−0.09540, −0.07124] on long. Both overlap the
independent [meter intervals](return_read.json). Converting
phase to work requires the chosen action. The payer remains open.

## 2b · Ordinary detector readings after freezing the forecast

[Plan](NATIVE_PLAN.md) · [Native run](native.py) ·
[Deliveries](native.npz) · [Seals](native_receipts.json) ·
[Reader](native_read.py) · [Counts](native_read.json)

Site 6 uses $(e_0+d)/\sqrt2$ and site 13 uses $(e_0+id)/\sqrt2$.
Their squared overlaps with the inferred hand predict both signs.
The earlier return test had already measured the ordinary rate at
6. We froze both forecasts before measuring the ordinary rate at
13 on this exit. Every active and terminal analyser in this panel
is the native one. The preparations retain the controlled first
read, ballot and meter errors. Independent streams supply detector
draws after the first read in the 640 frequency trials.

| Observer | Forecast short | Recorded short | Forecast long | Recorded long |
|---|---:|---:|---:|---:|
| 6 | 0.75360 | 237/320 | 0.63187 | 201/320 |
| 13 | 0.03714 | 17/320 | 0.03714 | 15/320 |

All frequencies fall within three binomial standard errors.
At 13 the two counts exceed the expected 11.9 by 1.51 and 0.92
standard errors. At 6 the independent drop is **0.11250 ± 0.03653**,
just above three sample standard errors. The 36 separate controlled
settlements put all four brackets inside the frozen ranges.

## What the clocks leave open

One mixed phase alone would allow a longer free turn to explain
the long route. The triplet readings exclude that explanation
on the calibrated branch. The difference of free advances at 6
lies within ±0.000045 turns, or ±0.02338 with the 0.001 allowance.

The branch matters. The [winding test](test_clocks.py) gives
a counterexample if one ignores the recorded reset and number of
writes. At long 6 a hypothetical free angle $\pi/6+2\pi(316405)$
with f = 0 fits all four raw quadrature brackets and the ordinary
sign bracket. With the 0.001 allowance, 191 extra cycles suffice.
Neither is a legal one-write free turn on this law.

The hand at 13 checks counted turns on another path. Neither hand
supplies an independent proper-time standard. Electrical transport
already predicts the rate change at 6. Gravity would need a further
clock or range comparison after accounting for this effect, with
an independently identified source. The [source budget](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)
also requires bounds on storage, pressure and boundary effects.

## Reproduce from the repository root

The acquisition commands check the archived runs. The readers need
only the stored records. The forecast file is an input to the
native acquisition.

~~~sh
p=model.candidate_laws.unison_knot.circuit
python -B -m "$p.clocks" ../large-defect-collider
python -B -m "$p.clock_read"
python -B -m "$p.native" ../large-defect-collider
python -B -m "$p.native_read"
python -B -m pytest -q model/candidate_laws/unison_knot/circuit
~~~
