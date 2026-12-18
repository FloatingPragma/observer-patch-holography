# Which part of a travel prediction carries the signal?

**2a · Effective response and 2b · agreement.** Use the
[measured curves](PROFILE_CLOCK.md) of the two receivers.
The angular scales, readings and aperture choices in this
test all belong to [the same four histories](PROFILES.md).

## Predicting measurements at every angle

Use 6093 and 7093 for every calibration, 8093 and 9093 for scoring.
Let d be the fraction of the maximum path to the opposite bearing.
In a flat comoving ball with radius ratio r, set

\[
 d(\theta,r)=\frac{\sqrt{(1-r)^2+2r(1-\cos\theta)}}{1+r}.
\]

Use the round surface \(\theta/\pi\), and the shortest corner path
divided by 12, as controls. For a source covering one edge, reduce
the angle by the angle to the first neighbour, or reduce the hop
count by one. That aperture is a bound on the support. The opening
actually affects five neighbours. Filling every direction to that
angular radius is a modelling choice.

With logarithmic growth g per write and opposite travel time T,
the proposed proper arrival follows from
\(\eta_g(\tau)=d\,\eta_g(T)\), so

\[
 \tau=-\log(1+d(e^{-gT}-1))/g,\qquad \tau|_{g=0}=dT.
\]

Use the first active opening of the origin as label zero for this
formula. For each candidate, learn one nonnegative nondecreasing
function of \(t-\tau\) per instrument by weighted least squares.
Pool equal arguments. Use the number of reports at each angle
as weight and double it for a paired electric measurement.
Use one geometry for both meters. Search r in 0.25, 0.5, 0.75,
0.8, 0.9, 0.95, 1 and the [rate list](profile_width.py), with
negative, zero and positive branches fitted separately. Search T
from 0 through 100 by ones then within one of the best by 0.05.
These are finite candidate comparisons. They do not optimize
over all possible geometries.

**Tied arrival.** Require the mean to vanish before the proposed
arrival. One extra write gives the proposed flight that much
longer to reach the detector. The [point fit](profile_joint.json)
gives the expanding ball \(g=0.05,T=30.45,r=1\). It beats a
steady ball on the held measurements by 295.5 ± 43.1 squared
noise units. Giving the source one edge and one write reduces
the difference to 51.6 ± 20.7. [Width controls](profile_width.json)

**Separate response.** Keep a common physical question about how
the shape of a rise changes with distance. Supply the earliest
possible response from the [Loom interaction](connection.py).
An opening changes its incident loops. In one active write the
gradient at a corner can change the next loop through a shared
seam. No earlier term carries the choice beyond that neighbourhood.
The signs and transfers stay fixed. Thus at hop count h a loop
cannot depend on the bit before \(h-1\) steps from the opening.
A closing on an incident seam can depend on the previous corner's
gradient one step sooner. This proves a support bound. A nonzero
or detectable change at the bound is a different proposition.

Set the mean to zero before those limits, then fit the response
to \(t-\tau\), allowing negative arguments. The parameter T
sets the shift of the characteristic rise in this test. Reading T as the
first arrival would contradict the distinction being tested.

| One-edge source, shared local limit | r | g | T | Held error | Difference from expanding ball ± SE |
|---|---:|---:|---:|---:|---:|
| Expanding ball | 0.95 | 0.010 | 32.00 | 1,557.46 | 0 |
| Steady ball | 0.75 | 0 | 34.75 | 1,559.40 | 1.94 ± 9.17 |
| Contracting ball | 0.75 | −0.005 | 34.65 | 1,550.58 | −6.89 ± 11.52 |
| Round steady screen | | 0 | 38.00 | 1,629.39 | 71.93 ± 19.45 |
| Round shrinking screen | | −0.020 | 38.05 | 1,568.57 | 11.11 ± 12.44 |
| Shrinking screen by hops | | −0.020 | 37.25 | 1,558.92 | 1.45 ± 15.66 |

The steady ball's contributions to the difference from expansion
are −0.93 on 8093 and +2.87 on 9093. The [saved scores](profile_support.json)
give gains with the opposite sign. Together they show why one fitted
positive rate does not identify expansion. The two histories agree
on a directional signal on their respective instruments.

## Earlier signals and weaker responses

In the [static check](profile_static.py) give the front the
initial slope of the expanding travel curve at zero path fraction,
\(s=(1-e^{-gT})/g\). The signal is zero before \(sd\). Separately
fit one later shift proportional to d. The point comparison then
scores 1,604.32 against 1,674.70 for tied expansion. For the
one-edge source it scores 1,557.38 against 1,626.80. The static
fit here borrows a scale from the expanding one. The preceding
[common support comparison](profile_support.py) gives both
responses equal freedom. Static controls with the exact contact
limit or the [two-band speed](CONE.md) of about 0.4005 small
edges per write are in the [table](profile_static.json).

There is also an **exact ambiguity** if a distance-dependent
latency is allowed. The expanding curve has derivative
\(s/(1-gsd)\), at least s for positive g and a reachable path.
Thus \(\tau(d)-sd\ge0\). On a static chart first arrive at
\(sd\), then wait \(\tau(d)-sd\) before the same response. Every
predicted mean and the imposed start coincide with the expanding
model. This construction deliberately copies the fitted delay.
It demonstrates missing information. It gives no evidence that
such a latency is physically present. Conversely a measured
restriction on latency would constrain expansion. The
[clock identity](Profiles.lean) also shows the freedom to
relabel each unconstrained optical distance.

## Information before the proposed arrival

For the five-bit mask at corner 0, freeze the fitted charts from
the training histories. On the two held histories select every
remote loop report strictly before its proposed arrival, excluding
the opening ring. Count each closing and next opening pair only
if **both** ends are ahead of the proposed front at the label
of the closing. The next opening reads the same electric value.
Check separately that the later label also precedes the front.
Rank the
recorded assignments among \(32^2\) alternatives. With those
meter placements and a local source independent of the initial
remote readings, a true causal front would admit no information
about the hidden bits there.

| Proposed front | Loop rank | Electric rank | Combined rank | Forecast spread in nats |
|---|---:|---:|---:|---:|
| Tied steady ball, point | 1 | 1 | 1 | 17.41 |
| Tied steady surface, point | 71 | 47 | 9 | 3.91 |
| Tied expansion, point | 360 | 13 | 109 | 2.02 |
| Tied expansion, one edge | 881 | 26 | 611 | 0.91 |
| Tied expansion, one edge plus one write | 737 | 45 | 286 | 0.79 |
| Static ball, earlier signal, one edge | 965 | 644 | 961 | 0.23 |
| Contact limit from the ring | 1,024 | 1,024 | 1,024 | 0 |

The tied steady ball with the point assumption predicts a front
too late for this comparison. Requiring the later label too,
the point steady ball ranks 2 combined and 18 on electric pairs.
The tied expanding point ranks 241 combined. Across all
[46 combined scores](profile_front.json) the assignment bound
for finding a first rank under a joint null is \(46/1024\).
A second rank on its own would give \(92/1024\) with that
correction. These are explored readers. The table does not
exclude a stationary geometry. The final column sums the variance
of conditional means over words divided by twice the noise
variance. It bounds the mutual information of those Gaussian
forecasts. Few nats and a null result provide little assurance
of a correct arrival time. The contact control gives an exact tie.

## Error and resolution

For each label use the covariance V of the held class means.
The held score is \(Q=\sum(y-p)^t V^{-1}(y-p)\). For two
independent-of-test-noise forecasts p and q, the standard
deviation of the score difference is twice the square root
of \(\sum(p-q)^t V^{-1}(p-q)\). Use pooled weights when
attributing the difference to individual histories. Conditional
on settings and training, Q has a noncentral chi-square distribution
with 1,566 degrees of freedom. Its noncentrality is the same
quadratic form on the difference between the true mean and p.
Invert its lower tail at \(0.05/40\) and take the square root
per component for the quoted upper bound on the support fits.

An additional test directs the residual toward the independently
calculated guide m. Under the exact held mean p, the statistic

\[
 \frac{\sum(m-p)^tV^{-1}(y-p)}
 {\sqrt{\sum(m-p)^tV^{-1}(m-p)}}
\]

is standard normal. It is 10.08 for the expanding one-edge
comparison with the local limit and 10.17 for its steady version.
A small mean error across many observations can be detectable
in a specified direction. The guide predicts the detector's
means using all disclosed settings and the complete calibrated
interaction. The fitted travel curves use only the training
profiles, angular separation and local label.

The initial [conformal profiles](profile_fit.json) fit shifts of
optical time with a free baseline. The [proper profiles](profile_proper.json)
also allow a free starting offset. Their errors use count
weighting and are unsuitable for direct comparison to Q. They
motivate the common-clock test. All trials use archived
measurements. A selection on these data cannot serve as a
prospective validation on fresh settlements.

## Reproduce

From the repository root with the model dependencies installed, run

```sh
for step in readings electric fit clock proper tag joint width static support front
do
  python -B -m "model.candidate_laws.unison_loom.profile_$step"
done
python -B -m pytest -q model/candidate_laws/unison_loom/test_profile*.py
cd Lean
lake env lean ../model/candidate_laws/unison_loom/Profiles.lean
```

[Measurement checks](test_profile_readings.py) · [Clock and prediction checks](test_profile_models.py)
· [Replay instructions](PROFILES.md#replay-the-predictions)
