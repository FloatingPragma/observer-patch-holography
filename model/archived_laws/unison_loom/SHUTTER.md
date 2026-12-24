# When was a detector already listening?

**A later local choice can change the very loop report that
is still insensitive to the first distant choice.** This
constrains the sampling time if both effects use one sample.
The local test leaves a different possibility open. A distant
signal could have arrived earlier without affecting this
measurement. That distinction matters when converting a delay
into a distance.

[Plan and extensions](SHUTTER_PLAN.md) · [Four histories](manifest.json)
· [Comparison using order alone](MOVING_HAND.md)
· [Independent checks](test_shutter.py) · [Replay and timing tests](test_relay_clock.py)

## 1 · Legal changes on the same settled histories

Use the [16 paired offers](REMOTE.md) on L2-6093, 7093,
8093 and 9093. Observers 0 and 319 can check both ends of
each contact in their matching journals. Count one copy of
each shared corner report. Time labels belong to the homes
that made the measurements.

An early odd split at seam e on local write s can exchange
the winner and compensate at the next visit. For corner g at
distance d corner edges from e, the gains cannot affect
the loop report through label \(s+d\). The first possible
change is at \(s+d+1\). This follows by induction since a
change propagates at most one corner edge per update and
the report precedes the update. Use \(d\ge2\).

[Look for a local split](shutter.py) at write w on a seam
incident on g, with \(s<w\) and \(w+1\le s+d\), before any
late offer. Reverse its winner, hold all other comparison
signs fixed and carry the changed loads through the rest of
the write. Require both branches to admit the next report.
Keep the full difference n in signed circulation around g,
including secondary transfers. Require \(n\ne0\).

Trace the earliest paths from e to this local comparison
using appointment order at each home. K counts how many
extra cycles at the source can pass before a visit to e
can still reach the local appointment. The stricter version
requires arrival before **both** local homes open that write.
The [addresses and paths](shutter.json) give the two counts
as `k` and `opening`. These are causal ordering tests on the
proposed events. No scheduler duration enters.

## 2a · What the loops and electric meters resolve

The gain generator has entries \(i/3\) on the triplet and
\(-i/2\) on the doublet. It commutes with both blocks. The
drift coefficient is one third. Changing the circulation by
n therefore rotates the two trace means at \(w+1\) by
\(\exp(in/9)\) and \(\exp(-in/6)\). The preceding report
is unchanged. Direct replay checks these two rotations.

For K at least one at the appointment, 1,146 comparisons
give 615 distinct loop reports. Retain the largest absolute
circulation change for each address and break ties by seam
number. There are 494 distinct local electric meters. Predict
from the first measured comparison differences and the
recorded gains. With \(y_1\) the forecast for the recorded
choice, \(y_0\) for its reversal and \(\delta=y_1-y_0\),
estimate \(\delta\cdot(Y-y_0)/\|\delta\|^2\), stacking the
readings Y. The variance per component is three.

| Recorded quantity | Gain ± one standard error |
|---|---:|
| Both loop traces | 1.000 ± 0.113 |
| Triplet | 1.013 ± 0.154 |
| Doublet | 0.985 ± 0.168 |
| Electric closing | 1.082 ± 0.078 |
| Following opening average | 0.965 ± 0.078 |
| Preceding loop against a fictitious rotation | 0.995 ± 0.111 |

The last comparison applies the same rotation to an earlier
forecast as a deliberately false rival. It also favours
the unrotated prediction. These gains test the calibrated
means against specific reversals. They cannot establish the
response time by themselves.

[Timing calculation](actuation.py) · [Reports and estimates](actuation.json)

For a timing check use \(z=(2\Im L_3-3\Im L_2)/5\) from
the loop traces. B is the signed seam by corner incidence
weighted by six over the corner degree. Form
\(x_t=M_t-M_{t-1}-j_t\) from electric readings M and
transfers j. On the union of incident seams at selected
labels \(t=w+1\), test the weighted sum of
\(x_t+hBz_{t+l}\) at lag l, with \(h=1/3\).

* With measured weights, difference the closing residuals
  at t and \(t+l\), using \(t+1\) for the weight at zero lag.
  Use following opening averages as M so their errors are
  independent of the weights.
* With calibrated weights, difference the predicted forces
  at the same labels and use the average of closing and
  following opening as M.

Write W for the weights, zero off the selected addresses.
The sum has error variance
\(\mathrm{var}(M)\sum_t\|W_t-W_{t+1}\|^2+
(39/25)\sum_t\|hB^\top W_t\|^2\), accounting for reuse.
The meter variances are 3 and 1.5 respectively.

| Weights | Previous loop | Same label | Following loop |
|---|---:|---:|---:|
| Measured, in standard errors | 1.04 | −0.41 | 0.40 |
| Calibrated, in standard errors | 10.16 | −0.82 | 8.29 |

Only the calibrated test distinguishes the adjacent shifts.
It checks relative alignment. A common unknown delay survives.

## Do distant choices reach these listeners?

Use the same four hidden late choices per history as in
[the previous experiment](REMOTE.md). Only 4, 2, 3 and 0
corners qualify against all four choices with K at least
one at the appointment. To use more of the information,
reveal the choices successively. At each step keep corners
that qualify against every remaining choice. Their set
can only grow. Score from the first report after the last
compensating transfer.

Condition on settings and revealed choices. Sum Gaussian
likelihoods over still compatible words and divide twice
the sum for the actual next bit by the whole sum. Under
joint inaccessibility of the remaining bits in these records,
the next bit is fair even given all measurements used so
far. Each factor then averages to one. Multiply along each
order and across independent histories. The reciprocal of
the product, capped at one, is a fixed-test tail bound.
The null needs joint inaccessibility, including earlier
measurements, and uniform legal choices as in the previous test.

Select the reveal order by forecast separation alone, using
the [planned score](SHUTTER_PLAN.md). Also average the
products over all 24 orders per history. Keep the selected
orders frozen in the longer, exploratory window. Stop at
80, 80, 66 and 44. Two independent forecast calculations
must agree within \(10^{-5}\) per component through the
chosen endpoint.

| Requirement | Through 60 or stop | Longer | Longer, averaged orders |
|---|---:|---:|---:|
| Appointment, K ≥ 1 | 0.303 | 0.000640 | 0.00192 |
| Both openings, K ≥ 1 | 1 | 0.03032 | 0.07113 |
| Appointment, K ≥ 3 | 1 | 0.551 | 0.833 |
| Both openings, K ≥ 3 | 1.00 | 1 | 1 |

The original window is inconclusive. The longer window
shows information under the weaker timing requirements.
These reused histories give no correction for trying other
readers or windows. The stringent three-cycle test remains
inconclusive.

[Reveal orders](nested.py) · [Scores](nested.json)
· [Extension](longer.py) · [Longer scores](longer.json)

## 2b · What follows for the sender's clock?

Assume comoving endpoints in one expanding de Sitter chart,
steady periods at sender A, fresh local choices, causal
appointment paths and one release of the first signal for
both its local and distant effects. The local response at A
by \(s+1\) puts release before the same slot at \(s+2\).
Require a path from that slot at \(s+3\) to both local
openings at the distant detector. A common sample responsive
to that local choice cannot have been taken earlier.

**The additional premise** is that once the first front
passes the distant site, the first choice would affect
this sample. Then insensitivity implies at least one A
period of flight. The later choice at t cannot be known
before the preceding visit at \(t-1\). Normalize remaining
conformal time at \(s+2\) to one. Write \(G=t-s-3\),
\(\gamma\) for A's period divided by the radius in light
travel time, and r for the comoving separation. The two
signals require

\[
 1-e^{-\gamma}\le r<e^{-G\gamma}.
\]

This is the comparison in [the Lean lemma](MovingHand.lean)
`two_signals`. With only one cycle to the appointment one
needs release at the source slot and no advance information
at the local slot. If passage and detector response can
differ, the bound fails. For example set
\(r=e^{-G\gamma}(1-e^{-\gamma})/2\). Both fronts can arrive
within a period of their respective reference times and the
detector could remain blind to the first. This illustrates
the timing ambiguity, without fitting the other records.

Two original pairs meet the full three-cycle requirement.

| Settlement | A, seam | s, local corner and label | Control homes, seam and w | Distant corner and label | t, first possible report | G | Upper limit on γ |
|---|---|---|---|---|---|---:|---:|
| L2-6093 | 277, 281 | 12, 55 at 13 | 29 and 31, 424 at 20 | 104 at 21 | 39, 49 | 24 | 0.098576 |
| L2-7093 | 166, 381 | 2, 88 at 3 | 129 and 131, 402 at 11 | 95 at 12 | 34, 45 | 29 | 0.086053 |

The first possible forecast differences have norms near
\(2.9\,10^{-10}\) and \(3.1\,10^{-11}\), below the
cross-check tolerance and far below the noise. For equal
priors on two fixed means the optimal Gaussian success
probability is \(\Phi(\|\delta\|/(2\sqrt3))\). Through
60 it is 0.50004 and 0.50022. Taking each pair separately
through the end of numerical agreement at 94 and 87 gives
0.827 and 0.954. The actual log gains against the opposite
choice are 4.74 and 1.95. These are descriptive scores for
just two choices. The precision cutoff can vary by platform.

## Does the signal differ even in principle?

For fixed transfers the mean traces are real analytic
functions of the initial comparison differences. A nonzero
difference at one argument proves nonidentity. In one
variable nontrivial analytic functions have isolated zeros.
In higher dimensions fix one coordinate at a nonzero example.
By induction the function on that slice is nonzero almost
everywhere. Almost every line parallel to the fixed coordinate
thus has a nonzero value. Integrating over lines proves the
zero set has measure zero. This applies to continuous initial
contrasts conditional on a legal open sign region.

Use zero contrasts only for analytic continuation. It need
not be a possible preparation for the recorded signs. All
links are then central. Let C be the signed incidence before
weighting. From \(q_0=q_1=0\) the unwrapped loop phase satisfies

\[
 q_{u+1}=2q_u-q_{u-1}+C^\top j_u/3-C^\top B z(q_u)/9,
 \qquad z(q)=\tfrac65(\sin(q/3)+\sin(q/2)).
\]

The [integer calculation](phase_witness.py) encloses each
sine in units of \(2^{-256}\). Halve the argument until its
magnitude is at most one. Expand the complex exponential
through degree 64 with remainder below one unit. Allow k
units of rounding at term k and one for argument reduction.
Squaring to restore the angle sends error E to at most
\(3E+2\) while E represents an error at most one in real
units. Propagate by absolute row sums and \(|z'|\le1\).
The [first possible changes](phase_witness.json) have
magnitudes \(3.69346\,10^{-9}\) and \(1.08127\,10^{-10}\)
with enclosure radii below \(6.31\,10^{-47}\) and
\(3.67\,10^{-49}\) about the stored integer midpoints.
Both exclude zero and a full winding. An independent decimal
integration checks the enclosures. At the same argument
the local traces have moduli 3 and 2, so their rotations
also change the means. This establishes dependence almost
surely under the ideal continuous preparation. It gives
no lower bound on resolution in the rounded archive.

## Does the conclusion survive different late signals?

[Select](final_bit.py) every eligible early pair at writes
2 to 16 with the strict local control, retaining one per
lower source home per history. Eleven survive. For the
later message use the last opening on the source seam.
Given the comparison sign, the absolute standardized
difference has a half-normal distribution. Split it at
its median to obtain a fair bit. Changing that bit keeps
the transfers and stop fixed. Each named listener checks
[two copies and the seal](final_bit.json) in its own inbox.

Using that message requires the comoving worldline to
continue through delivery and the same causal limit to
hold then. Use \(G=T-s-3\) for last active label T.
No period is assigned to delivery. For a separate test
using only active visits, choose the latest odd split on
the same seam after the control, with a gap of at least
13 cycles from the first offer and twelve cycles left to
60 or stop. Require both alternatives to admit the reports.
[Replay](active_relay.py) all downstream gains. Seven
origins qualify. Integer enclosures certify a dependence
but forecast discrimination through the cutoff is at most
50.43% on that seam.

Compare the frozen L1 hand forecast with separate steady
rates for each origin under direct clock matching, as in
[the stationary comparison](MOVING_HAND.md#what-if-the-endpoints-are-comoving).
Use signs through 52 or stop. The restricted set uses only
complete spans from \(s+2\) through \(t-1\).

| Late signal | Signs | Log gain | Fixed-test tail bound |
|---|---:|---:|---:|
| Two original active choices | 14 | 0.26 | 0.769 |
| Last delivered bit | 89 | 9.15 | 0.000107 |
| Last bit, restricted spans | 40 | 4.53 | 0.01079 |
| Active, same seam | 60 | 2.61 | 0.0739 |
| Active, same seam, restricted spans | 19 | 3.32 | 0.0362 |
| Active, any seam at that home | 60 | 2.61 | 0.0738 |
| Active, any seam, restricted spans | 21 | 3.35 | 0.0350 |

The any-seam control assumes the same local emitter.
Only the delivery comparison has a strong timing result
for these senders. It depends on a physical interpretation
of post-stop communication. None of these comparisons
establishes prompt response to a passing front.

[Rate calculation](delivery_rate.py) · [Timing results](delivery_rate.json)
· [Active alternatives and certificates](active_relay.json)
