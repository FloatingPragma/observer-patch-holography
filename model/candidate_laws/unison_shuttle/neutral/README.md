# What survives removing the electrical phase?

**Each pair of receivers can tell that the cumulative transfer
input matters to their loop measurements.** They cannot reliably
resolve the much smaller effect of reversing a single write's last
choices in this test.

[Fixed plan](PLAN.md) · [Results and numerical checks](results.json)
· [Sealed input](extract.py) · [Forecasts](forecast.py) · [Scoring](read.py)
· [Offline checks](test_neutral.py)

## 1 · A detector with an exact blind interval

Use both sealed deliveries at 0 and 1279 on each of six quiet L3
settlements, once per settlement. The two homes agree on each
reported trace. The detector reads the squared magnitude of
each of the three- and two-component block traces at each corner.
This is neutral **to a scalar phase in either block**. It can
still see a change of the internal rotations. The labels are
active origin writes at $\pi/(6\log 3)$ per write, aligned for
this comparison. The experiment concerns the first 64 labels
of each full settlement.

For an odd last contact at both homes the winner can change
the transferred amount $f$ by one. It affects no other gain
in that write. In the [update](../../unison_loom/connection.py)
$fY$ adds a multiple of the identity within each block. The
exponential thus multiplies the two outgoing link blocks by
scalar phases $\exp(i f/9)$ and $\exp(-i f/6)$ relative to
omitting that term. The loop at $t$ was read before this
update. At $t+1$ these link phases only multiply the two
traces by phases. Even the noisy squared magnitudes have
identical laws under either assignment, since the two
quadrature errors per block are isotropic.

At $t+1$ the changed loop phase can affect the traceless
part of the loop force. The outgoing links on the incident
rings may therefore change inside their blocks. At $t+2$
the affected loops can include their neighbours, and no
more distant corner. All $t+1$ gains, even those rerouted
by the choice at $t$, again multiply link blocks by scalar
phases and disappear from the powers at $t+2$. This is why
the two-write comparison can omit those intervening gains.
Earlier gains that already set the incoming links are retained.
An unobserved continuation through consent is never needed.

## 2a · Which detector could distinguish the choice?

Let $R$ be the squared magnitude of a delivered complex
reading, and $p$ its predicted noiseless power. Under the
[calibrated errors](../law.py), $R/3$ is noncentral chi-square
with two degrees of freedom and noncentrality $p/3$. Thus
$R-6$ measures $p$ with variance $36+12p$. For an alternative
$q$ the log density ratio on this same observation is

$$
(q-p)/6+\log I_0(\sqrt{Rp}/3)-\log I_0(\sqrt{Rq}/3).
$$

The only responses are the actual reported quadratures. We
use the first opening differences, delivered geometry and
recorded gain words as inputs to the [decoder](../beacon/drive.py).
The [separate calculation](../../unison_loom/reader.py) and a
shift of the first difference on edge 0 by one floating spacing
check the prefix. Forecasts can diverge at
[longer horizons](../beacon/PRECISION.md).

**Reversal.** On each source label 2 through 62 compare
the measured-drive forecast to one reversing every odd last
winner on that label alone. Condition on history through the
source appointment order, other offers and relative signs
of the selected choices. The two assignments are equally
likely. They interchange the forecasts $p,q$.
The [signed score](PLAN.md) therefore changes sign at fixed
observed powers. For the lag-one control subtract the mean
of the two numerically equal first-lag predictions. Under
conditional invariance, each fair factor has mean one.
Reserve 1/16 in each nonempty wager and mix three disjoint
schedules so one result is available before the next choice.
For one assignment missing, the paid factor on the other
can be at most $1/16+2(15/16)$, so retaining only the reserve
on a missing result cannot increase the null mean above one.
All six histories continue past 64. These tests use one
global flip per write, even with many selected contacts.

**Calibration.** For the likelihood ratios only, condition
on the initialization, opening differences and closing errors
that determine the transfers and the stop. Loop readout errors
do not enter future appointments. Sum the radial log ratios on
the actual powers. The cumulative alternative omits the gain
input on every write from initialization. The reversal ratio
uses one separate two-write prediction for each target label.
These are conditional detector models. No alternative contacts,
stops or simulated detector readings enter the data. A poor
prediction under omission alone cannot identify a unique
cause, impulse time or alternative history.

## 2b · Readings at the two receivers

The first two scores are natural log e-values. The next two
are natural log likelihood ratios favouring the recorded input
over the indicated alternative. The threshold is 8.189 in
either tested direction, sharing 1% across the 36 comparisons.
The last column reports sensitivity at corners adjacent to
the source corners, excluding every incident corner.

| Start | Selected signs | Lag 1 | Lag 2 | Reversal | Omit all gains | Adjacent separation (SD) |
|---|---:|---:|---:|---:|---:|---:|
| 717002 | 1,970 | 0.150 | −0.254 | 3.189 | 2,627.1 | 0.336 |
| 818010 | 1,313 | −0.448 | 0.061 | 2.280 | 2,490.5 | 0.282 |
| 919006 | 1,704 | −0.472 | 0.114 | 2.923 | 2,438.9 | 0.308 |
| 1020040 | 1,888 | 0.523 | −0.508 | 0.707 | 2,604.3 | 0.329 |
| 1130007 | 2,281 | 1.039 | −0.152 | 2.932 | 2,494.1 | 0.362 |
| 1240030 | 1,665 | −0.370 | −0.480 | 0.859 | 2,451.8 | 0.312 |

Every source label contains an eligible sign. For the signed
projection with weights $w$ the two predicted readings differ
by $\sum w(p-q)$, in units of $\sqrt{\sum w^2(36+12p)}$.
Even including the incident corners, this gives only 1.28
to 1.68 detector standard deviations for reversal. Omitting
all gains gives 73 to 77. On that cumulative comparison the
actual projection lies within 1.93 standard deviations of the
measured-drive prediction in each history. This checks one
component of the forecast.

Reversing the last signs changes first-lag powers by less than
$3\times 10^{-14}$ in the numerical calculation. Dropping the
following gain changes second-lag powers by less than
$4\times 10^{-14}$. The two forecasts match exactly outside
the incident and adjacent corners. Across both numerical checks
the largest change in a forecast power is below $1.1\times10^{-6}$
and the largest change of any reported log score is below
$4\times10^{-7}$. These checks apply to this prefix only.

A corner hop here is an address relation. The blind interval
constrains this instrument. The measured response does not
provide a freely travelling neutral clock, a physical speed
or an independently calibrated gravitational coupling.

## Replay

From the repository root with the six [full archives](../relays/REPLAY.md)
in the named directories, set `work` to a scratch directory.

~~~sh
p=model.candidate_laws.unison_shuttle.neutral
python -m "$p.extract" ../runs "$work"
python -m "$p.read" "$work" > "$work/results.json"
python -m pytest -q model/candidate_laws/unison_shuttle/neutral
~~~

The first command verifies both full deliveries, then saves
only the forecast inputs and actual detector prefix. The
offline tests verify receipts and summaries, reopen a smaller
complete L1 delivery and compare the scalar score formulas.
