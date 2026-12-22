# Who hears a cancellation first?

**6 and 15 can tell which route a pair took before disappearing.** Their
first shared question is identical. The pair meets at the same contact,
leaves the same prices and eventually writes the same edge readings.
On one route 15 sees a release before the first one at 6. On the other,
6 sees one first. The difference survives in the mean of their own
ready counts even if neither reads a route label.

[Reversal on two clocks](TRIGGER.md) · [Five successive releases](TRAIL.md)
· [Depth from one question](DEPTH.md) · [A change of duration](MIRROR.md)
· [Two disjoint receivers](FORK.md) · [Phase at a new detector](PROBE.md)
· [What all twelve sums miss](SILENT.md)
· [Recovering four units with a returning probe](AVAILABLE.md)
· [An outside collector on a blank link](AVAILABLE.md#an-outside-collector)

## What the clocks and the field tell us

In 512 native trials, after a supplied sequence of preparatory offers,
every detector answer was retained. The mean first-release delay at 6
minus that at 15 was **+8.35 ± .57 ticks** on one path and
**−7.44 ± .57** on the other. The sign follows from the proposal rates
for every distribution of the preparation tags. A second sample tests
the sharper prediction for upper hands. Each home can also count its
local releases until a common edge changes. The two counts always
exchange places when the path changes.

[The Gauss comparison](GAUSS.md) uses the paper's triangular cell.
For 76 paid events with a prior reading in the earlier unsteered
archive, a signed sum changes by exactly five each time. The same
sum would be constant through any number of source-free Maxwell
steps if the signed edges were the electric field. With every load
single, the changing component of this reading is longitudinal.
The work recovered at each event equals its loss in squared norm.
[Two independent payments](GAUSS.md#what-two-payments-alone-determine)
fix the size of a common radial impulse within the stated model.
[Reversing six disjoint writings](SILENT.md) leaves all twelve sums
matched but changes the next probe's work and phase. This detects the
other, static component of the field on this preparation. A different way
of inferring the electromagnetic field remains possible.

These findings answer different questions. The release order and
the price calculation follow from the repair. Effective spatial
direction, radius and speed require an independent calibration. A
difference of two clock counts alone supplies none of those. The
[phase test](PROBE.md) uses a separate pair and selected contacts.
A response to probe sign and crossing work reproduces that phase.

## Scope for OpenWave

* **OW-08 stays Partial.** Opposite load deviations jointly vanish.
  The outgoing receivers can distinguish stored work released in two
  disjoint groups from an ordinary transfer. The preloaded trail
  contributes to the energy. Neither two nor three photons have been
  identified. The positronium comparison and electric identity remain open.
* **OW-29 stays Open.** The release pattern depends on more than the
  starting and ending charges. The dual-cell calculation excludes a
  proposed free electric reading. A replacement needs an independently
  calibrated transverse field, its paired dynamics and travel at the
  limiting speed. The [previous test](../PLATEAU_WAVE.md) addresses
  one step per interval on either of two cells.

All measurements here are model calculations or replays of model
runs. The branches with selected proposals have separate probabilities.
The native launch and the free continuation use the
[same repair and detector rules](../../SPEC.md). After settlement the
[delivery check](TRAIL.md) lets all 20 participants compare the
records. Delivery rounds measure no flight time.

## Reproduce

From the repository root, with assertions enabled, run

~~~sh
python -B -m pytest -q model/candidate_laws/duet -k face_signal
python -B -m model.candidate_laws.duet.openwave.face_signal.native
python -B -m model.candidate_laws.duet.openwave.face_signal.draw
python -B -m model.candidate_laws.duet.openwave.face_signal.silent_sample
~~~

The first command checks the exact calculations, direct detector
comparisons and archived tape forecasts. The last three repeat the
stochastic measurements including their fixed seeds. Each module
also runs individually with the same package prefix.
