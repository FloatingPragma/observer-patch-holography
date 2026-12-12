# The probe can send its sign on the free field

With a [decision after the sign](../recovery/README.md), the switch changes only a branch from which the pair cannot recover balance. The home mean changes by 1/6 over all trials.

**Observer 0 can read the probe result after one free field comparison.**
The sender uses the same operations on every trial. Nobody has to read
the probe first, select a successful branch or announce its outcome.
At a fixed opening the sender can change a setting and the receiver's
electric mean changes even when all outcomes are kept. The first
arrival stays at one comparison for two different optical step lengths.

[Reader](read.py) · [Receipt](record.json) · [Independent tests](test_delivery.py)
· [Original colour comparison](../README.md)

## What the observers do

Use the [same path and balancing charges](../record.json) from release
`20261203-electric-seams-v1`. The two Level 202 surveys agree on the
contacts. The receipt includes both manifest digests and the port hash.
The following preparations, drives, sharp field readout and continuing
free field are commissioned. The probabilities are calculated, with no
claim of archived trials.

* Start a (1597151118, observer 0) and b (1597151106) at exchange angle
  π/3, so a reads mean Z = 1/2. The sender at b chooses the +Z or −Z
  axis in the [balanced probe experiment](../OPTICS.md). Use a fresh
  probe j (1597150785) and one b–j exposure h. The local colour
  probabilities at a are unchanged before delivery.
* At j map the two X analyser vectors into the normalized colour
  vectors e₊ ∝ (−φ,1,0), e₋ ∝ (1,φ,0), where φ is the golden ratio.
  This fixed basis change uses the supplied colour frames. Both
  vectors have charge +1 in thirds. The existing neighbour w
  (1597150796) holds lower weak label 5 of charge −3. Their link
  starts at +3 oriented j to w.
* On j–w apply U, then on j apply V, then repeat U. U = (I+iS)/√2
  up to phase is the [half exchange](../../../row_22/endpoint_exchange/README.md)
  including the [electric write](../../../../electric.py#L57). V exposes
  the sum of the two antipodal [port generators](../../../../coupled/joint_structure.py#L57-L89)
  1 and 2 for π in the local frame. The generators commute. Their
  sum preserves charge, and the exact cyclotomic calculation gives
  V eigenvalues −1, +1, −1 on e₊, e₋, 5. The replay uses colour labels
  1,2 in this common eigenbasis on both stocks. Faces are parked and
  the two exchange alternatives remain coherent through the drive.

For a colour of eigenvalue v, the coefficients after UVU on the
unchanged and exchanged arrangements are (v+1)/2 and i(v−1)/2.
The two exchanges in a returning history undo the same link write.
Thus **e₊ moves the weak stock to j and changes the link by −4**.
For e₋ it stays at w and the link is unchanged. The fixed converter
implements the X measurement on any input, including a probe entangled
with the other two stocks. Resolve the final link sharply and keep both
branches. The receiver has no access to that local result.

## What reaches observer 0

Release each sharp branch and a matched blank with zero magnetic
difference into the [free recurrence](../../light_area/collective/pilot.py#L83-L98).
The following electric differences use increasing address orientation.
All three receiver links are disjoint from j and w. The no-write
branch gives zero throughout.

| Free comparisons after release | 1113 → 1118 | 1106 → 1118 | 1118 → 1119 |
|---|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| 1 | 4/9 | −4/9 | 0 |
| 2 | 26/27 | −406/405 | −16/405 |

The column labels abbreviate the last four address digits. On the
first link a threshold of 2/9 separates the two outputs for absolute
error below 2/9 on the difference. Its first change follows directly
from the single common hexagon with equal orientations, −(−4)/9.
The [Collider signal receipt](https://ldc.floatingpragma.ai/LSS/data/observer-readings/signal.json)
has a [local copy](../../../../particles/observer_census/free_modes/photon/readings.json)
with the SHA-256 in our receipt. That separate experiment records
first responses at 2 and 3 from footprint 30004791520251. The present
calculation uses the actual j–w launch and its own receivers.

With t = sin(h/2) and sender choice σ = ±1 the pulse probability is
1/2 + σt/4. The receipt's `received_Z` tables have rows blank, pulse
and columns Z positive, negative at a. Their joint probabilities are

    [ 3(1−σt)   1+σt ] / 8
    [ 3(1+σt)   1−σt ]

The column totals stay 3/4 and 1/4. The row totals are available
directly on the electric receiver. No auxiliary probe label enters.

| Probe h | Mean on first link for +Z | Mean for −Z | Optical step from delivered branches |
|---|---:|---:|---:|
| π/3 | 5/18 | 1/6 | 0.54930614 |
| π/5 | 0.25655744 | 0.18788700 | 0.31945826 |

For independent repeats at one fixed setting and correctly resolved
hits, selecting the more likely axis by a half-frequency threshold
has error at most exp(−n t²/8) by Hoeffding. At 148 and 386 trials
respectively this is below 1%. Omitting V sends a pulse every time
and loses the setting. Stopping the field after conversion preserves
the sender's two probabilities and gives a blank receiver every time.

The field delivers a sign under a controlled drive. The optical
distance between conditional readings changes while this delivery
delay stays fixed. A common duration per free comparison therefore
cannot equate these two steps to equal-speed flights. The drive
duration, independently calibrated proper clocks and identification
of a physical radius remain separate.

## Replay

Run from the research repository with its Python environment.
For a bounded recheck of both mounted surveys add `--mounted` with
the release's `observations` directory to the reader.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/delivery
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.delivery
python3 -B -m "$m.read" | diff -u "$d/record.json" -
python3 -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true "$d"
~~~
