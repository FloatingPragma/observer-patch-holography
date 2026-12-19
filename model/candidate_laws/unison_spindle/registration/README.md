# Can late observers calibrate a clock without a cosmic time?

**Homes 0 and 319 can both recover an active turn on exchanged
hands in Unison Spindle.** On 270,101 shared signs the common
angle lies between 0.4847 and 0.5584 radians per active label
modulo a turn. Allow a different doublet phase on every sign.
The 101,061 arrivals retaining a vacancy or double also exclude
stopping. The separate [private seal signs](SEALS.md)
on 146 settlements bound
a common active angle to 0.4172–0.6566 radians per local report
modulo a full turn. They also reject stopping without assuming
one constant rate. The [matched Loom control](../../unison_loom/README.md)
cannot distinguish these alternatives with a free delivery phase
for each owner. The final law has not been found.

[Design](DESIGN.md) · [Local clocks](hands.py) · [Clock readings](hands.json)
· [Two measures of a message](METERS.md) · [Unknown delivery phases](SEALS.md)

**[Can both messages stay hidden?](PREFIX.md)** Both the near
and far detectors recover all fourteen pairs under the
calibrated reading. The detector that allows an arbitrary
positive gain misses two distant joint words and lacks a
separate decision on three pairs.

**[Does the interval between messages change?](PERIOD.md)**
The distant group needs more reports to decide each message
on all fourteen cases and all six further cases with the
calibrated reader. A shorter interval between its decisions
on one electrical comparison fails to repeat. On three of
the sixteen histories with complete separate decisions,
the readers recover the same bits and find [opposite changes
in the delay](PERIOD.md#can-the-reader-reverse-the-sign).

**[Can receivers learn both angles without being given either rate?](BLIND.md)**
After calibration on unit loads the two readers predict signs on
33,233 fresh charged arrivals. The same angles fit both signs of
charge. The incoming hand's reset count and the receiving home's
wait differ on 22,379 arrivals. The signs favour the incoming count.
On [32,208 further charged arrivals](BLIND.md#which-explanations-survive)
the signs challenge even 849 separate calibrations of the
receiving wait. That projection leaves a setting at each home
and wait open.

**[Can a receiver imitate a transported clock?](ENVELOPE.md)**
On 32,829 separately booked signs per law, linking the phases
within each receiver group challenges both the home and the
report calibration on Spindle and matched Loom. The reverse
checks leave the incoming calibration open.

**[Does a charge carry evidence of a turn before it moves?](HOLD.md)**
After excluding equal-charge meetings, 3,099 held charges
and 4,748 in a separate sample give evidence for a doublet
turn at the sending home. This requires a common transfer
calibration across waiting counts. An analyser that remembers
the wait can reproduce any such turn.

**[Can that analyser imitate both turns?](LOCAL_TURN.md)**
On 9,007 held charges the triplet still resolves a turn
even with separate calibration for each directed contact
and charge. If the detector can change both angles on
every reading, even an ideal test at size 0.001 has at
most 6.63% power against the nominal Spindle turn.

**[Can two hands compare a wait if the detector drifts?](COUNTERFLOW.md)**
On 34,911 reciprocal exchanges, the two signs at a contact
distinguish a wait on the unit side even with an unknown
common offset per exchange. The reverse order of waits
remains open. Equal waits permit equal turns on both hands.

**[Can both stations time the same interval?](STATIONS.md)**
On 1,258 repeated exchanges each home's history at least
doubles its coverage. The signs and a separate electric
reading reject a proposed clock rate proportional to the
cube root of that coverage. The stations can compare their
instruments between common events. Physical propagation time
remains open.

<a id="which-readings-are-shared"></a>

## 2a · Which readings are shared?

After settlement homes 0 and 319 check the complete active records,
the two ends of the contacts and the two deliveries. Each sign counts
once. These homes can compare the same measurements. Final seal signs
belong to their individual owners. The [owner comparison](terminal.py)
uses those additional disclosures. Pooling separate preparations is
a statistical test of their common instrument.

Use the 160 [paired L2 preparations](../paired_signals/README.md#a-fresh-test-on-reference-spindle)
at seeds 266093 through 425093 in steps of 1,000. The 320-home spheres
supply 14 pairs of qualifying transmissions, 134 without a pair
and 12 with too short a follow-up. Analyse the latter 146 separately
from the 14. The selection uses the transfers and opening contrasts.
None of the choices uses an answer from a hand. These are follow-up
comparisons on existing runs. Their statistical risks refer to the
specified tests under the declared instrument, without a population
or selection guarantee for further runs.

| Run manifest | SHA-256 |
|---|---|
| Spindle | `d3b338a0d7b079c4d1439b6b47d90a931e2392ab36b01ffc571a09bb5ffb49ac` |
| Loom | `48fe465c0c3956640e1721a74d9c242696413bb19fb58ee1358b9fbae297a2cf` |
| Standalone Spindle, paired subset | `5347eb9c2259fffa69f0ed44a15348200a6ab58de5a8922f700dea83aed54d28` |

The [addresses](../paired_signals/native.json) name the transmitter
homes, contact and labels on each settlement. The two laws have
the same fields. The standalone Collider uses different arithmetic
at the same bookings. Keep it as a numerical control.

## The clocks at the detectors

The [two-meter comparison](METERS.md) recovers both decisions
on the loop force in every group on all fourteen settlements.
In the pure shift comparison zero is the only relative delay that
fits. A one-report displacement is detected in all eight controls.
A spread of offsets weakens the inference.

Take the hands of the homes with all three corners inside the
respective group. Use a whole interval after reset, within the 48
following labels. Require the hand to stay at that home through
analysis. An exchange causes a read, so checking the final label
and the intervening firing mask suffices. Apply the three recorded
pulses per label to the reset hand. Keep each split triplet rotation
as a polynomial in its phase. Use the [two-frequency calibration](../clock_drift/README.md)
and the likelihood cover with risk 0.001 per panel on the first turn.
It retains every surviving interval.

For an independent field reading at **zero relative delay**, compare
differences of the mean electric levels with loop force after
removing transfers. Each level averages a closing and the next
opening. Match the 46 interior differences. Use the
[electric kick test](../clock_drift/instruments.py) on the same
detector contacts as the message. The measured kick is the coefficient
of the oriented loop difference weighted by six over ring length.

| Send | Homes | Local signs | Allowed low angles in radians | Electric kick |
|---|---|---:|---|---:|
| First | Near | 43 | 0.062–1.080 or 4.175–5.393 | 0.289–0.345 |
| First | Far | 65 | 0.239–1.048 or 4.435–5.254 | 0.304–0.353 |
| Repeat | Near | 5 | Full circle | 0.295–0.371 |
| Repeat | Far | 6 | 0–1.539 or 1.996–5.968 | 0.310–0.373 |

The table gives outward bounds. Multiplying the loop centre by a
constant hand rate within its panel gives the angle from the local
label corresponding to the send. Even on that branch the two repeat
intervals extend from zero to over 228 radians. This clock cannot
rank the two centres by local elapsed time.

## Active signs on the other 146 preparations

The [shared reader](shared.py) uses a free doublet phase for **each**
active answer. There is no delivery rotation before that answer.
Consequently the triplet amplitudes in the [seal calculation](SEALS.md)
add coherently. Use their sum as the first amplitude and set the
second to zero. The doublet magnitude remains the third length.
This tests whether the splitting itself is visible without requiring
the reference ratio of frequencies in the alternative.

For hands staying at one home, 6,795 intervals of up to 48 labels
give log 5.67 against stop, below the 6.908 cutoff. On the 88
settlements reaching 48 reports the final 48 give 642 signs.
Their [field reading](shared.json) bounds the kick to 0.3295–0.3408.
The last level uses its closing alone, raising the last difference
variance by 1.5. Of these starts 26 reach 96 reports. In their
last two consecutive windows the sign counts fall from 196 to 43.
The kick intervals 0.3218–0.3424 and 0.3281–0.3522 overlap. Both
windows admit a stopped hand. The count vectors in the evidence
follow the order all, late, before, after, with absent windows omitted.


## What changes when a hand moves?

Use the [exchange reader](exchange.py) on both deliveries. Start at
the last reset of the hand that **arrives**, which may have fired
at a different label from the receiving home. The
[route calculation](../clock_trial.py) verifies the exchanges,
destination, age and load against the two ends of each transaction.
A hand reaching a home with a vacancy or a double retains that
same signed load from the start of the report. An arrival with
unit load can include a cancellation. Exclude every answer when
building the amplitude. Score only the measured sign.

Use the same phase freedom and the same likelihood test as on the
stationary signs. The triplet and doublet remain separate under
both transport and the ordered port pulses. An exchange preserves
the sector norms, so the amplitude error bound for varying rates
also applies. For the first report the measured opening differences
give all links directly. Later reports require the [calibrated field
update](../../unison_loom/connection.py). Compute the response with
that update and separately with the [Taylor reader](../../unison_loom/reader.py).
Add the sum of absolute coefficient differences per sign to its
allowed amplitude error. This covers either computation at every
constant angle. The largest addition is below \(1.76\,10^{-9}\).
It checks numerical agreement on this interval. Both calculations
use the same transport law.

| Shared signs through label 48 or settlement | Signs | Log test against stop | Common angle in radians |
|---|---:|---:|---:|
| All exchanged | 270,101 | 1,008.75 | 0.4847–0.5584 |
| First label alone | 20,105 | 12.88 | 0.1533–0.9419 |
| Retained charge | 101,061 | 71.05 | 0.2669–0.6627 |
| Unit load at arrival | 169,040 | 937.71 | 0.4847–0.5584 |
| Vacancy | 49,865 | 28.99 | 0.1718–0.6811 |
| Double | 51,196 | 42.06 | 0.2485–0.7486 |
| Labels 1–24 | 119,612 | 362.20 | 0.4601–0.5799 |
| Labels 25–48 | 39,573 | 126.95 | 0.4141–0.6167 |
| Retained charge, 1–24 | 44,671 | 36.72 | 0.2454–0.6903 |
| Retained charge, 25–48 | 20,161 | 12.98 | 0.1104–1.0094 |

The last four comparisons use the same 88 settlements reaching
label 48, with complete intervals in each window. The
[measurements](exchange.json) give counts per preparation in table
order. A missing window contributes no entry. Tests overlap.
Each uses risk 0.001 with a log cutoff of 6.908 rounded up.
The matched Loom score is zero in every group. On the Spindle
charged group even the variable-rate test excludes departures
from zero bounded everywhere by 0.1509 radians modulo a turn.

## Does one electrical comparison work in both windows?

On the 88 matched settlements use all 24 reports in each
window. Include the first opening and last closing with
variance 3. The other levels average two independent readings
with variance 1.5 after averaging. Reverse every contact sign
and check the same [calculation](transfer.py) from the upper
homes' transactions.

The [kick intervals](transfer.json) are 0.3309–0.3424 and
0.3266–0.3423. At the specified kick of one third, test
position and direction dependence with the [three-mode
survey](../clock_drift/uniformity.py). The joint eight-component
tests have tails 0.690 and 0.580. This probes only three position
and five even direction components of this meter.

Form the late divided by early ratio of triplet angle per kick.
On the first turn the outer bound is 0.690–1.405 using all
exchanges, or 0.154–4.310 using the hand on retained charges
and the same entire field panel. Each bound uses four intervals
at total risk at most 0.004. Both admit a stable relative rate.
The [conversion to a geometric scale](../clock_drift/README.md)
requires independent physical calibrations for both standards.

## 2b · What the turn can establish

The pulse sequence makes a triplet rotation measurable without a
common zero or a clock conversion for delivery. The readings
admit the ordinary instrument setting \(\pi/6\). The angle is
part of the hardware calibration. A full turn added to any
active triplet phase leaves this test unchanged. The two
signed charge sectors admit the same rate as the unit loads.
The measurement supplies no species-specific frequency.

A physical clock requires a checked correspondence between
these readings and comparable intervals on different paths.
A test of expansion also needs repeated ranges or frequency
comparisons to matched sources. More received records alone
do not establish increasing range. No assumed expansion history,
vacuum metric or common cosmic time enters this measurement.
Identifying an electron and measuring its rest energy remain open.

## Reproduce

Follow the [paired replay instructions](../paired_signals/README.md#repeat-the-reading)
for the reference and standalone Collider runs. Use the same
directory with the three manifests and records. The readers
check the pins and both deliveries. From the repository root run

~~~sh
p=model.candidate_laws.unison_spindle.registration
python -B -m "$p.read" temp/native
python -B -m "$p.signals" temp/native
python -B -m "$p.hands" temp/native
python -B -m "$p.terminal" temp/native
python -B -m "$p.shared" temp/native
python -B -m "$p.exchange" temp/native
python -B -m "$p.transfer" temp/native
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/registration
lean model/candidate_laws/unison_spindle/registration/Projection.lean
~~~

Compare the printed outputs with the seven JSON files in that order,
starting with [calibration](calibration.json) and
[transmissions](transmissions.json). The hand conversion uses
the deposited transmission centroids. The small tests use the
tracked L2 records and synthetic controls. Full replay requires
the larger Collider archives.
