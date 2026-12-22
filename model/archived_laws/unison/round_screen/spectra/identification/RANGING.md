# Can home 0 locate a reply from its own two rates?

The calibration here uses matched disturbances in two runs of
the law. The [single settlement test](SINGLE.md) removes that input.

**2a · Signal identification.** Home 0 recovers the signed edge and
opening of each of five remote launches. At the first confirmed crest
it can already distinguish them among all 1,920 edges and all elapsed
openings. Each edge belongs to two homes. Assigning the transmitting
home uses the later comparison of records. A second test distinguishes
repeated messages through every stop, including a suppressed reply.
These are retrospective tests on Unison Arc, the reference law.
The final law has not been found.

[Single launch reader](ranging.py) · [Results](ranging.json) ·
[Series reader](messages.py) · [Results](messages.json) ·
[Placement tests](test_impulse.py) · [Series tests](test_messages.py)

## One pulse learns a response, another tests it

The [first 24 normalized rate differences](launch.npz) on level 3
come from two runs of seed 1804 with identical noise. This calculation
on the law supplies the calibration. Freeze the [response](IMPULSE.md)
before reading the [placement records](../../CRESTS.md) from seed 4804.
Let $P_t$
propagate a unit impulse to lag $t$ by that recurrence.
The two columns of $P_t^T$ for corners 166 and 163 give the expected
rates there for a launch at any corner. Propagate with the transpose
to retain any difference between the two directed fits.

Use just those two rates and home 0's own interventions for detection.
Remove the computed response to the clock impulse at corner 0 on
opening 1 and, when present, the signed outgoing dipole on opening 78.
Both have amplitude $2^{18}$. Take the first positive difference crest
of at least 512, strictly above the preceding reading and at least as
high as the following one. Confirm a crest at $j$ on write $j+1$.
There is no time gate or matched background in this decision.
The quiet and disabled controls stay below 52 in absolute difference.
The raw detector fires at 78 whenever home 0 sends.

For a control change $K$ to $K-\gamma dd^T$, with
$d=e_{166}-e_{163}$ and
$\gamma=-(K_{166,163}+K_{163,166})/4$. The first launch excites
both corners equally. The modified rule matches the normalized
calibration to $5.6\times10^{-15}$ and gives a false return at 82
even when the reply is disabled. This change breaks the equality of
the corresponding side coefficients. It tests the need for the
contact assumption.

## Search without a list of relay stations

At confirmation, compare the two cleaned traces through that write
with every template for a single dipole on a side at one opening.
Prepend zeros up to the opening. The template is the difference of
the two predicted endpoint contributions. Allow any real multiplier
by projection onto its span. Include zero. Report the positive end
first. Keep a tie unresolved. Repeat through write $j+32$ and
forecast both traces to the stop without further input. Report the
Euclidean error divided by the norm of the remaining cleaned samples.

Half the difference in residual norms between the best fit and its
closest competitor gives a stability radius. Distance to each fixed
line is 1-Lipschitz. A perturbation of smaller norm cannot exchange
their ranks or change the sign of the winning projection, since zero
is also a competitor. This bound holds at the given cut with the
dictionary fixed. It omits any shift in the crest decision and errors
in calibration. The weakest early decision has errors 189.89 and
210.26 for the first two alternatives.

| Compared home | Inferred edge | Opening | Crest | Early radius | Later radius | Forecast error |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 15 | 415, 408 | 83 | 86 | 11,795 | 123,511 | 0.023% |
| 62 | 589, 588 | 87 | 94 | 1,014 | 39,313 | 0.106% |
| 52 | 357, 356 | 92 | 104 | 467 | 14,900 | 0.183% |
| 432 | 359, 358 | 96 | 112 | 235 | 7,033 | 0.212% |
| 445 | 633, 632 | 100 | 120 | 10 | 5,945 | 0.182% |

Radii round down and errors round up. Compare each result with the
other station's own trigger and signed opening after identification.
Both searches recover all five. As a separate check, difference the
disabled and silent controls for the outbound waveform and the live
and disabled records for the return. After division by the respective
impulse amplitudes the same predicted differential response agrees
within $2\times10^{-14}$ on 522 lag samples in each direction.
The seven preparations share disturbances and allocation.

## 2b · Timing the two legs

At either station use the **mean** of the two rates for timing and
their **difference** for messages. Reflection exchanges each pair and
fixes the pilot source. This separates the even and odd responses in
the reflection-symmetric model. The two readings share detectors.
For a clock reading compare only the latest four means with the
predicted pilot shape at all ending ages 4 through 256. Allow any
nonnegative gain and choose the least Euclidean error. A tie gives no
age. No launch date or write index enters this shape comparison.

Count the first pilot write as age one. On each live history all
192 complete windows at home 0 recover their ages. At the relays in
table order the corresponding numbers are 192, 190, 187, 184 and
179. These totals retain the early windows before a clear signal.
At the last write before transmission, the relay confirmation and the
sender confirmation, all three local readings agree with the recorded
ages. The first is 77. Subtracting successive ages gives equal legs
of 5, 9, 14, 18 and 22 respectively. This includes confirmation
latency. The [interpolated peak ages](../../CRESTS.md) answer a
different timing question.

## Repeated messages and the last two openings

Keep the calibration from 1804. On the [series](../../series.py) at
homes 0 and 15, retain the two known addresses, orientations and
amplitudes $2^{14}$ out and $2^{20}$ back. Withhold the other
home's launch dates, message count and reply decisions. Use the same
four-sample clock with a dictionary extended to 1,024 writes.
The impulse at opening 97 sets the origin for scoring that clock.

Each home subtracts the convolution of its own **recorded** dipole
emissions with its local response. The expected incoming contribution
is the convolution of an unknown binary sequence with a known $g$.
The first two entries vanish. The third is about 41,812 at home 0
and 653 at home 15. On each reading subtract all previously decoded
incoming tails. If the remaining magnitude reaches $g_2/2$, record
a hit and subtract the response starting two openings earlier.
Only past and present reports enter each decision.

If the total discrepancy before decoding, measured against the true
two emission sequences, is strictly below $g_2/2$ at every sample,
induction recovers every opening through $T-2$. At the first differing
bit the two forecasts differ by $g_2$ two readings later. They cannot
both fit with errors strictly below half that. The last two openings
remain indistinguishable by this receiver. At equality the two binary
choices can tie. The [tests](test_messages.py) check both boundaries.

Apply this to active and muted records from 4804 and all eight
[repeat bookings](../../repeat.json). The original repeat analysis
used two histories long enough for five round trips. Retain the other
six as well. Verify the recovered bits against the other home only
after decoding. With that check the peak residuals are below 140 at
home 0 and 115 at home 15. This certifies the recorded histories.
A guarantee for fresh noise would need a separate probability bound.

| Seed | Writes | Requests detected | Replies detected |
| --- | ---: | ---: | ---: |
| 4804 | 195 | 5 | 5 |
| 4804 muted | 195 | 5 | 4 |
| 6804 | 191 | 4 | 4 |
| 7804 | 180 | 2 | 1 |
| 8804 | 88 | 0 | 0 |
| 9804 | 997 | 5 | 5 |
| 10804 | 100 | 0 | 0 |
| 11804 | 166 | 0 | 0 |
| 12804 | 93 | 0 | 0 |
| 13804 | 420 | 5 | 5 |

The fifth outgoing launch in 6804 falls in the invisible tail.
In 7804 the last request arrives at the stop. In each complete
exchange the two local clock readings give send ages 77, 81, 85, 89
or 93, then three steps to receipt and three more to return.
The missing muted reply stays absent. The
[original reader](../../QUIET.md) had 1,523 extra crossings over the
two long repeats after its response expired. All those crossings
disappear. Keeping the old threshold with the new tails delays the
home 0 decision by one write and loses the fifth hit on the active
195-write record. Both the threshold and the tail matter.

The leading signal identifies a contact response at a specified
threshold. There is no independent reason to call it light. These
clocks share a pilot, response rule and registration of matching
writes. The [two step measurements](UNITS.md) test its dynamical
normalization. A metric proper clock, three-dimensional ranging and
a released particle remain open.

## Replay and custody

The [calibration](launch.npz) contains just the 24 rate differences.
The [repeat extract](replies.npz) retains the rates and signed drives
at 166, 163, 415 and 408 in that order. The reader binds the original
series, repeat and placement files by SHA-256, verifies the active
and muted deliveries, and checks the ordered digests of the repeat
extracts. Each sample digest covers little-endian binary64 values
in time, corner and column order. The [tests](test_impulse.py) bind
the calibration to its digest and original launch receipt.

Use the [paired archives](FLIGHT.md#replay) and run from the root.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.ranging" ROOT ranging.json --prefix launch.npz
python -B -m "$p.messages" ROOT messages.json
~~~

To regenerate the extracts add `--restore replies.npz` to the last
command. It replays all eight original specifications and requires
both exact receiver commitments before writing. The deposited
extracts pass that requirement on Windows. A separate Linux run
matched both commitments on five bookings. The active hashes differed
on 8804, 9804 and 10804. The largest absolute detector rate difference
over all eight was below $7\times10^{-10}$. Every local drive and
message decision agreed. Fresh runs with other commitments are
replicas and cannot overwrite the extracts through this check.
