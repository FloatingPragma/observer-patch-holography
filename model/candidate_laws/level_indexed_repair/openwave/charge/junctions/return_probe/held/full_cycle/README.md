# Two local receivers can identify the funded station by their 24th grant

On each of 64 settled Level 0 openings, with each of two receiver priorities, observers 0 and 1 together distinguish **all 38 possible single donors and the blank** by local challenge 24. Each observer works on a separately prepared copy with the same opening and hidden donor. The launch clears before the observer admits the first probe unit. Each subsequent unit clears before the next admission. The pair compares the directions in its two local books at each grant number. This comparison requires repeatable preparation under two different interventions. [Plan](PLAN.md) · [All finite forecasts](readings.json)

On opening 5007, origins 28 and 31 leave both receivers with identical records through challenge 23. On the 24th, observer 1 advances from credit 138 to 141 in both trials. For origin 28 it receives through incoming doors in order **2, 1, 0**. For origin 31 the order is **0, 1, 2**. It makes four issues in the same directions in both. Observer 0 first distinguishes this pair at challenge 29 on its own copy. This witness was selected from the cold forecasts and reproduced in the native service. [Local words, clocks and other native witnesses](witnesses.json)

## 2a · What a single observer can tell

Each receiver faced 4,864 funded preparations, counting the 38 origins separately on each of 128 seed/priority openings. Each opening also has one blank. The table scores the complete horizon against all 39 alternatives, using only issued and received directions, with no source label or ticket mask in the readout.

| Receiver | Origins uniquely identified | Trials with a uniquely identified six-bit reading | Latest first difference among separable pairs | Menus distinguishing the blank |
| --- | ---: | ---: | ---: | ---: |
| 0 | 4,834 / 4,864 | 4,838 / 4,864 | 156 | 128 / 128 |
| 1 | 4,810 / 4,864 | 4,836 / 4,864 | 154 | 128 / 128 |
| Matched copies at 0 and 1 | 4,864 / 4,864 | 4,864 / 4,864 | 24 | 128 / 128 |

Observer 0 on opening 5012 cannot distinguish donors 1 and 4 with any number of these repeated grants. Observer 1 on opening 5004 has the same limitation for 0 and 3. The native books confirm both equalities over a full cycle. In contrast, observer 0 on opening 5028 distinguishes 4 from 17 only on its 156th grant, from credit 348 to 351 in both trials. Its receipts come in opposite orders. All these examples use the standard priority. Both priorities enter the counts above.

## 2b · What information does comparison preserve?

If each receiver retains just six counts **per admission**, losing the order within an admission, the two copies still distinguish every origin and blank by challenge **25**. Pool the same counts over the entire 162-admission cycle and each receiver sees one common vector, including for the blank: **140 issues on each outgoing door and 86 receipts on each incoming door**. If the receivers also keep the separate chronological launch words, these words plus cycle totals uniquely identify only 1,588 of 4,864 funded preparations. In 738 funded cases both launch words even match the blank.

For a direct control, launch at 2 or 5 on opening 5000. Both passive launch words and both integrated count vectors agree between the preparations. Yet observer 1 records four arrivals when it makes its first probe after the launch at 2 and just one after the launch at 5. [Native control and matched receipts](books.json.gz)

### Why 162 grants suffice to test indefinite repeatability

The settled issue books calibrate each working station's next door. A single moving surplus follows the next paying door, advances that station's direction, and ends at the collector. Every working station then has its initial holding again. In all **9,984** complete source-or-blank and receiver trajectories, the finite walk verifies that 162 local grants restore every station's post-launch ready door. With the same next admission, holdings and doors determine the same subsequent directional records. Applying this observation inductively repeats the whole block. Equal passive words and equal first-cycle words on a given instrument therefore remain equal for every repetition. The clocks accumulate their measured increments. Full payloads, changed interventions and additional observers are outside this claim.

The directional counts have a separate check. If a station makes complete turns, it pays the same number on each outgoing door. Charge each issuance as +1 and each receipt as −1. Over the cycle the net at the funded hub is 162, zero at every other worker. These equations on the connected network with a grounded collector uniquely fix every per-door count. Thus the totals can verify the funding while losing the differences that the dated records reveal.

**Evidence and scope.** The exhaustive comparisons use the [cold calibration books](../calibration.json.gz) and the single-surplus routing law. Eight predicted paired comparisons were independently run through native service, covering 19 distinct full trajectories, bilateral tickets, local admission marks and the next grant after closure. The [earlier native survey](../README.md) covers the start of each trial. This discriminates prepared origins and their calibrated binary parcel readings. It does not attach an electric charge unit or test a force.

The serial experiment carries the classification onto [one uninterrupted bank](../../serial/README.md). For the late-separating 28 and 31 trials, the two observers subsequently exchanged and acknowledged the identification on that same bank. [Reports and disagreement controls](../../serial/report/README.md)

Run `python3 -IBS cycle.py` for the complete classification and `python3 -IBS verify.py` to replay the native comparisons without a simulator. Run `python3 -IB science.py` to reproduce the selected full native books.
