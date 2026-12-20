# When did 12 have the request?

**Home 12 used its own second record in three paired comparisons.**
A vacancy had already reached a contact there before the last
slot of write 2. When enabled, the apparatus then changed one offer on
write 3. In each case 12 passed the vacancy to 11. **Home 1 saw no
return by its third close in this panel.**

[Plan](PLAN.md) · [Live capture](runs.py) · [Receipts](receipts.json) ·
[Delivered records](local.npz) · [Independent audit](journal.py) ·
[Results](journal.json) · [Checks](test_journal.py)

## 1 · Check the input to the feedback

On [Relay](../law.py), the homes record all three contact words in
each [active commitment](../../unison/versions.py). Immediately after
the commitment the acquisition records the last word and the new
local root for homes 1 and 12, through at most three writes. Only
the last word at 12 on write 2 enters the feedback. If write 3 opens,
B enables a change to 12's own offer on 12–11 exactly when the word's
outgoing load is zero. The independent-order replay uses the captured
word without the live wrapper.

The audit rebuilt the commitments from public records starting from
each opening. At each write it used the previous local and neighbour
roots, the three local words, incident meters, stop flag, sign and
visit order. All **2,252** live word and root pairs matched, including
1,752 taken strictly before the stop. The resulting active digest
matched the 20 receipts on each of 512 histories. This panel covers
64 streams under two ballots and four switch settings each.
The clock is the origin's active count with reference increment π/(6 ln 3).

## 2a · What was available locally?

For each fixed A and stream compare B disabled and enabled.
In 253 of 256 pairs the command never fired and the complete active
records agreed. In the remaining three, everything through write 2
agreed. On write 3 the visits and pre-drift ring readings still agreed.
Only 12's offer on 12–11 changed at opening, by 24 input deviations.
The other offer stayed fixed.

| Ballot and stream | Words at 12 on write 2 | Write 3, B off | Write 3, B on | First changed close and ring at 1 |
| --- | --- | --- | --- | --- |
| Fixed 11 | 28, 10, 10 | 10, 10, 10 | 10, 10, 12 | None in 4 common writes |
| Fixed 38 | 28, 10, 10 | 10, 10, 10 | 10, 12, 40 | 6 |
| Random 38 | 40, 28, 10 | 10, 10, 10 | 10, 12, 40 | 5 |

Code 28 records a single becoming vacant. In the next slot code 10
records a vacancy both before and after contact. This is already a
second local comparison of the new load within the same write.
There was no hand read at 12 on write 2. Code 12 on write 3 records
a vacancy becoming single as the peer becomes vacant. Each enabled
arm then recorded a negative hand sign at 12. The feedback is a
supplied apparatus. The measured input and its subsequent use are
verified here. Spontaneous choice of such a protocol remains open.

The last column compares paired meters **retrospectively** on writes
available to both arms. It uses matched noise. All recorded local
fields and live roots at 1 agreed through write 3 on the three
actuated pairs. No decoder restricted to those prefixes can separate
the two B settings on the corresponding pair.

## 2b · A local effect and a remote version have different dates

The [repair-event journal theorem](../../../../Lean/Geometry/RepairEventJournal.lean)
places a local entry in its own version immediately. Under copying
of previous neighbour versions, an entry bearing a remote origin
at distance d first reaches a home after d more versions
(`eventEntry_iff_causal_cone`). The two stations are five seams
apart. Even continuous forwarding of the **origin-labelled**
write 2 would first reach the other station at 7, and write 3 at 8.
These are reference bounds. The audit does not infer that a remote
packet was decoded during active repair. In the executable
[delivery](../../unison_reply/records.py), the complete opposite
stop packet reaches each endpoint at T+5 and the seal is T+6,
verified for both endpoints on every history.

Successive local contacts can transmit a difference within one
write, while importing a previous journal advances only one seam.
See [*Executable observer construction*](../../../../paper/executable_observer_construction.tex),
“Work inside one version”. The order alone assigns no physical
duration to these steps. The one-way comparisons here involve two
local clocks. Applying a single-clock round-trip bound would need
a detected return on that same clock and the stated calibration
and localization assumptions of the [earlier trial](../watch/ROUND.md).

Run the audit and checks from the repository root.

```sh
python -m model.candidate_laws.unison_relay.local_reply.journal
python -m pytest -q model/candidate_laws/unison_relay/local_reply/test_journal.py
```
