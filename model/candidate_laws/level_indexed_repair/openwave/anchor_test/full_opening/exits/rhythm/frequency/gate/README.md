# Can 31 tell which pulse 18 tested?

**2a and 2b · OW-03 and OW-30.** Yes, on this family. On the [paid pair](../README.md), observer 18 hears a pulse every six outgoing payments. The pulses alternate. One arrives alone from 11. The next comes with payments from 17 and 31. **One extra grant at a pulse lets 31 read the difference.** When 18 ignores the report from 11 and spends by its own count alone, 31 reads only the spending date.

[First forecast](PLAN.md) · [Records](records.json.gz) · [Covered report forecast](BLIND.md) · [Control records](blind.json.gz) · [Replay](read.py) · [Acquire](acquire.py)

## The measurement

Use complete Level 0 opening 1744, placement 1, stock four. Clear one grant at 34 (A) or 37 (B), or both in either order, separately. Load 240 at 1 and 240 at 0 on its second new receipt. Count from this launch. At every intake containing 11, observer 18 notes the credit reported by 11. A rise by five, or rises by four then three, signal a pulse. Choose a setting in advance.

* **Now.** After 120 issues at 18, give 18 one grant at the end of the first pulse intake.
* **Later.** Wait six more issues at 18, then give the grant on the first direct payment from 11 at or beyond that count.
* **Control.** Wait for the discharge to clear.

A plus means a receipt and a minus an issue. Observer 31 compares its signs at postings 192 and 202. It reads a positive answer if the two agree. Observer 18 checks for a receipt at posting 268.

| Prepared | First pulse at 18 | Now at 31 | Later at 31 | Control at 31 |
|---|---:|---|---|---|
| A | 127, three payers | `--` | `-+` | `-+` |
| B | 121, one payer | `+-` | `--` | `-+` |
| AB or BA | 121, then 127 | `+-` | `--` | `-+` |

For example, on AB with the later switch, posting 192 at 31 **pays** 18. It belongs to the three-payment intake that triggers the grant. Posting 202 is the first sign at 31 to change from the control. Counting both signs as responses would put one effect before its cause. In this case the grant reaches 18 when it already has three units to pay. It issues three and carries one forward. When the payment from 11 arrives alone it issues just two with the grant.

## What stays the same?

In the unperturbed release the full signed entries, including contacts, at 18 from 241–264 and at 31 from 181–198 agree across these four preparations for fixed priority. The reports carried by 11 distinguish the two phases. At the end of the release, also give one grant each to workers 6–9 and 12–19, skipping the one already paid at 18. The control gets all twelve together. These are laboratory payments. A lone grant can change the later job.

From launch through this second clearance, **every directed payment count** agrees across the preparations and settings at fixed loads. Thus any fixed uniform sampling of those individual entries at a given worker gives identical one-entry probabilities. Uniform sampling is an analysis choice. The preparation history and ordered records remain distinguishable. The probe from 26 returns its original signed page at all workers for each preparation. The price stays one extra bid for A or B and none for the pair.

## Tests and limits

For $k=0,3,9$ add $12k$ to the listening threshold, $24k$ to the reading position at 18 and $18k$ to both positions at 31. Also try 402 grants at either loaded worker, keeping 240 at the other. The offsets and readings were chosen on a reduced calculation of the first window. All 144 active runs and 24 controls match the [forecast](PLAN.md), counting both intake priorities, with a second traversal reproducing each run. Each control serves all three windows.

**Cover the mark.** Admit the grant at the first direct payment from 11 on or after 121, 127 or 133 issues at 18, with the same window shifts. The two readers say yes only at 127, regardless of preparation. All 216 [control runs](BLIND.md) match. Of these, 144 reproduce the active admissions byte for byte and 72 test the missing dates. Observer 18 transmits the result of comparing the reported phase with its local payment cycle. The test gives no evidence that 31 needs a separate signal from the source.

**Hide the launch index.** A retrospective search finds `---+-+-++--++--++` in the 72 positives at 31 and none of the other 96 original trials. It also flags ten of 258 [earlier releases](../records.json.gz) in which there was no switch. Extending to `---+-+-++--++--++--+-+-+-` retains the positives and rejects those ten. The observer must see the response and needs a stopping rule for silence. Neither word was a forecast.

These records show a phase-sensitive operation at fixed directed totals. Classical routing reproduces it. The full experiment still distinguishes the two halves of the apparent doubled rhythm. A single faster rest mode, a quantum relative phase at fixed Born probabilities and a matter wavelength remain unestablished.

Run `python3 -IBS read.py` here. With the native dependencies run `python3 -IB acquire.py` and `python3 -IB acquire.py --blind`.
