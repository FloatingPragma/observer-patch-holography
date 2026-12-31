# Two early receipts predict work in the same release

At **65157** two receipts from **65180** tell the sender whether a second payer will alternate at 65180, and on which turn. The same test works at three more readers. In **five of 96** preparations the companion alternates. In those five, reversing intake priority changes the intervals between primary marks at 65180 from **3, 3** local credits to **2, 4** or **4, 2**. The two intervals together still take **six** credits at each of three stations. This comparison uses receipt counts alone.

These are two bounded Level 202 preparations of level-indexed repair v0.1. On the whole Level 5 sphere the prediction holds for a shorter interval. The final law remains open. [Plan and selection](PASSIVE_PLAN.md) · [Native releases](passive_run.py) · [Settled records](passive.json.gz) · [Reader](passive.py)

## 1 · What changed in the apparatus?

Use the [96 openings](RIM.md) with six spendable units in the central circuit of the third six-stripe preparation. Replace the template source marks with four distinct native bits at the exterior stations below. From release through settlement no further operation is requested. Repeat each opening with all marks removed. Across all **166** monitored stations the labelled records, stripped of the marks, reproduce the unmarked records byte for byte. Reversing intake priority reverses the order within each intake and renumbers its slots. Every outgoing word and its payload survives.

Run both priorities on the complete Level 5 sphere and on both Level 202 patches with opposite scans. These are **576 marked releases and 576 controls**. The patches repeat the same designs. The counts give exact coverage of these preparations, with no sampling inference.

## 2a · Each reader uses two answers

Take the second and third payments from the listed payer on the reader's own book. Ask whether the first source mark is present on the second payment and the second mark on the third. The first two readers reverse their answers as fixed in the [plan](PASSIVE_PLAN.md). They share a payer.

| Level 202 reader | Payer | Source pair | Level 5 reader, payer and sources |
|---|---|---|---|
| 65248 | 65161 | 64772, 64768 | 1618, 1997, 2026, 2028 |
| 64784 | 65161 | 64772, 64768 | 2008, 1997, 2026, 2028 |
| 65158 | 65157 | 65266, 65268 | 2046, 2045, 1576, 1578 |
| 65157 | 65180 | 65266, 65268 | 2045, 2034, 1576, 1578 |

Call the receipts at 65180 from 65157 the primary marks. The companion is 65183. Use 2034, 2045 and 2039 on Level 5. Answers **01** predict a companion at even primary marks, **10** at odd marks. Equal answers predict constant presence or absence. In that case the fourth mark sets the value. At every reader all four answer pairs occur. Keeping either answer alone confuses a switch with a constant. Taking local credits four and seven instead of selecting the payer gives five classification errors at 65248 on each ordinary Level 202 panel and five at 65157 on each reversed panel.

## 2b · Who can predict what?

Match issues to receipts by payer, recipient, ordinal and payload. Trace each local decision through the earlier contacts of the sender before it issues primary payment four. Both 65158 and 65157 have answered by then. All four decisions occur in the recorded causal past of issue six on 71 openings and by issue seven on the remaining 25. This gives precedence inside the panel. It does not show that the decisions themselves were transmitted.

| Prediction | Starts | Companion at marks 4 to 9 on both Level 202 panels |
|---|---:|---|
| Constant, fourth absent | 54 | 000000 |
| Constant, fourth present | 37 | 111111 |
| Even | 3 | 101010 |
| Odd | 2 | 010101 |

With either priority each presence pays for **two** subsequent issues at 65180, each absence for **one**. The reader checks the recipients' matching records. The forecast and the outcomes belong to the same history. The [earlier purchase test](RIM.md) used copies. On the Level 5 calibration the forecasts hold through mark seven. **15** fail first at eight and **7** more at nine. The remaining **74** hold through nine.

### Which clock comparison survives?

A further count on the recorded books gives a direct check. Count receipts at 65157 between successive payments from 64130, and at 65158 between those from 65157. Both gaps are three local credits from marks three through nine. At 65180 let b(k) be one when the companion pays in the intake at mark k and zero otherwise. The last receipt in that intake comes b(k) credits after the primary mark when the companion has later priority, and zero credits after it otherwise. The records give three credits between successive intake closures. Subtract the endpoint offsets. With later companion priority the primary gap is

    3 + b(k) − b(k+1).

So the two-gap total is six whenever b(k) equals b(k+2). The reader checks every such window including the first at mark three. On both Level 202 panels all five windows agree under both priorities. On Level 5 with the companion later, **15** totals starting at six and **20** starting at seven differ from six. With the companion first all totals stay at six even when the work prediction fails. Counting six by itself cannot identify the alternating response.

The [exterior return comparison](TRANSFER.md) asks more. Follow the return from 64130 through 65157, 65158, 65157 and 64130 back to 65157, including the two links to the primary marks. The passage signatures including payloads and two previous local turns repeat for intervals starting at six through nine in all openings, and from five in 40. Equal durations would follow if equal signatures imply equal delays. A return can repeat while the local workload changes on Level 5. Neither the repeated path nor the credit total establishes a proper duration or a particle rest energy.

Run `python -IBS passive.py` here. With the native dependencies run `python -IB passive_run.py` to repeat the marked and unmarked experiments. The decompressed archive has SHA-256 `c0e50e01b434d65c7da5ed02605a6d525a0bfe770b646c14329fcb16cd686535`.
