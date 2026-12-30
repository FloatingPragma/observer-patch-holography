# Same receipt counts, zero to two bits

Observer Z buys a report from two writers. Each writer can tell which of two preparations took place if its donor gets a job early. Give that donor the same job late and the distinction disappears. **Before Z buys the answers, each station receives the same number of payments across all cases at a given width.** The writers read the order in which they receive and pay.

## 2a · What the writers can tell Z

Use the [two ordinary payments](../README.md) on a bounded region of Level 202. Each of two exposures admits six grants, three on each side. On a side, 1 means that a donor pays three neighbours and 0 means that the three neighbours get the grants directly. The second exposure reverses both choices. The question is which pair came first. Each donor gets a separate one-grant job either before both exposures (E) or after both (L). Choose the two job times independently.

Writers 25 and …39576089 each read the answer on their own second receipt. Both receipts come from the corresponding donor and carry zero payload. A writer reports 1 if the receipts come together and 0 if it pays between them. The apparatus keeps its original marks and supplies the funding and order of admissions.

| Left and right jobs | Writers who distinguish inputs | Reports at Z for 00, 01, 10, 11 | Bits for four equal inputs | Bits for 00 and 11 equally often |
|---|---|---|---:|---:|
| EE | Both | 00, 01, 10, 11 | 2 | 1 |
| EL | 25 | 00, 00, 10, 10 | 1 | 1 |
| LE | …39576089 | 00, 01, 00, 01 | 1 | 1 |
| LL | Neither | 00, 00, 00, 00 | 0 | 0 |

The last two columns give the joint entropy of the reports with supplied weights on the same preparations. When both inputs agree, the second early writer adds zero information. With four equally likely inputs that writer adds one bit. The comparisons were chosen before acquisition without a separate plan commit. EE and LL reproduce the original controls.

## 2b · What stays the same

Z (…59364096) receives its original report by receipt 17. All six page selectors keep their original authors and date 3. At each fixed schedule, only the listed writers have different compact journals across the four inputs. This covers 101 active stations with boundary width 3 and 130 with width 5. A further check across all schedules finds the same counts of every incoming and outgoing byte at each station, including the payload. After priming, the two regions record 1,359 and 1,592 issues respectively through this comparison. Donors can distinguish their job timing from the order of their entries.

Z then buys both answers. Four stations get seven grants each to pick up the reports, and ten get seven each to deliver and acknowledge them, 98 grants in all. The acknowledgement arrives on Z's receipt 20, 21 or 22. Actual payments range from 35 to 71 on the narrower region and 29 to 65 on the wider one.

The [work survey](../../../../README.md) uses separate copies at receipt 17. Each of five buyers takes 96 grants per purchase. All 480 columns across three guide settings, four inputs, four job schedules and both widths match the original tapes byte for byte. This survey cannot tell how many writers distinguish the inputs. A gravity comparison needs an independent measurement of proper area at matched proper volume and a calibration of the source on those same records.

## One clock measures the association

A further comparison uses EE. Call the two answers X and Y. The paid
acknowledgement arrives at credit D = 20 + X + Y. So **(D − 21)² is
exactly the indicator that X and Y agree**. Across repeated preparations
Z can count the fraction of agreements from the dates alone, even if it
forgets which door supplied each answer. The paid relay encodes this
relation. A credit measures a receipt.

Give 00 and 11 weight t/2 each and 01 and 10 weight (1−t)/2 each, with
0 < t < 1. This is a supplied variation of the four weights. The mean
credit stays 21 and its variance is t. At either width the cost in
payments is a constant plus 15X + 21Y, so its mean also stays fixed.
With only one job early the date has the same distribution at every t.

The replay checks that each writer's entire compact word through the
survey branch distinguishes exactly its own reported bit. In EE all
single-station distributions therefore stay fixed while the joint
entropy of the compact words is ln 2 + h(t), where h is the binary
entropy in nats. At t = 1/4 its derivative is ln 3. In either mixed
schedule the derivative is zero.

At each fixed width and guide, the complete five survey columns at dose
96 are identical across **all** four inputs and all four schedules. Any
fixed area reader of those columns alone has derivative zero. If proper
volume is fixed and the EE joint entropy supplies the whole variation,
the stationary balance would have a residual of ln 3 nats per unit t at
1/4 for every such reader. An area term that balances it must instead
have slope −ln 3 in the same units. This excludes that combination of
premises on the stated record. An order-sensitive ruler, another entropy
term and a changing volume remain possible. [Stationarity hypothesis](../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

## Which later surveys could tell the inputs apart?

**On each width separately, every finite continuation by the same ordinary
grant batches after clearance gives identical additions to all compact
journals.** This holds at the branch with Z at receipt 17, before the
purchase of the answers. It includes the receipt numbers of the added
entries. Use the same service order and stay within the implementation's
capacity. The batches may depend on the added entries alone.

Here is a finite proof. A check in the native acquisition compares the
inputs to [ordinary service](../../../../../../../../../../../../../../../../../../service.c) across all 16 cases per width. Stocks,
next doors, marks, sent counts, receipt and issue counts, retained pages
and the other registers agree byte for byte. So do the next lane and the
count of empty visits. The number of past visits can differ. It enters
service only through its parity. This is a check of the computation.

[Admitting the same grants](../../../../../../../../../../../../../../../../../../continuation.py) adds the same amounts. At each
half-visit the same stations pay through the same doors with the same
marks. The recipients process the same incoming messages in the same
order. This appends equal bytes at equal local dates and preserves every
equality used at the next half-visit. The old compact words are copied
when space is reserved. Service never reads their contents to decide the
next transfer. Induction through clearance and over batches proves the
claim.

A detector can distinguish the inputs by consulting those old words.
The paid comparison above does precisely this when the writer chooses
how many messages to send. A survey restricted to later ordinary
payments cannot acquire that distinction by increasing the dose.

Run `python3 -ISB run.py` here to check the [books](jobs.json.gz). With NumPy and the simulator prerequisites, `python3 -IB run.py --acquire` repeats the preparations and checks the decompressed archive byte for byte. [Acquisition and reader](run.py)
