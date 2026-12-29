# One observer times a free path through both landmarks

The observer whose name ends **788144** sends a pulse that visits B and C and returns on its **next receipt**. Every step uses ordinary unrestricted settlement. The observer's clock advances from receipt 26 to receipt 27. At the other observer, ending **788032**, a signal launched separately from either landmark can arrive, but none of its 24 return trials visits a landmark. These are two different prepared banks. [Registered reverse test](RADAR_PLAN.md) · [Paid journals](radar.json.gz)

### Hear each landmark first

The source homes are A = 7, B = 25 and C ending 788037. The near observer is C + 107 and the far observer is C − 5. Each release starts from a fresh copy. A single grant goes to the named emitter and all freely enabled payments run to clearance. Adding a supplied marker only at the emitter gives exactly the same route as the unmarked control. Giving B and C different markers and then exchanging their assigned markers verifies what the receiver can read in its own notebook.

| Receiver and opening | B emits | C emits |
|---|---|---|
| Near, AC after four exterior sweeps | Near's receipt 6, at paid edge 13 | Near's receipt 6 on a separate copy, at edge 15 |
| Far, AB after 18 grants from exterior caller ending 576078 | Far's receipts 1 and 2, at paid edges 11 and 25 | The same two receipt dates and edge counts on a separate copy |

On the near opening both markers arrive from the same neighbour, ending 788151. Neither signal subsequently reaches its emitter. On the far opening the two immediate payers are the home ending 364097 and home 1. Both flights subsequently revisit their respective emitter. The two listeners never both receive a mark on a single enrolled outward release. Each can identify both sources on separate copies of *its own* positive bank. No cross-observer synchronization is needed. The complete reading includes the untouched opening, five exterior sweeps, seven checkpoints from two separate caller programmes, a vacant control and positive tests at both detectors. [Initial test](PLAN.md) · [Sweep records](books.json.gz) · [Caller checkpoints](prefixes.json.gz)

### Send from the listener and look for a return

Admit 24 successive grants at each receiver, waiting for ordinary clearance between admissions. For each measured release we mark the listener, B and C on a fresh diagnostic copy. The actual grants, paying homes, payees and local clock intervals also repeat with the two landmark markers exchanged and with no labels at all. Each route is a single surplus followed from both ends of each payment. The table selects excursions between consecutive receipts at the near observer. Edge numbering starts with that admission's first payment.

| Admission | Last departure window at near | Landmark encounters (edge numbers) | Next receipt at near |
|---|---|---|---|
| 2 | After receipt 7, reached at edge 18 | B at 49 and 57 | 8, at edge 92, carrying B |
| 6 | After receipt 13, reached at edge 30 | B at 39, C at 41, then several revisits | 14, at edge 68, carrying B and C |
| 16 | After receipt 26, before edge 1 | B at 27 and 49, C at 55 and 65, B again at 67 | 27, at edge 76, carrying B and C |

For admission 16 there is no earlier return to near. B records its first encounter at local receipt 15 from 12. C records its first encounter at its own receipt 15 from 2. Near receives from the home ending 788105. The first visits divide the closed route into **27, 28 and 21 paid contacts**. The contact counts establish the path; the single near receipt interval dates the whole loop. The release continues after that return. At near, 17 of 24 admissions return at least once, six reach B, five reach C and three return a freshly acquired landmark mark. At far, 13 admissions return at least once and none encounters B or C. With persistent labels left on the near apparatus, 17 admissions appear to return a landmark mark. Fresh marker siblings and the complete paid path distinguish the three current encounters from earlier exposures.

**A conditional distance bound.** If W, B and C are stationary in one flat reconstruction where W's elapsed proper time gives the frame interval and signal speed is at most c, their three separations sum to at most c times W's interval 26→27. The actual departure is inside that interval. Waiting and detours preserve the upper bound. Each side is then individually bounded by half that value. There is no measured propagation speed, absolute duration, lower distance bound or equality with a shortest optical path here.

### What happened to the source work?

On the original AB opening one extra grant pays a new local job at A or B and two are needed at C. On AC those prices are **1, 2, 1**. On *both* driven positive banks the three prices are **1, 1, 1** at the start of admissions 1, 2, 6 and 16. Each price includes a separately witnessed payment to the home's next payee. The echo therefore times a loop after the source vacancies have filled. It cannot serve as evidence of a range response to moving a still-localized unit from B to C. [Independent price receipts](prices.json.gz) · [Undisturbed source census](../README.md)

Run `python3 -IBS read.py` to verify the archives. Native replays are `python3 -IB acquire.py`, `python3 -IB prefixes.py`, `python3 -IB radar.py` and `python3 -IB radar.py --prices`. Both collar widths 14 and 18 reproduce the complete evidence. [Paid path decoder](read.py)
