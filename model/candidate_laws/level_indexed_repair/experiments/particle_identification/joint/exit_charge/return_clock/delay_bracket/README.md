# Timing the first forwarding wait on the signed return

The middle observer can enclose its receipt of a signed increment and its first onward issue between two receipts from an independent neighbour. One science grant suffices. The increment measures +⅓ through observer 33358336 and −⅓ through observer 32674305 on the existing signed-work scale. The clock experiment bounds the forwarding wait by one marker interval on the receiver. A delayed acknowledgment also encloses the passage between two events on the same payer. Giving that interval a physical duration still requires calibration. [Original returns and meter](../README.md) · [Local record protocol](PLAN.md)

## Outer marks around an unaided passage

Each row names the stations whose two-ended journals record the first three transfers. The third transfer returns to the middle or diverts to the tip’s outside neighbour, depending on the tip’s initial door.

| Signed reading | Source | Middle | Tip | Independent marker payer |
| --- | ---: | ---: | ---: | ---: |
| +⅓ | 32670721 | 33358336 | 33363969 | 33358343 |
| −⅓ | 33360896 | 32674305 | 32676864 | 32674310 |

Start with a vacancy at the middle. The payer receives a unit from its own neighbour and sends its first mark into that vacancy. After clearance, each of the six ring stations has its ordinary resident and guide door. The marker payer now has one resident. Admit one unit at the source. The ordinary repair runs through the first three science transfers. The laboratory then funds another turn by the marker payer, which delivers its second mark to the middle. The same preparation with the source omitted produces zero science transfers.

After each science transfer, observers on disposable copies pay tasks at all twelve ring and catcher stations. Following the difference from the prepared baseline, the entire signed reading is at the source, then the middle, then the tip. Each of these stations can pay one further task while it holds the increment. All three science tickets match the original return or diversion in sender, recipient, door, payload and bilateral ordinal. On the return the reading reappears at the middle. On diversion the records price a signed remainder of −2s at the tip and 3s at the outside catcher, for initial reading s. The outside catcher holds a single resident and can pay zero further tasks there. [Native acquisition](outer_acquire.py) · [Bilateral records and price panels](outer-books.json.gz) · [Independent reader](outer_read.py)

The payer issues the marks on its personal receipt counts 1 and 2. The middle receives the first mark on its count 1, receives the science ticket on 2, and issues its onward ticket still on 2. On the return it receives the closing mark on 4. On diversion it receives the closing mark on 3. On the blank it receives that mark on 2. The two science events are distinct entries even when their receipt counts agree. Free evolution and the dark control establish which work paid for this passage.

Let W be the time from the middle receiving the first science ticket to issuing the second. In any timing description respecting the middle’s ordered entries, W lies between zero and the interval **between the two marker arrivals at the middle**. Suppose the physical interval between their emissions, expressed in the receiver’s timing model, is T and the difference in same-link transit delays has magnitude at most δ. Then **0 ≤ W ≤ T + δ**. A common time origin is unnecessary. The two receipt counts at the payer establish their order. Their conversion to T and the bound δ remain open. The initial vacancy and prefill change the opening history. A numerical bound on W for the earlier unmarked return would also need a timing comparison between those preparations. [Finite implication](DelayBracket.lean)

## Both marks acknowledged on the pilot's own clock

The independent payer can time a round trip with its own two records. After the opening mark, the apparatus waits until the free third science payment completes, or the source-off bank clears. It checks the middle’s journal for the actual receipt from the payer. Only then may the middle issue through its native rotating doors until a payment reaches the payer. The closing mark gets its own receipt-triggered reply. This mounting supplies the gates and any additional task funding.

The payer issues the opening mark on credit **1** and receives its first acknowledgment on **2**. It issues the closing mark on **3** and receives its second acknowledgment on **4**. In all four source-on paths the records establish the chain

**opening mark issued → middle receives it → middle receives science → middle forwards science → middle sends acknowledgment → payer receives acknowledgment.**

Let D be elapsed time on the payer between the first issuance and the first acknowledgment. In a reconstruction assigning the stationary middle and payer a common duration unit and rate, the chain gives **0 ≤ W ≤ D**. The pilot’s personal zero is arbitrary. Delay variation along the signalling link drops out because both endpoints used to measure D are at the payer. Assigning a known duration to its credits 1→2 remains open. This pair supplies an upper bound only. Both source-off controls also return the two replies. Those replies identify the enclosing events, while the mobile signed reading comes from the separately priced science prefix. [Round-trip implication](DelayBracket.lean) · [Native two-ended books and complete panels](roundtrips.json.gz) · [Independent crossed comparison](roundtrips.py)

We crossed source on/off with the clock payer on/off, on both the intact and diverted paths for each sign. With the clock off, we prepare the residents and doors that its opening mark would have left at release. Every one of the twelve priced stocks and ready doors agrees between the matched pilot-on and pilot-off arms at release and at all three science tickets. Omitting the source leaves the science arm quiet. The first acknowledgment costs **zero** further grants after an intact return, **one** after diversion and **two** with the source off. The closing acknowledgment costs two in each case. On the blank, the first acknowledgment program pays the tip as an intermediate turn after clearance. The saved phase and grant records distinguish that ticket from a science release.

**An acknowledgment before launch would consume the first science ticket.** On both original middles the three ready doors are tip, pilot and source, in that order. After the opening mark the middle has one resident and can pay zero tasks. Providing funds would first pay the tip on its door 0, ordinal 1. The original science issue itself requires that very ticket. Any causally triggered indirect reply would likewise have to start with an outward event from the middle. Thus an early acknowledgment on the same observer cannot preserve its ordinary first issue. The delayed replies above preserve all three original science tickets. A different receiver used solely for acknowledgments would need a new comparison linking its receipt to the middle’s.

## What goes wrong with a mark inside the wait?

A second series starts with the ordinary resident already at the middle. Four marks from the same payer arrive in the order M₁, science receipt, M₂, M₃, science issue, M₄ on the middle’s notebook. This supplies both a lower and an upper bracket there. The control exposes a cost.

| Preparation | Science receipt and issue on middle receipt count | Further payable tasks at middle immediately after issue attempt |
| --- | --- | ---: |
| Original, no marks | 1, 1 | 0 |
| Four marks after science issue | 1, 1 | 0 |
| Four marks enclosing science | 2, 4 | 3 |
| Same enclosing marks, source omitted | No science receipt; same onward ticket issued on 3 | 2 |
| Source and marks both omitted | No receipt or onward issue | 0 |

In the enclosing arm the original bilateral science ticket identities survive, but the pilot alone can now pay the same onward ticket. If successive emissions have a common period T (three gaps across the four marks), and the variation between the relevant same-link delays is bounded by δ, the measured ordering gives **max(0, T − δ) ≤ W ≤ 3T + δ** on that funded arm. For irregular spacing replace the lower T by the interval between emissions 2 and 3, and the upper 3T by the interval between emissions 1 and 4. Even perfectly dated arrivals at 1, 2, 3 and 4 allow W = 1.5 and W = 2.5. [Source, late-pilot and price controls](books.json.gz) · [Record and timing checks](read.py)

In the bare return, the science receipt and onward issue are consecutive both locally and in the certified causal interval. For a concrete timing ambiguity, fix the middle’s first receipt at 0, its subsequent return receipt at 2 and both middle–tip transit times at 0.1. Middle waits 0.1 and 1.7 each fit, with a different tip wait before the same return issue. Every strictly positive middle wait below 1.8 fits these endpoints. Narrower physical timing requires another comparison on that preparation. OW-03 frequency rigidity, speed, momentum and the recoil prediction for OW-02 stay open here.

## Reproduce

From this directory, use the candidate’s Python environment with NumPy to run the two acquisitions. They re-run the bounded Level 202 preparation at physical collar widths 3 and 6 and compare their records with the committed archives. The independent readers require only the Python standard library.

```sh
python -IB acquire.py
python -IB outer_acquire.py
python -IB outer_acquire.py --roundtrips
python -IBS read.py
python -IBS outer_read.py
python -IBS roundtrips.py
```

To check the three timing bounds, run `lake env lean /absolute/path/to/DelayBracket.lean` from RER’s `Lean/` directory.

The two stations also exchange roles. Each encloses the other’s forwarding wait on its own receipts. [Continuing experiment](reciprocal/README.md)
