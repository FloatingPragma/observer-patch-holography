# Can an unmarked pair carry a distinction no payment count records?

**Yes on a prepared guide.** At Level 202 each of twelve successive observers can tell which end of a source took a detour. The first two entries of their own books suffice. With equal routes between detectors all twelve report the same answer. With unequal routes chosen to reverse the answer, all twelve report alternating answers. Both releases cost 380 payments. Even the counts broken down by payer and payee agree everywhere outside the source.

The [reversible timing bound](TIMING.md) requires at least eight arrivals for the eight stopped answers and 24 for the full frame. It also limits which colour operations timing alone can support.

This is level-indexed repair v0.1. The final law remains open. The apparatus supplies the guides, opening and routing convention. We measure the order of payments. A difference in arrival separation explains the entire binary response. The experiment establishes neither an electric charge nor a proper time.

[Through one common inlet](INLET.md), the entire inlet book agrees between settings, yet twelve later observers distinguish them. Rebalancing the paths reverses the reading at the same price.

[Two fresh readers can recover one capture date](PAGES.md) even when every new compact entry agrees. [Command order](ORDER.md) can disappear from all local histories. [Three grants](THREE.md) suffice for neighbours to recover every order. A [bound on fixed grants](FIXED.md) explains why that distinction matters for a later probe.

[Two stopped commands](CHAMBER.md) can implement every permutation of 24 readings. A single reading loses the odd doublet. Two readings can recover it under a supplied choice of commands.

Can more than two units carry the rest of the setting? [Two panels read all 320 openings](FAN.md). A [test on five reports](SIGN.md) distinguishes two kinds of sign.

[Predictions](PLAN.md) · [Layout](layout.py) · [Trials](panel.py) · [Native acquisition](acquire.py) · [Books](books.json.gz) · [Scalar replay](read.py) · [Limit of any fixed two-input guide](BOUND.md)

## 2a · What the detector sees

Observer 3568155 receives twice before issuing on opening 001002. On 002001 it receives and issues before the next receipt. Write RR and RI for the two prefixes. The detector discards all addresses and directions. It reads two events on its own journal. No pilot, payload, vote or further grant enters the release. Both observers at the end receive exactly once. They cannot distinguish the two openings from their own books.

In order along the guide the Level 202 detectors are 3568155, 3541505, 3541629, 3542001, 3541947, 3542913, 3543037, 3542889, 3542811, 3347969, 3348093 and 3348465. The sources are 3568208 and 3568529 and the final receivers are 3348470 and 3348431. Addresses identify working registers. The [layout](layout.py) and [anchors](panel.py) specify every register at the other levels.

## 2b · What observers can compare

A comparison uses the same release and the same guide. Each I link preserves the report and each X link interchanges RR and RI. Count the X links from one observer to another to predict the other's answer. For the two opposed openings each detector's full book differs. Outside the source all other books agree byte for byte.

| Level | Detectors | I/X guides | Single T guides | Runs including controls and both priorities |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 4 | 8 | 3 | 120 |
| 3 | 6 | 32 | 5 | 328 |
| 4 | 6 | 9 | 5 | 144 |
| 5 | 6 | 9 | 5 | 144 |
| 202 | 12 | 15 | 11 | 240 |

On 146 guide and priority combinations, all 1,024 detector comparisons of the two opposed releases match the prediction. These are exact checks on a selected panel of intact books. They give no independent sampling error estimate.

* Remove either surplus. In all 160 such releases every detector has just RI. That prefix alone cannot certify that two units travelled. A third event distinguishes these controls from the two-unit trials.
* Give both ends the detour or give neither the detour. This changes the cost by four payments. Every book outside the source stays identical between the two runs, including on T guides.
* Insert T. In all 58 comparisons the first detector after T reports RI for both opposed settings. **Its first payer still differs.** Thus erasure of the entire book at that detector would be false. Every subsequent book agrees. If T is last there are only the end receivers left to compare.

## 1 · Why the signal travels

Number a source hexagon from 0 to 5. At each worker the cyclic order is predecessor, successor, exterior. One extra at 2 or 5 can leave directly or take a two-payment return before leaving. Let $a,b$ indicate these two detours. The first paths cost 8 and 10 payments from the respective workers to corners 0 and 1 of the first receiving ring. Lane 1 starts one service half later. The routes inside the ring cost three payments from 0 via 5 and 4 to 3, and two from 1 via 2 to 3. Thus the second route reaches 3 later by

$$d=1+(10-8)+(2-3)+2(b-a)=2+2(b-a)$$

service halves. This is bookkeeping for the proof. Neither detector has access to that counter.

Corner 3 pays outside first, then back to 2, which next pays outside. If both units reach 3 together, they leave at its next visit. Otherwise the first leaves before the second arrives. Thus the outgoing separation at 3 is $x=|d|$. On the way to the next detector the return to 2 adds one payment and the shorter route inside the next ring removes one. For the two guide lengths $F,S$ the new separation is

$$x' = |x + S - F|.$$

I uses $(13,13)$, X uses $(15,11)$ and T uses $(13,11)$. The detector reads RR exactly at zero. I keeps 0 and 4, X exchanges them and T takes both to 2. At T the two signed differences are opposite, which accounts for the surviving payer record.

Each receiving ring spends five payments to get to 3 and one on the return to 2. For $n$ rings add 18 on the initial paths, two per source detour, 26 per ordinary link, two fewer per T and two last catches. The result is $32n-6+2(a+b)-2\,\#T$.

## Reproduction

Run `python -IBS read.py` here. A scalar replay starts from the opening, visits the funded workers, orders the incoming receipts and compares every byte. Run `python -IB acquire.py` with NumPy and a C11 compiler to repeat the native releases. The archive SHA-256 is `b73d03b7a302820be99db5f95cdbd71ccff16369147f963718dfadc542480e46`.

Levels 2 through 5 use the complete spheres. At Level 202 use two collars of one and two contacts around all guide sites, with the physical neighbours and collector rule. Every entry lies inside the guide sites, both final vacancies fill in the paired trials and no payment goes to a collector. The exterior has one resident at each working register and receives nothing. By induction it makes no payments. Thus the bounded execution gives the same records as this preparation on the complete sphere. The second width checks the boundary. It adds no independent trial.
