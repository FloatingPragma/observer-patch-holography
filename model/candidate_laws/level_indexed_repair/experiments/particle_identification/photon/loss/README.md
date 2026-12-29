# Does a quiet detector count two emissions from 1940?

**Observer 162 distinguished one emission from two using only the presence of a receipt before a paid close.** With separately driven shutters on the two outgoing routes, its quiet fractions were **½ and ¼** for either single, and **¼ and 1/16** for the pair. Putting the same nominal loss at one shutter *after* the paths joined made two emissions look like one. Observer 160 independently recorded both incoming payments in that control. [Plan](PLAN.md) · [Bilateral notebooks](books.json.gz)

### Which emissions and which losses?

The first surplus travels from 1940 through 2035 to 417, then to 160. In a double exposure 1940 receives a new payment from 1947 and pays its next door toward 1943. That second flight passes 1606 and reaches 160 from 1601. In all pair exposures 1940’s book is `00 04 01`. The flights have 16 and 12 contacts when admitted. Apart from source and receiver their science paths are disjoint. The separate eight- and twenty-contact funding paths give the same result. The single on the second branch is calibrated by preparing 1940 facing 1943 and admitting its refuelling payment alone. [Earlier continuing-source calibration](../angular_aperture/work/README.md)

Both route gates and the common gate begin empty. Before launch each controller spends one unit, either charging its gate or paying a separate initially empty station. Station 422 opens 417 or pays 419. Station 1603 opens 1606 or pays 1624. Station 164 opens the common gate at 167 or pays 189. Each switch has a real paid receipt in both positions. When a route gate is closed, its own book records the incoming flight stopping there. Opening it allows exactly one forward payment. Changing either gate preserves the entire path and outcome on the other branch. The two positions therefore act per emission on this preparation.

On a separate copy 167 closes 160’s count with a positive marker. Receiver 160 sees precisely the surviving payers 417 and/or 1601 before that marker. For the binary reading give 160 one standard task grant after science clearance, allow one attempt at 160 and one at 167, then pay the independent close from 185. Observer 162 receives either **185 alone** on credit 1 or **167 followed by 185** on credits 1 and 2. The common comparison and closing payer stay fixed throughout.

| Enrollment | Quiet at per-emission miss ½ | Quiet at per-emission miss ¼ |
| --- | ---: | ---: |
| No source payment | 1 | 1 |
| First branch alone | ½ | ¼ |
| Second branch alone | ½ | ¼ |
| Both pulses from 1940 | ¼ | 1/16 |
| ⅓ empty, ⅔ double | ½ | 3/8 |
| Both pulses, loss only at common gate 167 | ½ | ¼ |

The first five rows keep the common gate open. Independent choices of the two branch shutters supply the attenuation. At miss chance ½ the four switch settings have equal weight; at ¼ their relative weights, from both closed to both open, are 1, 3, 3, 9. These are exact analysis weights on separately purchased physical settings. The loss probabilities and independence are supplied by enrollment. The sixth row holds both route gates open and applies that miss probability to the common gate. After merging, one or two arrivals enable the same threshold task; only its first payment to 167 can activate the priced 167→162 receipt. The raw pair agrees with the independent two-count capture at 160 in both common-gate positions.

### What the two quiet readings establish

For a common source ensemble with calibrated per-emission quiet probability $t^N$ at multiplicity $N$, the two readings give $Q(t)=\langle t^N\rangle$ and $Q(t^2)=\langle t^{2N}\rangle$. Equality $Q(t^2)=Q(t)^2$ makes $t^N$ constant, fixing the multiplicity when $0<t<1$. Both the single and the double discharge this premise on the two named routes. The held mixture agrees with one emission at the first setting and exceeds its second quiet fraction by **⅛**. If probabilities have errors, the finite theorem bounds the weight outside nominated multiplicity $n$ by $[Q(t^2)-2t^nQ(t)+t^{2n}]/[t^{2n}(1-t)^2]$, with measurement and calibration bounds propagated. [Finite loss theorem and its hypotheses](../../../../openwave/annihilation/quiet/README.md)

On the bounded roster of zero, one or two emitted units the reader also inverts both quiet fractions to recover all three multiplicity weights exactly. Swapping unequal miss chances on the two branches gives a further check of assignment. The contrast $4[Q(1/2,1/4)-Q(1/4,1/2)]$ is the first-only fraction minus the second-only fraction, as witnessed separately by 160. These conclusions concern actual paid emissions from the named source and the supplied distribution of shutters. To use them as photon statistics requires independent evidence that the counted emissions are quanta of the same radiation field and that loss acts per quantum across all occupied optical modes, including unresolved occupation of one mode. The common-gate control shows precisely how a single calibrating pulse could otherwise misidentify a pair.

Run `python3 -IBS read.py` for the standard-library reader and `python3 -IB acquire.py` for native reacquisition. All 64 source and shutter settings agree on physical Level 202 collars 15 and 16. Unvisited working sites are parked and receive no exterior grants.
