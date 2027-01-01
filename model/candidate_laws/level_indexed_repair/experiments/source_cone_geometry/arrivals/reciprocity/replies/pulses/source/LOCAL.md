# Can late readers measure an interval without knowing the launch?

**Yes, on three steadily supplied paths.** Each clock takes one paid direction from each of five local books. Two such readings determine the number of reference payments between calls, up to 143. The first call can be anywhere on the periodic part. No initial hands, opening grants or retained count since launch enter the decoder. A gap of 144 looks like zero.

This is level-indexed repair v0.1. The final law remains open. [Plan](LOCAL_PLAN.md) · [Openings and supplies](THREE.md) · [Local reader](local.py) · [Changes of preparation](changes.py)

[When the measured comparisons force uniform steps](SHAPE.md)

## 2a · Assemble one reading

| Caller | Sites in order of reading | Far receiver |
|---|---|---|
| 520 | 273, 368, 329, 560, 567 | 562 |
| 284 | 275, 524, 527, 522, 539 | 532 |
| 370 | 277, 282, 267, 356, 381 | 382 |

Start with a call, the caller's payment to the first site. At the intake carrying the call take the first paid direction of the following dispatch. Continue to the next site at the intake reached by that dispatch. The five stations assemble a reading along a path. No assumption of simultaneous readings is needed.

**What if the payment along the path is missing?** Find the last dispatch at or before this one that paid the next station. Match the actual ticket in the next book. Advance there by the number of intakes stepped back here. Every station has at least one steady external payer in the exposure. Hence each visit receives at least one payment and makes at least one issue, and every three successive dispatches use each door. At most two steps back suffice. The actual readings used 231,922 direct matches and 41,258 matches one step back. The intake boundaries and matched ticket numbers are needed to select the five directions. Only the directions enter the lookup.

## 1 · Why the reading dates a call

Compute one cycle of the [local rule](../period.py) with the given cyclic doors and all outside working inputs present. At any first-site visit, the immediate path correspondence reads the five directions at offsets 0, 1, 1, 2 and 2 in that table. The two lanes alternate. Passing from the later lane to the earlier one advances the table row. Stepping back and then forward preserves the offset.

The [finite check](../../../../../../../test_phase_source.py) finds **144 distinct words** of five directions in a period, even reversing the cyclic order independently at each site in the table. Four directions have at most 81 possible readings. Five are therefore necessary within this class of three-valued readings. The test of other orders is a rule calculation. The settled openings use their actual contacts.

The [entry check](THREE.md) ensures that the tested calls reach the same orbit by their first reading. A choice of the table's first row shifts every index together. Subtract the indices modulo 144. This cancels the origin, including any fixed phase displacement from the unknown opening grants. Identifying a full duration from the residue requires the stated bound on the gap.

## 2b · Compare three clocks and test their predictions

In each of the 157 complete openings take calls 70 through 214 at each caller. Measured from call 70 the clocks recover **67,824** gaps from zero to 143. The 471 gaps of 144 all repeat. These are overlapping intervals.

Match the intake at 370 just before its call. Follow the immediate tickets through 375 and along each of the [two routes](three_design.py). Use the calls made after the corresponding intakes at 520 and 284. There are 138 triples within the enrolled ranges on each opening. Subtract each clock's first position. The second triple gives one increment on each, fixing the affine transfer on this range. **All 21,352 later triples** give equal increments without another adjustment. The three clocks read different paths. They share the supply guarantees and the rule linking the appointments. These are comparisons of material readings on related events.

From each five-letter word ask what will reach the caller and the far receiver between their own successive payments to the path, 3 through 42 positions ahead. The last sampling site contributes at offset 2. Check both receivers' own books. The forecasts match all 5,463,600 binary outcomes. Advancing the inferred phase by one gives 2,124,676 wrong bits. It changes every near forecast, while 48,846 of the 68,295 far windows agree with both phases. Many far windows contain no omission.

The source control which made an [appointment appear earlier](THREE.md) still gives correct intervals. It shifts both readings together. This is the difference between finding an origin and measuring a gap. Scaling the physical durations of all reference payments together would leave this comparison unchanged. The records alone do not turn a payment into a unit of proper time.

## 2a · What changes with the preparation?

A separate test keeps the same initial directions in two openings and moves **one opening grant** from x to y, preserving the total. There can be a common second grant. Compare the three [head intercepts](THREE.md) at the two appointments. Multiply each intercept difference by 55 modulo 144. For each path i this gives

\[
      D_i=k+w_i(x)-w_i(y)\pmod {144},
\]

where k is the difference of the two appointment numbers and the weight is zero off that path. The commissioning phases and route offsets cancel. On a single unchanged opening the same calculation recovers the gap. A shift to a different opening measures a difference of positions in two preparations.

**Uniqueness.** Two proposed moves giving the same differences would have lead vectors differing by a constant modulo 144. In their difference there are at most two positive and two negative weights. If the constant is nonzero, exchange the proposals to take its representative c between 1 and 72. At least one of the three entries must be negative since there are at most two positive terms. That entry must be \(c-144\), needing both negative weights since each is at most 55. Each remaining entry then needs one positive weight equal to c. This would express 144 as a sum of three weights, excluded by the [three-path calculation](THREE.md). Thus the constant vanishes. All individual leads have absolute value at most 55. Different paths identify the two sites by sign and weight. On one path a positive difference ending at weight h exceeds the preceding weight because h exceeds twice that weight. It identifies the larger term and hence the smaller one. A zero lead says only that there was no net change.

The reader checks all 210 different ordered locations. Across the two cohorts it recovers 158,766 paired comparisons and 7,379 within-opening comparisons. Without conservation there is a measured tie. Removing a unit at each of the first two heads gives the same differences as adding one at the third head and comparing one ticket later. There are 46 such pairs.

An actual transfer inside one path advances the sender's hand. Its contribution to the [weighted account](README.md) cancels the change of holdings. The paired openings do not demonstrate the flight of a particle between the two sites.

Run `python -IBS local.py` and `python -IBS changes.py` here. Both read the pinned [three-clock acquisition](three_settle.py).
