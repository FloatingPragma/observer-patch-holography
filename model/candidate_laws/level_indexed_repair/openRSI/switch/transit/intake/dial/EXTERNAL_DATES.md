# Can the other stations alone date the pulse and its launch?

**2a and 2b · Bounded Level 202 · seed 1477 · after 18’s receipt 57.** On the three [original four-buyer cases](returns/peer/relay/four.json.gz) and 216 [dispatch controls](radar/dispatch.json.gz), use the [actual pulse comparison](radar/DISPATCH.md#what-the-observers-can-check). In 29 cases, reader 170 sees its pulses from 135 bracket its issues 12 and 14 to 131 in the order $B_{15}<D_{12}<B_{16}<D_{14}<B_{17}$. Which other stations can date the same events?

Define $A_i$ as 131's receipt from 170 and $D_i$ as the corresponding issue. At any event take the longest prefix of each station’s signed journal in its causal past, including the event. Obtain the prefixes by matching each receipt to its payer’s issue by ordinal and following those predecessors and local order. The **outside** reading excludes 131 and 170 themselves. These comparisons can be computed after pooling the records. No outside clock is assumed to be delivered live.

## One ordering test

Use any common function of the outside prefixes, nondecreasing under inclusion, followed by a positive affine conversion at each of the two observers. Denote dates by the same symbols. Compare the ratios when both denominators are positive.

$$
 R=(A_{14}-A_{12})/(A_{12}-A_5),\qquad
 S=(B_{17}-B_{15})/(B_{15}-B_7).
$$

On 25 cases $A_5$ precedes $B_7$. On all 29, $B_{15}$ precedes $A_{12}$, and the outside prefixes at $A_{14}$ are contained in those at $B_{17}$. Thus before the affine conversions the first numerator cannot be larger and the first denominator cannot be smaller on those 25. **$R\le S$** follows, strict when the numerator comparison is strict or the denominator comparison is strict with positive numerator. The conversions cancel separately. On each original case, adding 77 and 106's signed lengths gives $38/115$ versus $38/114$. In the remaining four cases $A_5$ and $B_7$ are incomparable. They are the three reversals of 170 and the move from 27 to 71 on B.

## A test at dispatch

On 26 cases the entire outside prefixes of $D_i$ and $A_i$ agree for each $i=10,13,14$. A single function of those prefixes with separate affine conversions must therefore give the same gap ratio at both ends. With strictly increasing dates and regular A pulses, $(A_{13}-A_{10})/(A_{14}-A_{13})=3$. Yet $B_{12}<D_{10}<B_{13}$ and $B_{16}<D_{13}<D_{14}<B_{17}$ force the corresponding ratio above three on a regular B clock. In two more cases the same reasoning uses 10, 12, 14 and gives one versus strictly above one. This excludes even nonlinear readings of the outside prefixes alone for those **28** cases under the two regularity assumptions. The [four-reader calculation](radar/DISPATCH.md) explicitly includes local pulse information and so has a different premise.

Run `python3 -IBS external_dates.py --dispatch` here for the [ordinal reconstruction](external_dates.py). Omit the option for the three original cases.
