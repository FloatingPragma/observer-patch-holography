# Two source positions seen from the same boundary

A pulse of 96 grants enters the filled inner region at observer 0 or at its filled neighbour. Both sources are inside all three cuts. At each of the 57 crossing contacts, the two neighbours match each outgoing issue to the receipt with the same directed ordinal. Subtract inward from outward payments. On bounded Level 202 one contact records 29 outward and 24 inward payments on the central release, then 24 outward and 29 inward on the displaced release. The other contacts carry the difference. The integrated net remains 96. [Opening and measurements](../README.md) · [Archived receipts](../books.json.gz)

Can an inverse-square radial current on the reciprocal work ruler produce the signed readings? Give each detector its own positive area or efficiency. Keep that gain fixed under source relocation, and allow the displaced release any positive overall strength relative to the central one. The test concerns the finite pulse, using integrated counts through clearance. Its only time information is the signed order in the local books.

### What can the same boundary predict?

Each detector neighbour makes a separate purchase on a fresh copy of the common opening. Let D(u,s) be the number of debits at the central source s when u is the buyer, and let d be a different source. Predict the change in outward net current from the central to the displaced preparation as

$$[D(u,s)-D(u,d)-D(v,s)+D(v,d)]/3.$$

This predictor uses only the endpoint purchases. Its divisor comes from the three doors that each rotor pays in sequence. Replacing the source response by the reverse purchase is an empirical reciprocity test. In the original archive, all 684 differences agreed within two payments. They gave the correct sign for all 116 observed changes of magnitude greater than two.

Freeze the same formula, tolerance and thresholds before moving the source to the two other neighbours of observer 0. The measured reference arms reproduced their archived books exactly. The new 24 releases gave the following results across all six preparations. A prediction of zero change would miss the tolerance on every entry in the final column.

| Grants | Held edge comparisons | Largest error in payments | Correct signs where the change exceeds two |
|---|---:|---:|---:|
| 24 | 684 | 2 | 14 of 14 |
| 96 | 684 | 2 | 250 of 250 |

This gives a gain-free prediction for a change in emitted work through clearance. The measured two-payment accuracy covers these preparations. The comparisons use separate restored copies and require the same door seed and grant dose in the release and the purchases. Each directed net uses matched payment books. Converting it to a rate or a persistent gravitational source requires a separate measurement. [Held comparison](RECIPROCAL.md) · [New sources](neighbours.json.gz) · [Independent readout](reciprocal.py)

### Where the detector measures

Write u for the inner station of a crossing, v for the outer and s for the source. Obtain squared ranges from the two reciprocal purchases at the same 96-grant dose on the common opening. The displaced pulse itself supplies its source's purchase. Its total debit at each station enters the ruler. Its two separate directional payments enter the current. These readings therefore share data. The calculation tests their consistency. It assumes a straight segment of work length l joining u and v, with the detector normal along u→v. A fraction t of the way from u to v, the squared radius and twice the projection of the radius vector on the bond vector are

$$
R_t^2=(1-t)r_u^2+t r_v^2-t(1-t)l^2,\qquad D_t=r_v^2-r_u^2+(2t-1)l^2 .
$$

For a positive outward radial inverse-square current the signed factor per unit area and source strength is $H_s=D_t/(2l R_t^3)$. These identities need only the measured triangle for that source and contact. The reader checks its three squared sides and the projection inequality.

On roster edge 12→25, Level 202 seed 1477, placing the detector at v gives $D_1=221/288$ for the central source and $161/288$ for the displaced one. Both projections are outward. The signed counts are +5 and −5. Moving each measured net by up to one payment leaves their signs intact. Moving the detector along the bond changes the prediction. The two signs alone allow $163/384<t<223/384$, which includes the midpoint.

### The midpoint gives a second test

For midpoint detectors, compare only edges where both projected factors and both measured nets are positive, with each net greater than one. Let C and D be the two net counts. A tolerance of one **on each net** requires the source-strength ratio k to lie between

$$
\frac{D-1}{C+1}\frac{H_{\rm central}}{H_{\rm displaced}}
\quad\text{and}\quad
\frac{D+1}{C-1}\frac{H_{\rm central}}{H_{\rm displaced}} .
$$

The contact's individual positive area cancels. On the same seed, allowing that tolerance independently at every detector gives the following two requirements.

| Roster edge | Central net | Displaced net | Required k |
|---|---:|---:|---|
| 16→33 | 28 − 17 = 11 | 16 − 9 = 7 | Above 1.273 |
| 8→19 | 24 − 13 = 11 | 42 − 23 = 19 | Below 0.633 |

The intervals are disjoint on all six archived dose-96 preparations, with two seeds on each of complete Levels 2 and 3 and bounded Level 202. The reader compares squared bounds with exact rational arithmetic. The one-payment tolerance is a sensitivity test on exact counts.

This rules out two specified detector placements for interpreting these pulse currents. Allowing a separate location along each contact admits both observed signs wherever they resolve above one payment. Those placements would need independent calibration and an amplitude test. OW-26 requires a persistent independently weighed source, physical ranges, and a prediction for freely released matter. [Gravity premises](../../../BALANCES.md)

Run `python3 -IBS read.py` for the bilateral counts and the two source projections. Run `python3 -IBS reciprocal.py` to check all 2,052 current forecasts and `python -IB acquire.py` in the simulation environment to replay the 24 held releases. [Projection reader](read.py) · [Native acquisition](acquire.py)
