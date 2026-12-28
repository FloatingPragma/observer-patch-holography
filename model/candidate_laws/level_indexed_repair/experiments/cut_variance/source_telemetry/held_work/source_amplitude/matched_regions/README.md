# Which area readings could balance the change in entropy?

On bounded Level 202 opening 1501, change how often four source placements occur. Every observer in the five-home region can pool its **entire local journal** with its neighbours there and get the same distribution as before. The eighteen-home region can do the same. The 55 homes within five working contacts of the shared 15–30 door can even pool their books across that door. Their distribution also stays fixed. Yet the way the two regional counts occur **together** changes. An area inferred solely from the 55-home survey cannot respond to this change on the registered histories. [Source preparation](../README.md) · [Exact record matches](readings.json)

| Opening | Increase exposure to | Decrease exposure to | Largest tested matching neighbourhood around 15–30 | First neighbourhood resolving all exposure weights together with the two regional histograms |
|---|---|---|---|---|
| 1499 | — | — | The eighteen-home group already distinguishes all 16 settings. | No transfer is hidden. |
| 1500 | 6, 15 | 7, 14 | 3 contacts, 24 homes | 4 contacts, 38 homes |
| 1501 | 0, 9 | 1, 8 | 5 contacts, 55 homes | 6 contacts, 78 homes |

**2a and 2b.** The numbers in the middle columns label laboratory preparations. Each region reads every byte contributed by its own members during clearance. Earlier local entries and clock origins are identical across settings of the same opening. A neighbourhood is grown by working contacts, without crossing an absorbing door. Its radius counts contacts. Pooling records gives an upper limit on the information available to a joint survey. A paid report changes which information actually reaches an observer. [Mounted exchange at 15 and 30](../parity_report/README.md)

## An entropy sign that survives finer local observations

Give setting \(m\) the positive reference probability \((1+\tfrac12s_m)/16\), with \(s_m=+1\) for an even combined count and \(-1\) otherwise. Along a new parameter \(\epsilon\), add \(\epsilon/2\) to **each** of the two even settings in the table and subtract \(\epsilon/2\) from each of the two odd ones. Both signs of a sufficiently small \(\epsilon\) are allowed. This is a change of exposures. Each observer still dates payments on its own receipt clock.

Suppose each region retains its measured count and any other distinctions it chooses from its own journal. Form the joint record from those two readouts. Their marginal distributions stay fixed because even their complete regional journal distributions do. The four settings occupy distinct joint cells in a two-by-two table. Let \(n_1,n_2\) count the original settings in each affected even cell and \(n_3,n_4\) those in the odd cells. Every member of each such cell has the same parity. At the reference, an even setting has three times the weight of an odd setting. Differentiating the Shannon entropy of the joint readout gives

\[
H'_U=-\ln 3-\tfrac12\ln R,\qquad R=\frac{n_1n_2}{n_3n_4}.
\]

One axis of the rectangle runs from an extreme count (zero or two) to one, and so does the other. There is one setting with both extreme counts, four with both counts equal to one, and two in each of the other two cells. Refinement can only reduce these multiplicities. Thus \(1/4\le R\le4\) and
\[
-\ln6\ \le H'_U\le\ -\ln(3/2).
\]
The bound applies even to a deterministic joint readout that further distinguishes settings within those count cells. Both bounds are attained on both openings by separate local choices. The replay enumerates every way to merge books into the four affected classes while preserving each region's count (4,096 choices on 1500 and 128 on 1501). It also checks full regional books and the count-only reading, both of which give \(H'_U=-\ln3\). The sign therefore survives the choice of additional local questions in this class. A journal with new signals from outside the two regions is a different experiment. [Decoder and enumeration](read_regions.py)

**Observers with noisy local detectors.** The sign also survives independent private readout noise on each side, provided each detector always retains its regional count and uses a fixed finite-output rule on its own record. For setting \(i\) the joint output distribution \(q_i\) then factors. Within its count cell let \(Q=\sum_j q_j\). The extra term \(e_i=\mathbb E_{q_i}\log(Q/q_i)\) lies in \([0,\ln n]\) for a cell containing \(n\) settings: the ratio is at least one, and Jensen's inequality gives the upper bound. The derivative contributed by that arm is its signed exposure change times \(-\ln p_i+H(q_i)-e_i\). The four conditional output entropies cancel because they add across the two sides and each local book distribution stays fixed. The same bound follows with \(e_i\) in place of the log multiplicities.

A joint detector can change the answer. Start with the two counts alone. Append an independent uniform label with \(N\) possible values in just one of the two increasing count cells, and use a constant label in every other cell. The derivative becomes \(-\ln3+\tfrac12\ln N\), zero for nine labels and positive for sixteen. This control specifies the detector and the extra records needed to reverse the sign.

## What the test can rule out about gravity

For one proposed geometric reconstruction, let each region’s assigned boundary area and volume be a fixed function of its own full record, and let the area of the common face be read from the matched neighbourhood. Every one of those **mean** readings has zero derivative along this transfer, for any fixed calibration. If the proper volumes add, and the union boundary area is the sum of the two regional areas less twice the common face area, the mean union volume and mean union area also have zero derivative. A union first law that applies to this fixed-mean-volume variation then has a residual of at least \(\ln(3/2)\) nats per unit \(\epsilon\), for every allowed joint readout and every constant positive area gain. Conversely, if the union balance holds with those regional boundary readings fixed, the face would have to satisfy \(2\eta A'_F=H'_U<0\). [Gluing identity and error allowances](../interface/README.md)

**When can the volumes match realization by realization?** Let the volumes assigned to the two A records be \(v_1,v_2\) and to the two B records \(w_1,w_2\). The increasing pair has union volumes \(v_1+w_1,v_2+w_2\); the decreasing pair has \(v_1+w_2,v_2+w_1\), up to relabelling. For these equally weighted pairs, the smallest possible worst discrepancy across the two pairings is \(\min(|v_1-v_2|,|w_1-w_2|)\). The means always agree. **One region with equal volume in its two records is sufficient for an exact realization-by-realization pairing, and is necessary in this comparison.** [Finite volume calculation](VolumeExchange.lean)

On opening 1501, region A actually gives the same exit door and internal path length for **every enrolled entrance** across all four preparations. Thus every fixed volume assignment based solely on that entire A survey gives \(v_1=v_2\). The B volumes can then be paired by identical B records. On 1500 both regional route maps change and each marginal distribution stays fixed. These outcomes separate an operationally matched volume from the open question of which measurements establish **proper** volume for a gravitational first law. [All entrance paths](routed_volume.py) · [Survey controls](../boundary_survey/README.md)

## Three local clocks test a proposed area ruler

In the same balanced union survey, observers 0, 1 and 6 can each measure a specified interval between two identified payments on **their own** clock. The direction of the finite response transfers without choosing any clock origins. Use the two increasing settings and the two decreasing settings from the first table. The derivative of a reading is half the sum in the former minus half the sum in the latter.

| Opening | (clock 0, clock 1, clock 6), increasing settings | Decreasing settings | Derivative of 0 × 1 | Derivative of 0 × 6 |
|---|---|---|---:|---:|
| 1500 | (2,1,2), (1,1,1) | (1,1,2), (2,1,1) | 0 | +½ |
| 1501 | (2,2,1), (1,3,1) | (1,2,1), (2,3,1) | −½ | 0 |

These products are in credit units squared. Replacing each interval by any fixed, strictly increasing length calibration preserves each nonzero sign: the contrast is plus or minus half the product of the two calibration increments. Any area assignment with a strictly positive weight on **each** of these two rectangular products therefore grows on 1500 and shrinks on 1501. If the entropy, volume and geometric gluing premises above hold on both preparations, the common face must shrink on both. No choice of positive gains in this family can fit that prediction. These recorded intervals still require independent identification as transverse spans and a measurement of their included angle. [Which payments each observer times](ROUTED_VOLUME.md) · [Local dates](routed.json)

**A positive control.** On 1501, observers 1 and 3 record respectively (8,6) or (9,5) fresh journal entries in the two increasing settings. They record (8,5) or (9,6) in the decreasing settings. Either observer alone sees the same distribution. Comparing their lengths distinguishes the two exposures. Their paired reading distinguishes histories that all 55 neighbourhood books, pooled together, fail to distinguish in distribution. The counts measure journal entries.

Run `python3 -I -S -B read_regions.py` here to verify the forty-eight archived clearings, the two regional matches, and the information added at the next ring.
