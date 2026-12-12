# Controls and falsifiers (gate G3)

All controls below were computed before this package was assembled, or are recomputed by [headline.py](headline.py) from the same receipts. They are retrospective. The readings are exact rationals on sharp records. No sampling enters.

| Claim | Record that would falsify it | Executed control and outcome |
| --- | --- | --- |
| The inner aperture reads positive charge about both centres at every x in (0,1) | A shell profile whose weighted inner sum is zero or negative at some x | The inner sums are 1 − x (load) and x(1 − x)(2 − x) (contact), in thirds of e. [`both_apertures_positive`](../../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/Profile.lean) proves both positive on (0,1); `headline.py` checks the identities and the sign on 255 rational points. The complement aperture reads the negative, since the total is zero. |
| The second moment is −1/3 e in squared port ranges on both rules at both stations | A different sum of squared range times shell charge | Recomputed from the tag charges and cell ranges at the source and from the receiver's cut readings after the 58 bookings: −1/3 on both rules at both stations. |
| The sign belongs to this charge placement and is no property of a neutral total or of the occupied shape | The same sign on every placement of the charges on the same ports | All 28 placements of the two lower weak stocks among the eight occupied ports, load centres held at 0 and 5: 14 negative and 14 positive moments ([result](data/tagged-profiles-result.json)). The scramble need not preserve the colour pairing. |
| The receiver reads the source's profile | Receiver cut readings that differ from the source tag charges | The 58 bookings replayed with the native current write: the occupied-vacant seam count after each booking and the 23 nonzero net seam currents equal the row 13 receipt, and every receiver port reads its source tag charge. Dropping the last booking is rejected (negative control 2 of `headline.py`). |
| The two centre rules agree | Opposite signs of inner aperture or second moment between the rules | Same signs. Shell by shell they differ: the first shell reads −1/3 e about the load centres and +2/3 e about the contact centre. The design sheet's falsifier "shell signs that reverse between the two centres" ([solution sheet, lines 67 and 68](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_14.md)) is met on that shell if read shell by shell, and is not met if read as the sign of the inner aperture and of the moment. The research record adopts the second reading in the commit that publishes the result. |

## Required control kinds

**(a) Changed law on the row's own object.** Not run. No control keeps the alphabet, the routing and the symmetry, changes the rule, and reads the same preparation with the same readers. Two would apply. A booked exchange that moves the labels without writing the current would leave the receiver's closed cuts at their home values and separate the material record from the charge record. A changed coupling of the contrast term in the contact meter would test whether the contact-energy centre (port 6) depends on the coupling 8, which the row 13 records inherit from the pair-persistence programme. At the source station no changed law can change the load-rule profile, because no step of the law enters it.

**(b) Planted effect.** The 28-placement scramble acts as the planted test of the reader: on the same occupied shape the reader returns both signs, 14 each. Negative control 1 of `headline.py` moves the two lower weak stocks to ports 0 and 1 and the reader returns a moment of +7/3 e in squared port ranges, which is rejected. These test the instrument and earn nothing.

**(c) Identities that can only pass.**

- Each one-port cut reads its enclosed charge after every booking. With the current written as the charge difference of the swapped stocks, this is Gauss's law on the balanced opening by construction. `headline.py` enforces it as an integrity check.
- At the source station the shells are sums of the declared tag charges over range shells. They test the preparation and the reader, not the law.
- The two stations agree because the transfer schedule restores the prescribed sites at the receiver. Given the delivered charges, the receiver profile equals the source profile. What can fail is the delivery: the booked currents and the delivered charge record, which the replay compares with the receipt.
- The aperture positivity on (0,1) is a statement about two fixed polynomials. It tests nothing beyond the measured shells.

**Coherence.** Every port carries a sharp charge, and the shell charges are sums of sharp cut readings; the load-rule profile uses no coherence. The contact-energy centre uses the exchange overlaps of the coherent colour singlet on its 48 signed words. The transfer carries every colour column with the same electric history ([row 13 transfer](../../model/candidate_laws/reciprocal_seam/openwave/row_13/TRANSFER.md)).

**(d) Statistics.** None. All readings are exact rational functions of sharp records, with no interval, selection or power to state. The load-rule profile is a mean over the two tied centres, each weighted one half by the observer protocol; each single reading uses one centre.

## Readings beyond the claimed window

These are derived in this package from the per-centre and mean shells of the [result](data/tagged-profiles-result.json) and checked by `headline.py`. They lie outside the claim and are reported as caution 7.43 asks.

| Reading | Load rule | Contact rule |
| --- | --- | --- |
| Enclosed charge of a sharp nested cut to range 0, 1, 2, 3, in e | 1/3, 0, 0, 0 | 0, 2/3, −1/3, 0 |
| Enclosed charge to range 1 about each tied centre alone | +2/3 (centre 0), −2/3 (centre 5) | one centre |
| Second moment about each tied centre alone, e times squared port range | −7/3 (centre 0), +5/3 (centre 5) | one centre |

A sharp cut to range 2 about the contact centre encloses −1/3 e. About centre 5 alone the inner aperture is (1 − x)(1 − 2x) in thirds of e, negative for x above 1/2. The positive inner charge at every sensitivity therefore holds for the geometric aperture family and for the equal weighting of the tied load centres, as the scorecard states.

## Outside this package

The same research check also computes the contact savings of row 16 and the colour collars of row 23 on the Level 2 archive. Neither enters row 14.
