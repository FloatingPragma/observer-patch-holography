# Row 14 · Does the material meter select the charge placement?

**Fail on the pre-registered criterion:** at κ = 8 the least three-pair mean of the row 13 material meter over the 28 placements is 92 exchange units, attained on 13 placements with a gap of 1/2 to the other 15, and about each tied load centre alone 9 of the 13 read a positive and 4 a negative second moment. The same 13 are the minimum at every coupling of the scan (κ = 0 to 32), no placement of the 28 reads one sign across its load and contact-energy centres at any κ ≥ 1, and the charge profile of the row is a supplied choice on this meter.

[Receipt](placement-selection.json) · [Computation](placement_selection.py) · [Filed profile](../../experiments/tagged_profiles/README.md) · [Row 13 record](../../row_13/README.md) · [Audit of 10 December 2026](../../AUDIT_20261210.md)

## Pre-registration

This section was written before any energy or profile of this experiment was computed. Its text is fixed: the script holds its SHA-256 and the test compares it. Three facts were known at the time of writing, from the filed records. The filed preparation reads a mean of 187/2 exchange units. Its signed second moments about the two tied load centres 0 and 5, taken separately, are −7/3 and +5/3 e in squared port ranges ([package check](../submission_preparation/archived_packet/headline.py)). The row 13 census states the mean identity 2 × mean = (2κ + 1)B + I − W + P, with B the occupied-vacant seams, I the occupied-occupied seams, W the weak-weak seams and P the adjacent nominated colour pairs ([census](../../row_13/BINDING_PREPARATION.md)). B and I depend on the occupied ports alone, so by that identity the coupling κ can move the contact-energy centres and cannot reorder the placements.

1. **Object.** The neutral three-tag colour singlet of the row 13 record at home 48006002: six colour stocks in three antisymmetric pairs and two lower weak stocks on the local ports 0, 1, 4, 5, 7, 9, 10 and 11 of one twelve-port cell, on the three-cell chamber of 92 seams. A placement is a choice of two of these eight ports for the two lower weak stocks; the other six hold the colours. The 28 placements are the enumeration of [`check.py`](../../experiments/tagged_profiles/check.py) (`combinations(sorted(COLOURS | WEAK), 2)`). None is added, dropped or weighted.

2. **Energy.** The energy is the exact mean of H = Σ[κ(n_a − n_b)² + (I − S^E)/2] over the 92 seams in the prepared state, the quantity that the row 13 record reports as `source_mean` (187/2 for the filed preparation at κ = 8). It is an expectation and no eigenvalue. It is the first return value of `binding_bridge.moments(source, edges, exchange, kappa)` with `source = binding_occupations.registered_source(pairs, weak)`, the seams of `tagged_composites.chamber()` and the compiled exchange columns of `ldc-binding-bridge.json`. No existing function is modified. `tagged_composites.moments` holds the colour pairs on ports (0,1), (5,9), (7,10) and can evaluate the filed placement alone. In the other 27 placements a lower weak stock sits on one of these six ports, and the enumeration of `check.py` does not say how the six colours are paired there. The row 13 census defines a preparation class as a placement together with one of the 15 perfect matchings of its six colour ports into antisymmetric pairs. Each placement is therefore evaluated on all 15 matchings (420 classes). **The energy of a placement is the least mean over its 15 matchings**, and every matching that attains it is read separately in item 3.

3. **Profile reading.** The definitions are those of `charge_profiles` in `check.py`. A range is the least number of seams between two ports of the cell. The charge of the shell at range r about a centre is the sum of the table charges of the ports at that range, +1 third of e per colour and −3 thirds per lower weak stock. The signed second moment is Σ r² q_r / 3, in e times squared range. The mean inner charge at aperture weight x is Σ q_r x^r for 0 < x < 1. A load centre minimizes the sum of squared ranges to the eight occupied ports. A contact-energy centre minimizes the sum over the twelve home ports of the squared range times half the mean meter energy of every seam at that port, gateway seams included. `check.py` computes these inside one function with the filed placement and κ = 8 written in, so it cannot be called on another placement. The definitions are implemented again with placement, matching and κ as arguments, and this implementation must return the filed `result.json` on the filed class (load centres 0 and 5 with shells (1, 1, −2, 0) and (1, −3, 2, 0), contact-energy centre 6 with shells (0, 2, −3, 1)) before any other class is read. Tied centres are never averaged: each is read separately. The sign of the second moment at a centre is positive, negative or zero. The sign of the mean inner charge at a centre is positive when it is above zero at every x in (0,1), negative when it is below zero at every x, and indefinite otherwise. It is decided exactly: for a neutral total, Σ q_r x^r = (1 − x)(E_0 + E_1 x + E_2 x²) with E_r the charge enclosed to range r.

4. **Pass.** The least energy over the 28 placements is attained on a set M with an exact positive gap to the next level, and every placement in M reads one common definite sign of the second moment and one common definite sign of the mean inner charge at every load centre and at every contact-energy centre of each of its minimizing matchings. **Fail.** M contains both signs, or a placement in M changes sign between centres, reads a zero moment or reads an indefinite inner charge, or all 28 energies are equal.

5. **Coupling scan.** Items 2 to 4 are repeated at κ = 0, 1, 2, 4, 8, 16 and 32, with the contact-energy centres recomputed at each κ. The selection counts as independent of the chosen coupling only if M and its signs are the same at every κ > 0.

6. **Controls that can fail.** (a) Planted energy: λ times the signed second moment about the load centres, averaged over the tied load centres as in the filed reading, is added to the energy of each placement, with λ = +1000 and λ = −1000 exchange units per e and squared range. The script asserts that 1000 times the smallest step of that moment exceeds the spread of the unplanted energies. The control passes if every placement at the planted minimum reads a negative averaged moment for λ > 0 and a positive one for λ < 0. The criterion of item 4 is also evaluated on both planted minima and reported. (b) Relabelling: each of the six permutations of the three colour labels, applied to all words of each of the 420 classes at κ = 8, must leave every mean, every seam mean, every centre and every profile unchanged. (c) The filed class (pairs (0,1), (5,9), (7,10), lower weak stocks on 4 and 11): its position among the 420 class energies, and the position of its placement among the 28 placement energies. (d) Reader calibration: for each of the 28 placements alone, whether its readings meet the sign condition of item 4. If no placement meets it, a fail of item 4 carries no information about the energy, and the result says so.

7. **Reported without a criterion.** The mean of the charged three-tag composite of the row 13 record (one lower weak stock on port 11, seven stocks) by the same function at each κ, and its least mean over the seven placements of its lower weak stock and their 15 matchings on its seven ports. The two composites differ by one lower weak stock, so no comparison at equal inventory exists on this record. The distribution of the 420 class energies. The least mean over all colour states of zero total colour at each sharp placement (the lowest eigenvalue of H compressed to that five-dimensional sector), in floating point with levels separated at 10⁻⁹, and the load-rule signs on its minimizing set; no contact-energy centre is read there.

## Result

All values are computed for home 48006002 on the supplied preparation classes: exact seam means of the commissioned meter and closed-cut charges through the declared table. They are expectations and no sampled detector records. At κ = 8 the 28 placements read two levels of the least mean. Thirteen read 92 and fifteen read 185/2, so the gap is 1/2. The 420 classes read five levels: 92 (20 classes), 185/2 (108), 93 (141), 187/2 (124) and 94 (27), as the identity of the pre-registration gives with B = 10 and I = 15. The 13 are the placements with the two lower weak stocks on adjacent ports whose six colours admit a matching without an adjacent pair: a weak-weak seam reads no exchange energy, and an antisymmetric pair on a seam reads one unit where two colours of different pairs read one half. The other two adjacent placements, (4, 9) and (7, 10), and the 13 non-adjacent ones read 185/2. Each cell of the table gives the signed second moment in e times squared port range and the sign of the mean inner charge on (0,1): +, − or ± for indefinite. A contact-energy cell names its centre first.

| Least mean | Lower weak ports | Load centre 0 | Load centre 5 | Contact-energy centres |
| ---: | --- | --- | --- | --- |
| 92 | 0, 1 | 3, − | 5/3, ± | 3: −7, + |
| 92 | 0, 5 | 3, − | 3, − | 3: −7, +; 6: −7, + |
| 92 | 0, 7 | 3, − | −7/3, + | 3: −7, + |
| 92 | 0, 10 | 3, − | −7/3, + | 3: −7, + |
| 92 | 0, 11 | 3, − | 5/3, ± | 3: −7, + |
| 92 | 1, 5 | 5/3, ± | 3, − | 6: −7, + |
| 92 | 1, 7 | 5/3, ± | −7/3, + | 3: −1/3, + |
| 92 | 1, 9 | −7/3, + | 5/3, ± | 6: −1/3, + |
| 92 | 4, 5 | −7/3, + | 3, − | 6: −7, + |
| 92 | 4, 11 | −7/3, + | 5/3, ± | 6: −1/3, + |
| 92 | 5, 9 | −7/3, + | 3, − | 6: −7, + |
| 92 | 5, 11 | 5/3, ± | 3, − | 6: −7, + |
| 92 | 10, 11 | 5/3, ± | −7/3, + | 3: −1/3, + |
| 185/2 | 0, 4 | −1, − | 5/3, ± | 3: −3, ±; 6: −1/3, + |
| 185/2 | 0, 9 | −1, − | 5/3, ± | 3: −3, ±; 6: −1/3, + |
| 185/2 | 1, 4 | −7/3, + | 5/3, ± | 3: 11/3, −; 6: −1/3, + |
| 185/2 | 1, 10 | 5/3, ± | −7/3, + | 3: −1/3, +; 6: 11/3, − |
| 185/2 | 1, 11 | 5/3, ± | 5/3, ± | 3: −1/3, +; 6: −1/3, + |
| 185/2 | 4, 7 | −7/3, + | −7/3, + | 3: 11/3, −; 6: 11/3, − |
| 185/2 | 4, 9 | −19/3, + | 5/3, ± | 6: −1/3, + |
| 185/2 | 4, 10 | −7/3, + | −7/3, + | 3: 11/3, −; 6: 11/3, − |
| 185/2 | 5, 7 | 5/3, ± | −1, − | 3: −1/3, +; 6: −3, ± |
| 185/2 | 5, 10 | 5/3, ± | −1, − | 3: −1/3, +; 6: −3, ± |
| 185/2 | 7, 9 | −7/3, + | −7/3, + | 3: 11/3, −; 6: 11/3, − |
| 185/2 | 7, 10 | 5/3, ± | −19/3, + | 3: −1/3, + |
| 185/2 | 7, 11 | 5/3, ± | −7/3, + | 3: −1/3, +; 6: 11/3, − |
| 185/2 | 9, 10 | −7/3, + | −7/3, + | 3: 11/3, −; 6: 11/3, − |
| 185/2 | 9, 11 | −7/3, + | 5/3, ± | 3: 11/3, −; 6: −1/3, + |

**Verdict: fail.** Three fail conditions of item 4 hold on the 13: the set contains both signs, placements change sign between centres, and inner charges are indefinite. No placement reads a zero moment, and the energies are unequal.

The following breakdown by rule is outside item 4 and was chosen after the readings were seen.

- **Load rule.** About load centre 0 alone 9 of the 13 read a positive and 4 a negative second moment, with inner charges 4 positive, 5 negative and 4 indefinite. About load centre 5 alone the counts are the same, on other placements. Averaged over the two tied centres, the filed tie rule, 9 read positive and 4 negative, and the filed placement (4, 11) is one of the 4. The energy selects no sign of the load-rule profile, and the filed sign is the minority on the minimum.
- **Contact-energy rule.** At every κ ≥ 1 of the scan each of the 13 reads a negative second moment and a positive inner charge at each of its contact-energy centres (14 readings), the sign of the published test. Over all 28 placements 16 read that sign at every contact-energy centre and 4 read the opposite one. This agreement is no independent test of the energy. The contact-energy centre is computed from the same seam means that sum to the energy. At κ ≥ 1 it is one of the vacant ports 3 and 6, each at range 3 from one of the load centres, and on each of the 13 it is the one with the larger summed squared range to the two lower weak stocks (both ports when the sums are equal). At κ = 0 the contact-energy centres are ports 0 and 5, and 8 of the 13 read that sign.
- **Wider state class (item 7).** Over all colour states of zero total colour at a sharp placement the lowest eigenvalue is 90.6972 in floating point, on the single placement with the lower weak stocks on ports 0 and 5, the two load centres, 0.4520 below the next level. Its load-rule second moment is +3 at each load centre with a negative inner charge, the sign opposite to the published test. The test rebuilds the sector from the kernel of the total-colour Casimir and returns the same 28 values.

## Coupling scan

| κ | Least mean | Placements at the minimum | Gap | Sign condition met alone, of 28 | Contact-energy centres on the minimum | Verdict |
| ---: | ---: | ---: | ---: | ---: | --- | --- |
| 0 | 12 | 13 | 1/2 | 5 | 0, 5 | fail |
| 1 | 22 | 13 | 1/2 | 0 | 3, 6 | fail |
| 2 | 32 | 13 | 1/2 | 0 | 3, 6 | fail |
| 4 | 52 | 13 | 1/2 | 0 | 3, 6 | fail |
| 8 | 92 | 13 | 1/2 | 0 | 3, 6 | fail |
| 16 | 172 | 13 | 1/2 | 0 | 3, 6 | fail |
| 32 | 332 | 13 | 1/2 | 0 | 3, 6 | fail |

The coupling multiplies the count of occupied-vacant seams, which is 10 for every placement. It shifts all 420 class means by 10κ and reorders nothing: the minimizing set, the gap and the minimizing matchings are the same at every κ of the scan, κ = 0 included. The coupling acts on the reading through the contact-energy centres alone, ports 0 and 5 at κ = 0 and ports 3 and 6 at every κ ≥ 1. The verdict is fail at each coupling, so there is no selection whose independence of the coupling could be claimed. The null holds at every coupling scanned.

## Controls

- **Planted energy: passes.** With +1000 times the averaged load-rule moment added, the minimum moves to the six placements (4, 7), (4, 9), (4, 10), (7, 9), (7, 10) and (9, 10), each with an averaged moment of −7/3. With −1000 times that moment it moves to the single placement (0, 5), with +3. The selected sign follows the planted term in both directions. The smallest step of the averaged moment is 2/3 and the spread of the unplanted energies is 1/2, so the plant dominates. Item 4 fails on both planted minima as well: each changes sign between its load and contact-energy centres.
- **Relabelling: passes.** All 2,520 relabelled snapshots (420 classes, six permutations of the colour labels) equal the original in the mean, in each of the 92 seam means, in the centres and in the profiles. The test shows that the control can fail: exchanging a colour label with the lower weak label is rejected.
- **Filed placement.** The filed placement (4, 11) is one of the 13 at the least mean 92, through the matching (0, 9), (1, 10), (5, 7). The filed class, with the pairs (0, 1), (5, 9), (7, 10), reads 187/2, the fourth of the five class levels: 269 of the 420 classes lie lower, 124 read the same mean and 27 lie higher. All three filed pairs sit on seams, which puts the filed matching on the highest of the four levels of its placement (92, 185/2, 93 and 187/2 on 1, 4, 7 and 3 matchings).
- **Reader calibration.** At every κ ≥ 1 no placement of the 28 alone meets the sign condition of item 4. At κ = 0 five do: (0, 5), (4, 7), (4, 10), (7, 9) and (9, 10). At κ ≥ 1 no minimizing set could therefore pass item 4. That part of the fail is a property of the two centre rules on this cell and carries no information about the energy. The part that concerns the energy is the split of the 13 under the load rule.

## What this does and does not show

The mean energy of the row 13 material meter, minimized over the 28 placements and over the pairings of the three-pair singlet, selects no sign of the load-rule charge profile at any coupling from 0 to 32. Under the load rule the result agrees with the [audit of 10 December 2026](../../AUDIT_20261210.md): the profile is the supplied placement read through the declared charge table. The agreement of the contact-energy rule with the published sign on the 13 belongs to a centre computed from the meter's own seam means, on a vacant port at the far side of the cell.

The result shows no selection by the law. The meter H = Σ[κ(n_a − n_b)² + (I − S^E)/2] is commissioned beside the registered services, its coupling 8 is a chosen value, and the specification registers no many-body continuous exposure of it. The energies are exact means of supplied preparation classes. No process of the law carries a preparation from one placement to another or lowers its mean, and none is run here. The charge table, the port ranges, the two centre rules and the aperture family are supplied readers, and no probe response is measured.

No neutron is identified. The labels u and d are charge classes of the preparation, and by the row 13 record three constituents are not identified from records. No rest-energy ordering is claimed. For the record of item 7, the charged three-tag composite (seven stocks, one lower weak stock on port 11) reads 101 on its filed class and 199/2 as the least mean of its 105 classes, beside 187/2 and 92 for the neutral composite (eight stocks). The neutral mean minus the charged mean is 1/2 − κ at each coupling of the scan, for the filed classes and for the least means: −15/2 at κ = 8 and +1/2 at κ = 0. The two composites differ by one lower weak stock and by one occupied-vacant seam (10 on the neutral composite, 11 on the charged one). The sign of the difference is therefore set by the chosen coupling at unequal inventory, and it carries no statement about m_n and m_p.

## Reproduce

The release is `20261203-electric-seams-v1`, and the radius-7904 manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The computation reads the receipts of rows 12 and 13 and the filed profile inside the repository and no archive volume. It runs for about half a minute on one core. From the repository root:

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_14.placement_selection.placement_selection --verify
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_14/placement_selection
```

`--write` regenerates the receipt and `--summary` prints the two tables. The receipt holds the SHA-256 of its five inputs and of the pre-registration text.
