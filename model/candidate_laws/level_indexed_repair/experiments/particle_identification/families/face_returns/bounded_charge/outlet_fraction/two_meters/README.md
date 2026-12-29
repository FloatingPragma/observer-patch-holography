# Do two outlet meters agree after sharing a unit?

The same observers’ books give two different answers. On a bounded Level 202 patch, **both meters count 215 of the same 430 collecting doors**. Give each meter the same standard, a grant at 639. Its relative reading for a grant at 5929 is then **1.14574** on one meter and **0.50505** on the other. Both measure conserved positive responses, and the second value is distinguishable from one half. Neither source carries a nonzero stock coefficient on any of the 62 grounded ternary meters previously tested. [Native source calibration and chart](../README.md) · [Original field and work tests](../../unforced/README.md)

## What the payers record (2a)

Sort the collecting doors by compact working-payer index, then by its door number. The published meter counts doors 1, 3, …, 429. The comparison counts doors 1 through 215, including 108 counted by the first meter. This is a retrospective second reading of the [same held books](../held.json.gz). Both use the same two source openings, each with 163,840 grants, every door advanced twice and initially one resident per working site. Each working payer identifies its debit door, local entry and receipt count. The [reader](read.py) checks the bilateral work counts and the first and last recorded debits at every exercised collecting door before pooling them. On a blank opening with no grants, all exit counts are zero.

| Source | Alternating doors | First 215 doors |
| --- | ---: | ---: |
| 639 | 63,933 | 151,027 |
| 5929 | 73,247 | 76,273 |

For a chosen panel, let \(h_u\) be the harmonic extension of 1 on its exits and 0 on the others. A grant at \(u\) adds \(h_u\) to the conserved inventory that sums stock, the corrections for incomplete door turns, and paid marked exits. Positivity follows from connectivity to both exit types. For \(N\) grants at one site the receipts alone give \(|M-Nh_u|\le 2A/3\), where \(M\) is the exit count and \(A\) the number of workers with incomplete turns. The observed \(A\) are 4,343 and 4,315. Applying the allowance separately to both meters gives disjoint intervals for \(h_{5929}/h_{639}\), rounded outward:

| Counted doors | From the two held notebooks | From the installed chart |
| --- | ---: | ---: |
| Alternating | 1.05300–1.24716 | 1.14574285–1.14574473 |
| First half | 0.47684–0.53432 | 0.50504587–0.50504628 |

The held notebooks alone give a determinant between −0.26961 and −0.19128 for the two-by-two matrix of *unnormalized coefficients*, with meter as row and 639, 5929 as columns. Two constant-gain meters of one scalar source would give zero after subtracting their blank. This remains false for any allowed incomplete turns, independently of any statistical model. Repeating the comparison on the two earlier [32,768-grant preparations](../books.json.gz) also separates the gain ratios. All ratios are calibrated coefficients of complete source preparations. Individual arrivals remain single paid contacts.

For the sharper calculation, [the integer certificate](certificate.py) bounds the harmonic solution above and below at every worker of the installed 6,426-register patch for each mask. The maximum principle bounds each source coefficient between those barriers. Rational division encloses the gain ratio. This is why an interval containing one half can be narrowed enough to exclude it without averaging more contacts.

**OW-01, OW-12 and OW-20.** Sharing a positive unit, grounding the exits modulo one and matching all the original records leave multiple conserved source readings. The next comparison would expose independently isolated products to the same calibrated electric drive and test a held charge-sensitive phase or work reading. It would have to select a coupling and track any residual left at the apparatus. Only then could these outlet distinctions bear on quantization, constituent charge or a Coulomb interaction. [Independent reversed-work control](../../../../../../../openwave/charge/reversed_work/README.md)

Run `python3 -IBS read.py` for the record-only bounds, `python3 -IB certificate.py` for the checked graph bounds, and `python3 -IB cards.py` to regenerate the replay. The last two use NumPy and SciPy.
