# Integer check of the first 0–4 opening

[Exact replay](exact.py) · [Comparison tests](test_exact.py) · [Flight](flight.py) · [Path proof](Bounds.md) · [Terminal reader](meter.py)

Use the same authenticated Level 1 graph and contact priorities as the flight. Release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. On fresh copies put the double at 0 and colours at 48, 52 and 56. The first enrolled visit touching 0 opens the double at 0–4. All earlier offers are idle or blocked. Count the remainder of that list as pass one. Each later pass offers all 105 contacts. At one chosen stop, report the holders of the weak labels and on separate copies compare their exchange sign. Far means both holders are at least three graph links from 0.

| Pass | Both far | Odd with extra funding | Odd and far | Odd with flight funding only |
|---:|---:|---:|---:|---:|
| 16 | .412842 | .997526 | .412608 | .996252 |
| 17 | .400145 | .995152 | .399885 | .992941 |
| 18 | .457903 | .993709 | .457425 | .990741 |

Flipping only the relative sign of the opening gives .004710 odd and .503287 both far at pass 17. Thus the initial internal comparison affects the later motion.

## Independent calculation

The colours cannot move. Their two nonzero colour residues connect occupied endpoints. Their other contacts cost credit and a weak holder cannot relay credit to a colour. The odd central edges are determined by the two weak positions on this graph of girth five. At distance one the single unit is on one of the holders. It can be relayed or used to move its holder outwards. At distance two both units are on links, so only moves to the common middle seat can pay. The moving stock recovers the credit. These are all cases of the [two-unit bound](Bounds.md).

Keep both addresses, the holder of credit if any and two bit sets recording electric flux +3 and −3 on variable links. This retains distinct electric histories even at identical endpoints. C = 9 is minimal for the common flight budget because the initial trunk already carries three. The lower adds three on the traversed link in its direction. A second increment past magnitude three is blocked.

The four opening amplitudes have common denominator two. Start each pass by multiplying numerator and denominator by 2¹⁰⁵. Schedule each contribution at its next permitted visit. Split its Gaussian integer numerator by (1−i)/2 and (1+i)/2, checking divisibility. Combine equal results, cancel common factors of two and verify squared norm one exactly. The replay shares the graph reader with the flight. It uses its own transition, ledger and sign calculations.

The extra-funded meter exchanges the labels along the selected path. Each traversed link changes by at most three, once, so 36 suffices for this terminal test. The first term that needs that much occurs at pass nine with probability 2⁻²⁴. The common terminal allowance of 144 also covers it. A separate meter with only nine fixes a whole input when the required exchange cannot be funded. Such a term contributes zero to the odd port, reducing the extra-funded reading by half the blocked probability. No outcome is discarded.

Run from the research root. The first command prints the exact fractions. The tests compare every reported flight field through 17 passes, including the credit pivot, and separately test pass 18 and the sign reversal.

    m=model.candidate_laws.reciprocal_seam_v4.research.centre
    .venv/bin/python -B -W error -m "$m.exact"
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_exact"
