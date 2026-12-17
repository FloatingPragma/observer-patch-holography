# Does the BK and DL work change the boundary inferred from signal times?

**2a · A source change and a probe.** At the first free field write after the six-positive return, exterior faces 5 and 9 each register a magnetic change \(4/81\) on active versus parked copies. The reciprocal signed responses to separate test circulations do not change. This holds at field work \(+1/27,0,-1/27\). The magnetic change alone cannot tell which way the work went.

**2b · A finite area comparison.** Four exterior stations give the same six first-arrival times on each matched preparation. With a common conversion from field writes to distances and a flat tetrahedral interpretation, the boundary coefficient \(A/V^{2/3}\) is 8.422812 on all copies. Changing one detector on a control tetrahedron lowers this coefficient by 4.8035%. Extending the first four stations to the BK face fails an independent Euclidean check. These timings do not establish a proper boundary enclosing the source.

[Exact readings](rail_shelltime.json) · [Experiment](rail_shelltime.py) · [Independent tests](test_rail_shelltime.py) · [Work records](../../openwave/row_26/free_return.md) · [Two electric pilots](../../openwave/row_27/return_pilot.md)

## Preparation and readout

Use the simulated Level 202 r3000 follow-up on `20261203-electric-seams-v1`, shot zero, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The receipt pins the source, chart and matched larger cut. Keep positives on A,C,H,J,D,K, lower singles on B,L, and vacancies on G,E,F. Match the launch parameter \(t\) and the waiting schedule. Repeat the two field writes and both isolated two-visit releases per contact. Compare with stocks parked throughout. The exact work calculation agrees with the separate signed transfer receipt on each setting.

The [return pilot](../../openwave/row_27/return_pilot.md) proves additive response to two specific electric probes crossing the releases, and gives a general superposition argument. Here **after the second handoff** each launch team adds an oriented unit electric circulation, its negative or zero on a new matched copy. Keep all stocks parked. No pilot can retune a preceding transfer. The pilot can contribute energy of its own. For each station use the registered face and first dart in the receipt. The four exterior faces 5, 9, 10 and 11 share no holder with BK or DL. Additional faces 3 and 8 border those links.

Every receiver reads \(z=b/(3a)\), where \(a\) is its registered face weight, at each of two subsequent local field writes. Take half the plus-minus difference and reserve the unperturbed copy. All 78 deterministic continuations use the same field update. Three additional layers of incident faces suffice for magnetic readings through write four. At each station and on each source the blank equals the midpoint. This tests registration and sensitivity using actual magnetic readings. The common pilot response in the receipt plus the two recorded blanks recover every original reading on that source.

Use the first contrast above \(1/500\) in absolute value. All earlier contrasts are exactly zero. Every first hit exceeds \(2/500\). A per-reading tolerance below \(1/500\) keeps the date, assuming calibrated contrast gain. The local field writes are counted from matched handoffs. Outbound and reverse launches are independent copies. There is no timed reflection, interstation clock synchronization or imported one-positive G clock.

## Geometry and a failed extension

The exterior dates are one write on pairs (5,11) and (9,10), two writes on the four remaining pairs. All reverse dates agree. Use these numbers as distances in one unit, a conditional calibration. Form the three-vector Gram matrix \(G_{ij}=(d_{0i}^2+d_{0j}^2-d_{ij}^2)/2\) and use \(V^2=\det G/36\). Each triangle area comes from its three edge lengths. A common conversion, even one changing between preparations, cancels in the last column.

| Station faces | \(V^2\) | Boundary area | \(A/V^{2/3}\) |
|---|---:|---:|---:|
| 5,9,10,11 | 7/72 | \(\sqrt{15}\) | 8.422812 |
| 3,5,8,9 | 7/72 | \(\sqrt{15}\) | 8.422812 |
| 3,5,8,10 | 11/36 | \(\sqrt{15}/2+2\sqrt3\) | 8.018222 |

The last row changes just the station on the second comparison. It illustrates an apparent contraction under normalization to equal volume. It changes the surveyed region. Nothing in the work observation justifies such a change.

For a further test bring in face 3, bordering BK. The distances 3–5, 5–11 and 3–11 are 1, 1 and 2. A flat distance interpretation puts 5 at the midpoint. Face 9 lies two writes away from each of those three faces. The midpoint identity requires \(d_{39}^2+d_{11,9}^2=2d_{59}^2+d_{3,11}^2/2\), but the observed sides are 8 and 10. This fails in every Euclidean dimension. Finite detection windows, guide dispersion, varying time or aperture calibration and a nonflat extension remain possible. The area comparison is exact on the stated discrete ranging convention. A physical contraction claim needs an independent signal-to-distance and boundary registration on the same inventory that passes a further station test.

## Replay

From the research repository run

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m "$m.rail_shelltime" | cmp - "$k/rail_shelltime.json"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$k/test_rail_shelltime.py"
~~~
