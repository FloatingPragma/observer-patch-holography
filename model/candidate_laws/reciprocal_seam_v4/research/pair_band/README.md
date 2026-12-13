# Can a charged pair stay close while moving?

**On this path a prepared pair moves 10.60 links in the mean during 24 matched visits. The chance of finding both tags within six links of each other at the final stop is 97.65%.** A control with identical single-tag motion gives 16.57%. The directly released strict opening gives 41.51%. The difference between an ordinary opening and a shaped launch matters.

[Proof](PROOF.md) · [Records](result.json) · [Path](path.py) · [Preparation](prepare.py) · [Measurement](meter.py) · [Replay](replay.py) · [Independent checks](test_pair.py)

## What the observers ask

After the final agreed visits on a fresh copy, locate both occupied sites. Compare their separation and whether **both** passed the original opening. Report every launch. On separate copies bring the two occupied ranks together after reading only the loads. Interfere idle and the booked full exchange of their internal labels, including the link and reserve. A minus sign identifies the odd pair. This is a different measurement from the [vacancy exchange signs](../tie_price/README.md), which act as identity on two occupied sites.

The [strict opening](../ties/README.md) gives the odd pair in either collar outcome. Under the stated funding, all vacancy histories preserve label order. At each fixed pair of final sites the two weak orders have identical spatial amplitudes and opposite internal signs. The electric reading and reserve in each term are determined by the lower label's position. The paid label exchange therefore gives the minus outcome with certainty at every separation. Changing the initial relative sign gives zero, copying the lower's rank at birth gives one half. Separation alone cannot establish this internal comparison.

| Launch | Weight on two exact bands | Guaranteed within six | Within six at 24 | Control at 24 | Both past the opening at 24 |
|---|---:|---:|---:|---:|---:|
| Strict opening alone | .400000 | .23128 | .41511 | .12796 | .21933 |
| Seven extra ties | .650000 | .47779 | .70386 | .27707 | .55398 |
| Eight-site pulse | .978304 | .97135 | .97954 | .43104 | .36526 |
| Moving pulse | .987046 | .95479 | .97647 | .16566 | .68153 |

The guarantee holds at **each separately chosen stop** through 24 visits here and at arbitrary visits on the ideal alternating infinite line. It concerns relative distance. The centre can spread. The control multiplies a doubly occupied contact by −i during free visits and keeps both single-site amplitudes unchanged. This is the determinant of the single-tag gate. The control's motion is that of two freely propagating antisymmetric positional coordinates. Absolute probability errors below .20 separate every shaped launch from its control at 24. No sampling precision is claimed.

## Enrolment and payment

Use the [96-seat route](result.json) from 3328 to observer 0, a shortest path on Level 4, seed 2026120113, release 20261203-electric-seams-v1. Mounted manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive gives the contacts and order. Its loads on 4757–4765 are 2 and 1. The simulation supplies a **fresh** double at seat 49 (4757), a vacancy at 50 (4765), all other active seats vacant and other contacts parked. Set three fixed colour thirds beyond each end and one fixed lower at the side neighbour 4790 of seat 49. All other exterior links are zero apart from these arms. The selected contact tree has zero net charge. It is isolated for the comparison.

Initially the oriented reading f on the link after j is +3 for j<49 and −3 otherwise. No active reserve is loaded. The exterior and initial field already cost work. After strict repair the lower is at x. In thirds the outward reading becomes

    fⱼ = 3 − 3 [j ≥ 49] − 3 [j ≥ x],      bⱼ = 9 − fⱼ².

This solves all cut equations. The strict write at priority one is affordable on both weak orders. Every possible vacancy crossing in either direction, and the booked sign test on adjacent ranks, preserve the form. The [replay](path.py) verifies 756 local cases with the original paid exchange. Removing the released nine units blocks the corresponding reverse charged crossing. Each link retains the same f²+b. Its common phase cancels. Electronics that copy the reserve or a change of the face dynamics need another test.

## Preparing and then letting go

The [circuit](prepare.py) uses compensated vacancy ties T and supplied phases on occupied seats. No preparation uses selection on arrival or postselection on a branch. Positioning moves the initial adjacent pair left by repeated full vacancy swaps T². The launch circuits act relative to their own first seat.

| Launch | First seat | Positioning ties | Further ties | Single-seat phases |
|---|---:|---:|---:|---:|
| Sharp | 49 | 0 | 0 | 0 |
| Seven | 49 | 0 | 7 | 0 |
| Eight-site | 45 | 16 | 312 | 300 |
| Moving | 27 | 88 | 10,352 | 5,100 |

The short schedule visits bonds 1, 2, 2, 2, 1, 0, 3. The [finite search](../pair_cap/README.md) explains the precise sense in which seven is shortest. That schedule and the eight-site amplitudes were optimized for retention. They are development results. The 40-seat pulse uses the fastest two-tag mode with positive velocity, a triangular envelope on 16 first-tag cells, and the first eight separations rounded on a scale of 100. Its signs and weights are [fixed explicitly](projection.py). Its centre starts at 43.26788 and finishes at 53.87265. Initially both sites are past 50 with probability .07353. The long, phase-controlled pulse demonstrates reachability with a supplied apparatus. It supplies no mechanism of spontaneous formation.

To check the pulse, call a phase of π on one occupied seat Z. On adjacent seats (TZ)² is −i on unequal occupations and +1 on equal occupations. A phase of i on each occupied seat then gives a negative sign only on joint occupancy. Conjugate with vacancy swaps to compare distant occupations. T and T³ conjugate a relative seat phase into a two-site rotation, and another relative phase sets its azimuth. Interleave opposite half rotations with two joint signs involving the control seat. With the control empty the rotations cancel. With the control occupied the signs reverse one half rotation and the two add. The circuit first apportions amplitudes among adjacent pairs by rotating their outer sites controlled by the middle. It then distributes the right rank for each left rank. The replay multiplies every elementary operation and checks the resulting vector to norm error below 10⁻¹⁰.

## Which visits count

Once released, there is no position-dependent instruction. Repeat the enrolled priority order on the path. The apparatus supplies a common starting cut and allows waits. For two adjacent bonds j and j+1 choose integer offsets h with hⱼ₊₁−hⱼ equal to +1 when j occurs first and −1 otherwise. Shift them all so they are nonpositive and 49 has even offset. Bond j has visits hⱼ+2k. At each interior holder these visits alternate in the original local order. Negative visits may be consumed with the path empty before supplying the preparation. Outer holders wait at unmatched counts. At the cut the source and any pulse are supplied before the free lists resume.

Sorting these visits by layer exchanges only disjoint comparisons. The [direct check](replay.py) also applies the original priority order between the same two cuts. A layer indexes each participant's matched list. It gives no elapsed time. The starts have at least 27 spare sites to either end before 24 layers. No reached site or sign triple feels an endpoint.

## Independent check of the moving pulse

Measure the two sign sums on triples including the support edges. On another copy compare idle with a shift by two, moving two spare vacancies to the left via two sweeps of full conditional swaps. Include all correlated payments. The real translation overlap is −50/51. The sign mean is exactly 5120084/2536383 < 2.019. At this translation reading the [independent split inequality](../strings/FINITE.md) gives at least 4(2−√(2+2/√102)) > 2.069 for any entirely separated ensemble. This excludes complete conversion into independent fragments on the infinite alternating line. The sharp and eight-site trials fail this mean test. Sign price and physical work have [different calibrations](../tie_clock/README.md).

Run from the research root

    m=model.candidate_laws.reciprocal_seam_v4.research.pair_band
    .venv/bin/python -B -W error -m "$m.replay" --mounted
    .venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair"
