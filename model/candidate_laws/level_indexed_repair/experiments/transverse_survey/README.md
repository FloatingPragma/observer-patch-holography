# Which neighbourhood can supply an area response?

On the same four source preparations, two observers can obtain a signed response to **both** sources by comparing their clock intervals on intersecting paths. Every individual door loses at least one source setting, even when its two observers pool the entire history of that door and date every payment. This distinction gives a finite test for how observers could measure the area entering the gravity argument.

## Who records the two switches?

This is a 2b experiment on the official v0.1 reference law. It uses the original bounded Level 202 opening, seed 1499, placement one, stock four. At centres 0 and 2 the laboratory funds either the centre or its three adjacent homes. Home 9's separately powered gate releases after its first eligible even receipt following its first fresh issue. Home 48 releases after its first fresh receipt. Each clock records only its owner's credits. The first four arms repeat the [concurrent source experiment](../source_clock_gravity/README.md). Eight additional arms change the gate at 9 to the odd or first receipt, still with 48 powered. The prospective shell test and the later control prediction are recorded in the [plan](PLAN.md).

The archive contains all 6,426 working homes' opening counters, wiring, and raw compact word increments for each exposure. The reader pairs every working ticket by origin, side, absolute ordinal and carried five-bit mask. The opening and observed tickets, timestamps and masks at 18 and 48 agree with the previous four-arm acquisition. The compact word records the order, side and payload mask of all local payments. A full received message can also contain copied peer clocks and more detailed pages. Those additional fields can convey information that the compact word loses. [Acquisition](acquire.py) · [Twelve raw exposures](books.json.gz) · [Independent decoder](read.py)

On the nominal menu 1,176 homes receive in every arm. The number of fresh credits or debits changes with the first switch only at 0, 3, 5 and 7. The second switch changes these counts only at 1, 2, 9 and 11. Reading the **full ordered word** also resolves the second switch at 18 and 38. The two sensitive sets remain disjoint. Only one contact, 7–18, joins them.

What can the two ends of a single door learn? Keep every shared ticket in each direction, its mask, and each party's absolute credit and local entry number at that transaction. Of 9,750 endpoint pairs including the absorber, 1,574 carry payments in at least one nominal arm. Nine pairs can distinguish the first switch and twelve can distinguish the second. **Zero can distinguish both.** At the exceptional adjacent homes 7 and 18, the order of other payers into 18 changes under the second switch. All six transactions on their common door retain their dates and order under that swap. For an absorbing door only the paying end supplies a word.

This observation has an implication for *any* fixed regional sum. Assign an arbitrary decoder to each home, or to each two-ended door transcript just described. The weights can vary with the face, and each decoder can be nonlinear. If its four readings are x₀₀, x₀₁, x₁₀, x₁₁, its mixed contrast x₀₀+x₁₁−x₀₁−x₁₀ is exactly zero because it loses one switch. Adding over any fixed choice of faces or shell preserves zero. The result also covers the number of participants in any such shell and all fixed sums of local clock, signed traffic or ordinal readings. The finite implication is [machine checked](Survey.lean). Joint access to a larger neighbourhood, copied clocks, branch-dependent face selection and nonlinear processing **after** summation give different instruments.

## A clock measurement that recovers the missing contrast

Home 7 starts at credit 1909. It counts credits until its first new payment to 18, ticket (7, side 2, ordinal 638). Home 18 receives that payment at 1921 in every arm. It counts credits from that meeting to the first arrival from neighbour 9, and independently to the first from 35. Both have arrived by its next issue to 7. After comparing their records, multiply 7's elapsed count by each of 18's counts.

| Centre 0, centre 2 funding | Elapsed at 7 | Elapsed at 18 to 9 / to 35 | Two clock products |
|---|---:|---:|---:|
| Shell, shell | 1 | 1 / 2 | 1 / 2 |
| Shell, centre | 1 | 2 / 1 | 2 / 1 |
| Centre, shell | 2 | 1 / 2 | 2 / 4 |
| Centre, centre | 2 | 2 / 1 | 4 / 2 |

The two products have contrasts **+1 and −1** in squared receipt counts. Choosing odd credits at 9 exchanges the signs. Releasing at the first receipt with either parity gives zero for both. Every individual two-ended door transcript retains zero mixed contrast in each controlled menu. The product uses intervals on two clocks and a third home entering the second interval. A later comparison of completed books verifies it. No delivery of both products to one home was mounted. This is an actual correlated timing response whose sign depends on the selected port. A calibration to transverse proper area, including its units and source-independent orientation, remains open.

On these equal-marginal preparations the unconditioned question at 18, “were both centres funded?”, has entropy slope ln(3)/2 at the uniform reference. The existing [stationarity theorem](../regional_entropy/Contrast.lean) requires η C_A = −ln(3) if this regional entropy is physical, the variation holds proper volume fixed, and branch areas mix linearly. A surface sum assembled from the single-door records above fails this test for every finite η. Equating a chosen clock product with area and fitting its gain to this equation would supply the required contrast. The physical question is which independent reading actually predicts the area. Conditioning the entropy on 48's information changes the entropy slope, as the [paired-source measurement](../source_clock_gravity/README.md) demonstrates.

## Even positive focusing and two exact volumes leave an area unresolved

These are analytic controls for an idealized radial survey. Central radar, shell volumes and an angular ruler have **no assumed numerical identification** with the new credits at 7 and 18. No full embedding of their journal is needed for this question about sufficiency of radial calibration.

In units with light speed one, take a static spherical metric

    ds² = −dt² + dr² + f(r)² dΩ²,    f(r)² = r²(1−r²/4) + a H′(r),
    H(r) = r⁵(1−r²)(1−4r²)/6,       a = +1/128 or −1/128.

Study the regular ball out to r=1+1/256. Its proper central radius is r since every spatial path has length at least its radial change and the radial path attains it. A radial light signal between stationary clocks takes the difference of their radii, a central return takes twice the radius, and every stationary clock measures the same proper-time rate. All central radial bearings, ranges and clock ratios agree between the two descriptions. These controls do not require agreement on transverse paths.

The proper volume divided by 4π is r³/3−r⁵/20 + a H(r). At r=1/2 it is exactly 77/1920 and at r=1 it is exactly 17/60 in both accounts. The boundary areas divided by 4π at r=1 are **95/128 and 97/128**. Give like-bit branches the larger area and unlike-bit branches the smaller, or interchange this choice. All four areas refer to exactly the same radius and volume in both dictionaries. Their mixed contrasts divided by 4π are +1/32 and −1/32. The branch assignments illustrate an ambiguity and count as supplied assumptions.

Both profiles have strictly positive radial and tangential spatial sectional curvatures throughout the ball, including their regular centre limits. Write f²=r²u(r²). The [rational verifier](shells.py) checks u>0, u+y u′>0 and y(u′)²−u(3u′+2y u″)>0 on the full interval. Hence f′>0, f″<0 for r>0, f′(0)=1, and 0<f′<1 at positive r. The two curvatures are −f″/f and (1−f′²)/f². In an ultrastatic product, null Ricci contraction equals spatial Ricci on the spatial ray tangent, so every null direction satisfies strict null convergence. The curvature of radial sections at the centre is 3/4−5a/2 in these units, obtained from the cubic term of f. Its two distinct values exhibit a physical comparison that a calibrated narrow bundle could distinguish. The stress tensor and focusing magnitude independently implied by the source preparation remain open. The volume deficit here also matters. The rigidity case of volume comparison needs equality to the *Euclidean* ball under its curvature assumptions. [Riemannian volume comparison](https://www.math.toronto.edu/vtk/montreal-talk-handout.pdf#page=10)

The ambiguity extends to any finite list of distinct positive radii Rⱼ in such a region. For a selected i choose Hᵢ(r) proportional to r⁵(r²−Rᵢ²) times the product of (r²−Rⱼ²)² for j≠i. Choose the constant so that Hᵢ′(Rᵢ)=1. Every Hᵢ vanishes at every sampled radius, and each derivative at a different sampled radius vanishes too. Adding the derivative of a small linear combination of the Hᵢ to f² adjusts the finitely many boundary areas independently while preserving every sampled volume. Positivity, f′>0 and −f″/r>0 persist for sufficiently small coefficients on the compact regular ball, since all three have strict margins at this reference including their centre limits. This is a freedom for sufficiently small changes; finite-precision data can still exclude a *specified* contrast.

## A way to measure the area premise independently

Suppose a region's proper radial intervals and enclosed proper volumes are independently calibrated, and its area A is nondecreasing over a surveyed thickness h>0. The proper-volume shell relation V(b)−V(a)=∫ₐᵇ A(s)ds then gives finite bounds:

    [V(R)−V(R−h)]/h ≤ A(R) ≤ [V(R+h)−V(R)]/h.

This part does not require spherical symmetry once the shell relation and monotonicity hold. Each arm may have its own measured radius at the common target proper volume. Each side's error widens by at most the sum of its two volume errors divided by h when the radial calibration is exact. For uncertain widths use the measured lower and upper width bounds in the ratios. The four-arm lower contrast bound uses lower area bounds on 00 and 11 and upper bounds on 01 and 10. Reverse the choices for its upper bound. A nonzero gap from the stationarity prediction outside the propagated errors excludes the proposed physical identification.

With R=1 and h=1/256, volume error at most 4π/2¹⁸ on each measurement and exact radii, the rational controls give normalized area intervals within [0.73852,0.74584] and [0.75365,0.76198]. Their sign is distinguishable even without measuring a transverse ruler directly. For the larger-area diagonal assignment the four-arm contrast divided by 4π lies between 0.01563 and 0.04690. [Integral bound](Survey.lean) · [Exact numerical certificate](shells.py)

The open step on the reference law is to count physical volume in such independently ranged thin shells, with its calibration and uncertainties, or to measure equivalent transverse proper areas directly. The zero-contrast theorem excludes several simple assignments from clocks and traffic on exactly the measured preparations. A measured radial focusing **sign** is insufficient to remove the remaining ambiguity. OW-19, OW-26 and OW-27 retain their open source-to-gravity premises.

## Replay

From this directory run:

~~~sh
python3 -I -S -B read.py
python3 -I -S -B shells.py
python3 -I -B acquire.py
~~~

The last command regenerates all twelve native exposures with NumPy and compares the decompressed books byte for byte. From the repository's Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/transverse_survey/Survey.lean`.
