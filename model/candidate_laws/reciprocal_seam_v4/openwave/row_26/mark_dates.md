# Date a weighed pulse at one fixed stop

**The arriving pattern of colour signs gives both the cost and its clock-weighted centre.** The observers need neither the pulse's programmed time nor its shape. The same rule works for overlapping coherent launches. A later appointment changes the spatial contribution by exactly the amount needed to keep the weighted energy fixed.

[Measured products in the simulation](mark_dates.json) · [Calculation](mark_dates.py) · [Exact checks](test_mark_dates.py) · [Transmission measurements](mark_crossing.md) · [Independent sign protocol](mark_limit.md)

## 2a · Only end readings

Take the same prepared equal-charge E,D paths and a single [signed launch](signed_marks.py) at unit load, with arbitrary real compact primitive g. Supply the same controllers, matched copies and phase axes. Hide the sign, pulse setting and translation from the decoder. Each side uses two continuing writes per sweep and keeps its appointment just before the A matching at sweep n. The common tap origin and clock conversion mₙ=1/8+n/N are supplied. In the N=960 examples the teams collect signs at holders 1342…1745 on each path, including the four original taps at 1542…1545. The common finite support bound is part of the protocol. All waves stay clear of the ends.

Use only the local measurements of the [finite transmission correction](mark_crossing.md), extended across this window. No pilot or reference path is needed. Count colour 2 or measure Pauli X,Y between 1 and 2, with Y|1⟩=i|2⟩. Each team has four settings.

* 0. Count at all sites. For a diagonal score use the coefficient at the detected 2, or zero on blank. Keep the blank frequency p₀ separately.
* 1. All X. For the real part of an off-diagonal entry i,j, i<j, multiply the two signs by that entry.
* 2 and 3. Repeat XY or XXYY starting at the left end. At separation one or two respectively the axes differ. For the imaginary part weight the product by minus the imaginary entry for XY, plus for YX.

Sum each score over the specified entries. This implements a Hermitian matrix on the one-2 sector, zero in expectation on blank. Indeed a product of signs exchanges two sites when exactly one is marked, and otherwise leaves the sector. No such term connects blank with a single 2. All trials count. Use **products of scores on the same pair**, in both orders of settings between paths.

## The decoder

Write A,B for the two matching turns, F=BA, R=Re F, S=Im F, taking Hermitian parts throughout. For shifts (S±x)ᵢ=xᵢ±₁ set

    a=(1−i)/2,     Q=Re[(S₊−S₋) B†/a],     L=(XQ+QX)/2,

where X now denotes signed A-cell index, zero on the first tap cell. Q uses the difference of the two completed transmissions. R needs settings 1,3, S needs 0,1, L needs 0,1,2. These settings cover the occupied window in the bulk. There every entry has separation at most two. Hence eleven joint choices suffice, counting both assignments and sharing (1,1). For example either setting involving counts on E also gives p₀ because E and D are blank together. Put

    U = F ⊗ F,     J = Im U = S ⊗ R + R ⊗ S,
    H = (L ⊗ R + R ⊗ L)/2.

Restrict scores to the occupied sector and extend by zero on blank. Average signed products, divide by the measured p₀, and report

    M = −N ⟨J⟩/p₀,     E = mₙ M + ⟨H⟩/p₀,     centre = E/M  (M>0).

The clock weighting comes from spatial transport. No fitted source coefficient enters. For known p₀, errors ε on each of the twelve assembled products per sum cost at most 12N ε/p₀ on M and (12mₙN+6)ε/p₀ on E. Include uncertainty in p₀ separately. The scores can be large, and these calculations establish no experimental precision.

## Why the time is recovered

On the unrestricted line, or inside the untouched collar, direct multiplication gives

    F† L F − L = 2 S,       U† H U − H = J.

For a check use a cell wave zʲ. Then B has diagonal a and off-diagonals c/z,cz with c=1−a. Q commutes with F and has upper row ((z+1/z)/2−1, i(1−1/z)) and opposite diagonal entries. Since X has commutator −z∂z with a shift symbol, the first difference is the symmetrized product of Q and −F†z∂z F. The [exact Laurent calculation](test_mark_dates.py) gives 2 S. This is a local identity. No cyclic position observable at a finite wall is assumed.

Let v be the real one-pair seed on the four taps of each path. Reversal T=(A†⊗A†)K, with K complex conjugation in the colour basis, fixes v, sends U to U† and sends H to −H. In particular J is even. For vⱼ=U⁻ʲv apply the preceding identity for the integer power j+k (use the inverse for a negative power) between vⱼ and vₖ. The two shifted vectors are v₋ₖ and v₋ⱼ. Reversal exchanges their labels back and negates the H matrix element, with the order exchange cancelling conjugation. Thus

    ⟨vⱼ,H vₖ⟩ = −(j+k) ⟨vⱼ,J vₖ⟩/2.

For a term of index i in the initial preparation, j=i−n. The indices specify packet translations, not later interventions. The pulse is ready before either appointment. Use the line identity first and then restrict to the supported packet. On the prepared branch √π Σ gᵢ vᵢ₋ₙ the price is the conserved Q(g) of [the action comparison](mark_limit.md). The matrix identity says E is its polarization Q(g,m g), precisely π Σ mᵢ hᵢ²/N for hᵢ=N(gᵢ₊₁−gᵢ₋₁)/2. This proves the equivalence to the independently measured signs for every such real g, including all cross terms.

## 2b · Fixed appointments distinguish translations

| Wide pulse | M | Spatial term at 360 | At 408 | E at either appointment |
|---|---:|---:|---:|---:|
| Earlier by 1/32 | 27.62439 | −.86326 | −2.24448 | 12.94893 |
| Centred | 27.62439 | 0 | −1.38122 | 13.81219 |
| Later by 1/32 | 27.62439 | +.86326 | −.51796 | 14.67546 |

The ratio 17/15 is recovered without retiming the protocol. Overlap is a control. Add a second primitive six sweeps later with amplitude +.75 or −.75. Treating the launches as a lottery would give the same centre in both cases. The measured dates are .50231392 and .50217514, and the energies 23.39014 and 19.96720. The centre is an energy moment, not an identification of each constituent.

This closes a source-clock comparison in the supplied units. A change of the common label origin by Δ would add ΔM to E. The appointment dependence here follows free propagation of the source. It gives no measured change of another signal's travel time, of proper area or of the [crossed clocks](crossed_tags.md).

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_dates` from the research repository root.
