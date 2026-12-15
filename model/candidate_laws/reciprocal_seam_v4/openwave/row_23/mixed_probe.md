# Two colours give an exchange phase at three independently read pitches

**The phase changes, but a single dimensionless coefficient predicts all three.** It equals one in the stated normalization. Changing only the two-mark contact changes that answer while preserving every one-mark pilot. One setting also predicts a pulse on the [second-colour apparatus](../row_27/probe_change.md). This establishes an on-shell colour comparison. The colours have equal electric charge, so the result gives no threshold from a charged excitation.

[Raw means](mixed_probe.json) · [Calculation](mixed_probe.py) · [Symbolic checks and held predictions](test_mixed_probe.py) · [Charged transfer comparison](flow_vertex.md)

## 2a · What the holders read

Use one of the same prepared 24-holder paths, with fixed compensating exterior, internal flux zero and background colour 1. A visits 01,23,… and B visits 12,34,… . Count continuing writes including waits. Cells are A pairs. On fresh copies record local signs at 10,11,12. No reflection from an endpoint can enter these comparisons through write six.

Supply two counterpropagating waves. For input x and cell number j the left and right amplitudes before normalization are

    z^(j−5) (1,u),
    u=u(x)=(2x²−1+2ix)/(2x²+2x+1),     z=u/conjugate(u).

Use x>0 for the first wave and −x for the second. Denote their site lists by f and g, their right components by u and v. Every trial superposes the blank and a normalized launch with equal amplitudes. Xⱼ flips 1 and j, Yⱼ sends 1 to i times j and j to −i times 1. Score zero for the unused letter.

* On each one-mark launch record X₂+iY₂ at each tap at writes 0,1,2,6. Measure the two real means on distinct trials. The complex answer is the local amplitude. At 10 the ratio at two to zero gives the sweep phase λ. At zero the ratio 12 to 10 gives z with a common gain or after calibrating their relative gain. The product of the two measured sweep phases is Λ.
* On a two-mark launch at ordered sites i<j use amplitudes fᵢgⱼ and ±fᵢgⱼ for 23 and 32. Repeat interchanging f and g. The ± selects a symmetric or antisymmetric channel. No scattering coefficient is used to prepare either input. At writes 0,2,6 read (X₂+iY₂) at 10 times X₃ at 11. This gives the 23 amplitude at that pair because the only contributing matrix elements connect the two marks to the blank. Keep all trials, including zeros.

For each ordering form its pair answer at 2n divided by its own initial answer. Subtract Λⁿ to get Δ₊, Δ₋ respectively. The measured scattering coefficient is

    S = −(v/u) Δ₊/Δ₋.

The ratio v/u uses the ratio of the two single-wave 11-to-10 comparisons at zero. Stable complex gains at the different taps cancel, as does a separate stable gain on each pair input. The preparation phases, linear quadratures, order convention and relative single-wave alignment are supplied. A 10% gain change just at the first pair return on x=2 shifts S by more than .05.

## 1 · Why this removes the travelling phase

Set a=(1−i)/2, b=(1+i)/2. After A the one-wave components are L=a+bu, R=b+au. Direct substitution gives zL=uR and LR=λu with

    λ=(2x²−i)/(2x²+i)=exp(−iω),    0<ω<π.

Thus the input ratio on the next B pair is again u, and after B the original wave repeats with factor λ. This is the on-shell requirement, meaning the separate waves obey the free update. The group velocity dω/d arg(z) is 2x/(2x²+1) cells per sweep. Opposite x gives the same ω and opposite velocity.

For separated contacts the ordered products propagate independently. If both marks share an active edge, their actual phase τ is 1 in the symmetric channel and −i in the antisymmetric one. Combine the two **unnormalized** orders with coefficients 1,S. Compatibility at this contact is exactly

    τ(v+Su) = L₊ R₋ + S L₋ R₊.

Here the subscripts denote the waves x and −x. On a B contact both sides have the same extra factor since both spinors repeat up to scale. This proves the eigenwave identity throughout the interior for every complete sweep. At the chosen receiver it gives v Δ₊ + S u Δ₋=0, even when the two launched profiles needed different normalizations. These are coherent finite-wave tests, without an assumption of asymptotic particle detection.

In the symmetric channel the formula reduces for arbitrary distinct labels x,y to S=(x−y−i)/(x−y+i). In the antisymmetric channel S=−1 independently of pitch. For y=−x read D=√[2 cot(ω/2)] from the pilot. In the convention S=(D−ig)/(D+ig), the dimensionless coupling is g=−iD(1−S)/(1+S). The antisymmetric case has a singular inverse and is kept separately.

| x | Pitch in radians per cell | D | Symmetric S | g | g after extra contact sign |
|---|---:|---:|---|---:|---:|
| 2 | 1.038292 | 4 | (15−8i)/17 | 1 | −8 |
| 1.5 | 1.417253 | 3 | (4−3i)/5 | 1 | −4.5 |
| 3 | .678585 | 6 | (35−12i)/37 | 1 | −18 |

**A more direct interaction check.** Recover τ without inserting a gate angle. Write l and r for the measured one-write ratios to launch on left and right, so l=L and r=R/u for the first wave. Then

    τ = [l₊r₋ + S(u/v)l₋r₊] / [1+S(u/v)].

Use only n=1 at x=2 to recover τ. Insert that value into the contact equation with the other pilots. Both held S readings at n=3 agree within 10⁻¹⁰. This also works for an extra phase ζ multiplying both channels when 2 and 3 meet. Then τ₊=ζ, τ₋=−iζ. Using these measured phases in the [front comparison](../row_27/probe_change.md) predicts 128A=−8−8i−(11+i)ζ for the independent D7 to D12 impulse. The tests check ζ=1,−1,i. With ζ=−1 the effective g becomes −2x² even though the new contact phase itself is constant. A change in a fitted one-parameter description need not be intrinsic running.

**Resolution.** On these settings both |Δ| exceed .13 and the pair ratios have magnitude below 2. Suppose the complex means entering the ratios have relative errors at most 10⁻⁵. Each ratio then costs at most .000021 in relative error, Λⁿ costs under .000127 and each Δ costs under .00131 relatively. Propagating the four ratios in S bounds its absolute error by .003. These are simultaneous accuracy requirements. The receipt contains calculated means, without a sampling guarantee.

**Scope.** The transfer phases use cell translations and matched local records. The dimensionless g uses the stated dispersion coordinate. The bare phase and the independent pulse prediction constrain that choice, but do not select an electromagnetic running coupling, physical momentum unit or lightest charged threshold. OW-23 remains open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.mixed_probe` and the adjacent pytest module from the repository root.
