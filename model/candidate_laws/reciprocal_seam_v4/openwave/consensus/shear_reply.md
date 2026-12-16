# A later flag can detect the hidden sign

**A local choice on bank X changes a later joint reply differently on the two shear preparations.** No trials are discarded. The contrast changes sign between one and two pairs per bank, even with all signed launch means held fixed. It survives the many-copy limit at one sweep of lag and vanishes there at two.

[Calculation](shear_reply.py) · [Rates](shear_reply.json) · [Direct flag check](test_shear_reply.py) · [Two source profiles](shear_source.py) · [Guide operations](guide_control.md)

## 2a · Preparation and intervention

Use the same N=80, H=8 and 17 reversed pilot vectors vₖ as the sign comparison, with k=−8…8. A common translation by one sweep changes no overlaps. Write b₀,b₁ for the normalized sums of vₖ with the cubic and quadratic envelopes, respectively. Choose i=0,1 and σ=±1 independently and fairly. For arm s=±1 give X profile i with sign σ and Y profile 1−i with sign s(−1)ⁱσ. Hide i and σ. This merely relabels the fair sign for i=1. We interrogate the two banks directly, before any angular reconstruction.

At M=1 use the original pair launch. For M>1 **change the preparation** to M copies per bank with the same hidden choices. Each copy with profile j and sign e starts in

    cos λ Ω − i e sin λ bⱼ,       λ = asin(1/√M)/2.

This is a guide kick since the normalized envelope generator interchanges Ω and bⱼ. For Jₖ on the [paired guides](paired_moment.md) the conditional mean of ΣJₖ/√M stays e Im⟨vₖ,bⱼ⟩ because √M sin(2λ)=1.

Let Xₖ and Yₖ denote these normalized sums. Set θ=π/2, G=θ X₃ and F=θ(X₃₊ₗ+Y₃₊ₗ) at lag l=1 or 2. Run on fresh matched preparations.

1. Choose ξ=±1. Use V=exp(iG) and first flag r with Kᵣ=(I−iξr V)/2. If r=−1 apply V†. Pool both replies.
2. Continue on the same banks. Read the real flag for exp(iF), with mean O=cos F. Denote its plus probability by p(s,ξ).

The pooled map on O is

    (2O+V†OV+VOV†)/4 + (iξ/2)[cos G,O].

Thus 2[p(s,+)−p(s,−)] equals ⟨[cos F,cos G]⟩/i exactly. Compare this number on s=+ minus s=− to obtain D. Without feedback the ξ dependence disappears. Reading only X loses the arm difference. Alternatively read the two later sine flags separately and compare their **negative product**. This gives the same D since the omitted cosine product is even under reversing the Y sign for each fixed X launch.

| Pairs per bank | D at lag one | D at lag two |
|---:|---:|---:|
| 1 | +.00121839 | +.00307072 |
| 2 | −.00020749 | +.00044399 |
| 1,024 | −.00014359 | +.000000225 |
| Gaussian limit | −.00014331 | 0 |

The calculation retains both coherent alternatives for each first reply. Only one-copy matrix elements are raised to M. At one copy a separate replay uses the [sharp transfer](screen_return.md) and both final flags. Absolute error ε per probability costs at most 8ε in D. An allowance of 10⁻⁵ resolves the lag-one signs in the table. These are predicted rates at the controlled phase limit. The apparatus requires programmed reversible visits, calibrated phases, time for feedback and enough attempts.

## Why the limiting signal survives

Keep the 17 appointments fixed. Conditional on the hidden choices the independent sums converge to Gaussian fields with the original blank covariance and the stated mean shifts. Indeed conjugate any fixed kick word by the preparation kick. Its coefficient on the normalized sum tends to ±1/2 since √M λ→1/2. The [ordered product bound](field_sequence.md#a-quantitative-limit) applies uniformly to these bounded coefficients. With c=θ²Wₗ from the ordered sharp return, [F,G]=2i Im c. The limiting reply difference in each arm is

    −sin(Im c) ⟨cos(F+G) − cos(F−G)⟩.

For each term use the cosine of its conditional mean times exp[−(3θ²±2 Re c)/2], then average. W₁=−1/4−i/2 while W₂ is real. The lag-two control distinguishes a finite collective response from the limiting one.

**2a → 2b.** The intervention tests a nonlinear response on continuing prepared modes. The signed source changes the cosine averages even when the linear commutator is fixed. No detector time is inferred from the replay order. Identifying physical emission and reception, or a change of the [metric light front](../row_27/field_front.md), requires separate evidence.

## Can a local power of the field move the inferred front?

Here take the [continuum comparison](../row_28/current_field.md) on **one** canonically normalized scalar, at distinct points in the common flat chart. Use increasing m for the frequency convention. Displace the blank by a fair sign times √t times either (xz+s y)/√2 or (yz−s x)/√2 with equal weights. Require these smooth waves only near the observations. Write δ for the s=+ minus s=− slopes at t=0. The change of the two-point function is

    C(X,Y) = (x_X y_Y − y_X x_Y)(z_X − z_Y)/2.

For a fixed real polynomial P of degree d≥1, normal order against the same blank on both arms. In each coherent displacement f, Wick pairing across the two points gives

    ⟨:P(φ_X)::P(φ_Y):⟩ = Σₖ P⁽ᵏ⁾(f_X) P⁽ᵏ⁾(f_Y) W(X,Y)ᵏ / k!,

with k=0,…,d and W the blank ordered covariance. Take these powers as boundary values with the same ordering. The coefficient of Wᵈ is fixed, even after mixing. Subtracting products of means removes only smooth terms. Thus the change of either noise or response has at most pole order d−1. Moving the leading pole with a smooth nonzero coefficient would require order d+1.

**A signed null test.** Put σ=(|Δx|²−Δm²)/2 with Δm>0, so W=(8π²)⁻¹(σ+i0)⁻¹. For O=:φ²: the blank ordered comparison is 2W² and its change is 4CW. Since Im(σ+i0)⁻¹=−πδ₀(σ), the commutator divided by i gives

    R₀ = δ₀′(σ)/(16π³),        δR = −C δ₀(σ)/π.

For a=1/64 take Y=(1/2,0,a,0) and X=(1/2+√3 a,a,0,a). Both lie inside |m−1/2|+|x|<1/10. They are null separated and C=a³/2. A positive window across this part of the cone detects a negative response change. Weight it instead by σ² times a smooth cutoff equal to one near zero. This kills the change exactly. A moving δ₀′(σₜ) would contribute δσ/(8π³) on the cone against the remaining window, since σ²δ₀″=2δ₀. Use σ₀=σ and the same fixed test density. Allow smooth changes of gain and tails whose variation has transverse order at most one. A known conformal field gain multiplies the square comparison by the squared gains at both ends.

This is a distributional prediction on the calibrated field. At fixed smooth resolution the square commutator comes from the small-angle coefficient of the cosine test, since cos(λΦ)=1−λ²Φ²/2+⋯. A pointwise Wick reading needs the further smeared distribution limit, with the same calibration and subtraction before shrinking the windows. The finite table above makes neither that extrapolation nor a measurement of a displaced null surface.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.shear_reply` from RER.
