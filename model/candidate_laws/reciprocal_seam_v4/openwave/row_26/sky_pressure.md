# Which radial pressure is compatible with the sky measurements?

**All central ball volumes can agree while local release readings disagree, even in sign.** The extra response needed for the conformal scalar is one radial derivative. The [signed measurements](sky_volume.md) determine its proposed source, including a flux integral independently recoverable from a density comparison. Testing the metric response itself remains open.

[Calculated comparisons](sky_pressure.json) · [Reproduction](sky_pressure.py) · [Symbolic and numerical checks](test_sky_pressure.py) · [Independent scalar stress](rim_pulse.md)

## 2a · A held comparison during the pulse

Keep the same sign trials, 960 sweeps per supplied time unit, the common time labels and the cubic reconstruction. C and D compare the inferred radial scalar ψ and its derivatives, up to a common sign that cancels in every product. These are follow-up expectations under the [radial field interpretation](compact_current.md). Take de Sitter radius one, flat conformal radius x, r=x/m, t=log m and H=1−r². Write

    u=mψ,     v=m²ψ_x=u_r,     z=m²ψ_m=u_t−u−rv,
    F=(v²+z²)/2 + uv/r,        J=∫ᵣ^∞ v(t,y)z(t,y) dy.

Derivatives of ψ use (m,x), those of u use (t,r). Only a domain through the outer edge of the wave is needed for J. Use a smooth radial solution with compact support inside the chart over the compared times. For mixtures average the quadratic readings before calculating the response.

At a marked event, release from rest at fixed areal radius R. Let D be the first change of −R² times the proper-time second derivative of R, divided by the same gravitational coefficient b used throughout. This needs a physical radius and an independently calibrated clock. At reference r=1/128 the predictions per unit squared displacement are

| Width | m | Volume prescription | Local correction only | Full stress target |
|---|---:|---:|---:|---:|
| 1/80 | .500 | 48812.25 | 4.169 | 4.169 |
| 1/80 | .504 | 7183.75 | −253.863 | 4.307 |
| 1/160 | .496 | −416499.26 | −92.362 | 15.568 |

These are **slopes**, potentially large for narrow pulses. The m column is the event's conformal label, so its static slice label is m√H. At r=1/4, m=.5, all three responses agree with the enclosed static energy. The checks include a direct finite difference of the metric on all six interior comparisons, within .02 of the algebraic release slopes. No finite-amplitude accuracy or achieved physical resolution is implied.

## 2b · What the volume test leaves free

Use the [volume prescription](sky_volume.md) in the coframe dm/m, dX/m. Denote its responses divided by b by

    L=4B+2(C−U)/r²,    −V (radial mixed),    2B (spatial),
    B=P+U/3,    U=2πu².

Here P is the unweighted directional power, V its radial first moment and C the weighted endpoint power. To preserve every central volume at first order, **add** 2A to L and −rA to the mixed term. The static radial tangent has coframe components proportional to (r,1), so its added contraction vanishes. No angular component changes.

For verification put R=r[1+bB] to first order, suppressing the perturbation parameter. The three radial metric variations in (t,R), divided by b, are

    a=L−2rV−2r²B_t,   c=−V−r²B_r−rB_t,   d=−2rB_r.

The blank metric is −H dt²+2r dt dr+dr². Define μ by δ|∇R|²=−2bμ/r at fixed R. Inverting and computing the rest geodesic acceleration gives

    μ=r(r²a+2rHc+H²d)/2,
    D=r²[c_t+r a_t/(2H)−a_r/2+2μ/H−ra/H].

The addition shifts (a,c,d) by (2HA,−rA,0). Thus μ is fixed and **D changes by −r²H A_r** even for a time-dependent A.

## The complete spherical comparison

Let n be the static unit time vector oriented toward increasing m, e the outward unit radial vector. Put W=P−rV. The three radial projections of δ(G+3g)/(8πb) are

    nn = (μ_r+r μ_t/H)/(4πr²),    ne = μ_t/(4πr²H),
    ee = (D−μ)/(4πr³).

These are geometric identities. For example in static time T=t+log√H, the fixed-T radial derivative is ∂r+(r/H)∂t. Use the spherical radial block
G_ab=−2∇ₐ∇ᵦR/R + g_ab[2□R/R−(1−|∇R|²)/R²], with the two-dimensional wave operator.

For the unmodified prescription, substitution gives

    μ=rW−2πr[u²+2ru(v+rz)/3],
    nn=T_nn,     ne=T_ne,      ee=T_ee−(H/r)(F_r−vz).

Here T is the independent improved scalar stress above vacuum. The [symbolic check](test_sky_pressure.py) uses only the radial wave equation. For a short derivation set l=u+rv, k=rz, a₀=l²+k², b₀=2lk. The two signed endpoint amplitudes times m are l±k. Hence C=2π(a₀+rb₀), rP_r=2πa₀−P, P_t=P+2π(a₀+b₀/r), rW_r=C−W and W_t=2π[2a₀+(1+r²)b₀/r]. Differentiate using z_t=2z+rz_r+v_r+2v/r. The three stress components before the static boost, in the conformal orthonormal frame, are

    z²/2+v²/6−u(v_r+2v/r)/3,    (2vz−uz_r)/3,    v²/2+z²/6−uv_r/3.

The static boost has speed r. Neither the connection nor these stress formulas use an assumed sourcing equation.

It follows that **A=−4π(F+J)** closes the radial comparison. This is the unique derivative within the added family, with the constant on each t slice fixed by zero correction outside the wave. For smooth data v is odd at the centre and z even, so both F and J are regular even functions. The angular components then follow wherever the identities hold on an open domain. The background G+3g vanishes, so the linearized tensor has zero background divergence. The improved stress is conserved on the free wave. Their normalized difference has only a common angular pressure p left by spherical symmetry. Its radial divergence is −2p/r, forcing p=0 for r>0 and by continuity at the regular centre. The proof is for smooth fields. The finite spline checks use interior evaluations and do not assume arbitrary smoothness at joins.

**Minimal discrimination in a two-coefficient family.** Allow A=−4π(c₁F+c₂J) with constants shared across times. At m=.5 the centred odd pulse gives u=v=0 everywhere and F_r≠0 at the listed radius. Agreement there fixes c₁=1 but leaves c₂ free. At .504 the wide pulse has vz≠0, forcing c₂=1. The table's local correction uses (1,0). Two independent scalar tests suffice in this family. One cannot fix both coefficients.

**One independent timing statistic per event if μ and b are established.** Use the [two nearby reflections](clock_balance.md) at independently surveyed fixed areal radii. Let j be the blank-subtracted slope of log[reflection spacing / geometric mean of send and return spacings], divided by the radial separation and by b, in the short-interval and short-separation limit. Then D/r²=Hj+2μ/H. The two travel terms cancel even for changing spherical geometry under that clock calibration. Thus the added term predicts a shift −A_r in j. This test needs a stable physical clock gain through each comparison, prompt replies and control of the limiting error. A source-dependent clock drift alone could spoil it.

## A second way to read J

Use the flat canonical density e₀=(ψ_m²+ψ_x²)/2. At **fixed x**, compare

    K(m,x)=∫₀^∞ y² e₀(m,y)/max(x,y) dy,     J=m³ ∂m K.

The flat wave equation gives ∂m e₀=y⁻²∂y(y²ψ_mψ_y). Integration by parts gives ∂m K=∫ₓ^∞ ψ_mψ_y dy. Using the improved flat density instead adds ψ²/6 to K by the radial Green identity, so subtract uz/3 from m³∂m K in that case. Two finite marks m±δ give an approximation, with error at most m³δ² sup|∂m³ K|/6 when this bound exists. The recorded cubic profiles at δ=10⁻⁶ give absolute differences below .0003 from direct flux integration. Density errors in K of ε at each mark can add m³ε/δ. These comparisons use the same calibrated field and common spatial labels, beyond one pooled sign frequency.

## What no local aperture can determine

At m=1/2 let d=1/32. On fresh trials choose the compact pulse centre m−d with probability 2/3 and m+2d otherwise, at width a=1/160. Compare the reflected lottery m+d or m−2d with the same weights. Calibrate the two arms separately and average their quadratic responses. The shifts are 30 and 60 sweeps at the tested resolution.

* For x<d−a the **entire local angular aperture** is quiet on an open neighbourhood of the event in the smooth model. No finite jet of that aperture distinguishes these preparations. At this m the canonical density agrees at every x by time reflection, whereas the flux changes sign.
* The first three moments of the mean squared pulse agree. In fact the reflected mean has the same total, first moment about m equal to zero, and the same second moment. Thus all enclosing central clock entropies agree. Nor do the enclosing P,V,C,U distinguish the means. A time-resolved profile on a wider interval could distinguish them.
* J differs. For a pulse earlier by l, let g be its centred compact primitive. At the positive-radius shell ψ=−g(l−x)/(2x). Thus J=−m³ L(l)/4 throughout the cavity, where integration by parts gives

      L(l) = ∫[−a,a] [g′(y)²/(l−y)² − 3g(y)²/(2(l−y)⁴)] dy.

  The later pulse has opposite J. Divide L by ∫g′². Its upper bound is 1/(l−a)². A lower bound is 1/(l+a)²−6a²/[π²(l−a)⁴], using the Dirichlet interval inequality. At d=5a these give 2L(d)>L(2d). The finite cubic reconstructions broaden the supports. The [test](test_sky_pressure.py) verifies that x=1/64 is still inside both quiet regions and gives mean J≈−281.255 and +281.255.

This distinguishes the shift tied to the **exterior time convention**, not the local acceleration. Inside the empty cavity the missing term is constant in radius. In (t,r) coordinates this added metric is the infinitesimal time relabelling t↦t+b f(t) with f′=−A(t), locally. The derivative needed for the local pressure is already available from the aperture jet.

## Absolute versus differenced area balances

There is a conditional check on the [Weyl ambiguity](shell_scale.md). Use two distinct **enclosing** radii at the same static slice label m₀. Let M,E,P₂ be the pulse moments π∫sⁱ h(s)² ds for i=0,1,2 and K₀=(P₂+m₀²M)/(2m₀)>0. The absolute interior prescription gives δArea at fixed volume equal to −8πb(E−qK₀)/R, q=√(1−R²). The [clock entropy](compact_current.md) is 2π(E−qK₀)/R. If the spherical exterior has mass bE and vacuum Ricci, then the extra Weyl entropy derivative is 8πξbE/R. With no other varying terms, stationarity requires

    (1−4ηb)(E−qK₀) + 4ξbE = 0.

At two different q and bE≠0 this forces ηb=1/4 and ξ=0. This uses the **absolute** volume response through the source. The annular difference alone loses the K₀ term. Even with both absolute balances, rescaling b and inversely rescaling η leaves their product fixed.

**What remains.** The coefficient function A was solved for by imposing the pressure target. This constructs a consistent response and a falsifier. Independent area, clock or release records still have to select it and fix b. The spherical calculation supplies no causal dynamics for implementing the radial integral and no measurement of gravity by the colour guides.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.sky_pressure"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_sky_pressure"
~~~
