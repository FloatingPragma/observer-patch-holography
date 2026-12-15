# A sky average with an inverse-radius profile

**C can read a nonzero source across the entire empty shell on the same two-sided field preparation.** C chooses one delay per trial and compares a bit there. Averaging the field amplitude first would give zero. The surviving profile is the enclosed energy divided by the reference radius. It uses an extended history of the centre. It predicts no change of a ruler by itself.

[Preparation and domain](pulse_curve.md) · [Field from directional currents](../row_28/current_field.md) · [Calculation](cft_source.py) · [Receipt](cft_source.json) · [Checks](test_cft_source.py)

## 2a · One question on C's clock

Use [the two compact pulses](compact_current.md), the same vacuum subtraction, and the canonical flat field ψ=Φ/m. Write T=m−½, r=|**r**| and x=r/m. On this radial preparation the central waveform is h(T) and the coherent displacement at (T,**r**) is the angular mean of h(T−ν·**r**). D independently estimates the static energy E=M/2 from velocity correlations, with M=π∫h². These units and delays are supplied.

For each query choose a uniform direction ν independently of the pulse and read C at delay u=T−ν·**r**. Equivalently choose a uniform direction cosine between −1 and 1. Smear the central field in time with

    fδ(y) = 3(1−y²/δ²)₊/(4δ),   δ=1/1280,
    X = ∫ fδ(y) ψ(u+y,0) dy,    hδ=fδ*h.

The [central vacuum norm](shell_readout.md#3-a-frequent-binary-answer-for-a-blind-survey) gives Var X=9/(16π²δ²). In the double integral the inside and outside contributions at unit width before division by 8π² are 3/2 and 3. The compact test is a limit of smooth tests in this norm. Spatial point sampling after time smearing also follows by the finite spectral norm. Require access to this quadrature on C's clock.

With L=4πδ/3 record yes with effect (1+cos(LX))/2. Blank probability is (1+exp(−1/2))/2. A fair shift ±√t hδ(u) multiplies the cosine mean by cos(L√t hδ(u)). The [bounded-reading tangent](thermal_curve.md#a-single-compatible-path) gives the **same derivative from either side** for the common regional preparation. Include every trial. Thus the slope p′ of the yes rate pooled over directions gives

    Pδ = −4πm exp(1/2) p′/L² = πm mean_ν hδ(T−ν·r)².

This operation needs no access to individual quantum sky factors. It uses radiality and known delays to sample their common classical displacement through C. It does not imply a tensor factorization of the local scalar algebra.

## The shell and a control

Over the [overlapping comparison window](../row_27/pulse_window.md), [T−r,T+r] contains the entire support of hδ with clearance. The smear fits the common diamond. The angular density in delay is 1/(2r), so

    Pδ = Eδ/x,       Eδ = (π/2)∫ hδ²,       Eδ → E.

Averaging hδ before squaring instead gives zero by oddness. A coherent test on the **local** empty shell is also blind. The random-delay comparison requires access to the central record over the whole interval, including times later than T. Comparisons can be assembled after delivery.

| Width | E from D | Eδ | Yes slope at x=1/4 | Yes slope at x=1/2 |
|---|---:|---:|---:|---:|
| 1/80 | 14.20217 | 14.06758 | −.00005632 | −.00002519 |
| 1/160 | 28.40433 | 27.36673 | −.00010957 | −.00004900 |

The last columns use m=.5/√(1−x²). With 2,048 equally weighted midpoint cosines, xPδ matches Eδ within relative 10⁻⁷ on the three tested radii at static times −.20, 0 and .13. Replacing the waveform by the [two-guide sign derivative](compact_current.md#2a--one-preparation-two-readouts) at step 1/10240 changes those power predictions by less than .1%. This uses fresh copies and shifted drive origins for the requested offsets. Freezing the turn gives zero. These are numerical checks of the drive and quadrature. The bit rates require the effective field apparatus and a sampling budget. An absolute error e in the slope costs 4πm exp(1/2)e/L² in Pδ.

## When the pulse crosses the rim

The energy interpretation can be checked without a vacuum exterior. Let W=r w for the smooth radial displacement w and let d=∂ᵣW, s=∂ₜW with the time derivative in T. The improved stress gives the energy for translations of the central static clock inside the sphere, taking positive orientation in increasing m,

    E_in = π∫[T−r,T+r] (½+y) h(y)² dy
           − (2π/3) W [mW/r + 2m d + 2r s].

Indeed the dilation m∂ₘ+r∂ᵣ has conserved current for the traceless flat stress. Its charge on the flat slice is 4π∫₀ʳ ρ²(m T_TT+ρ T_Tρ)dρ. Substitute w=W/ρ. The integrand apart from a radial derivative is π[(m+ρ)h(T+ρ)²+(m−ρ)h(T−ρ)²]. The derivative integrates to the displayed rim correction. Conservation and conformal transport give the same charge on the static slice ending at that sphere, namely ∫ q δTₙₙ dV, q=√(1−x²). All formulas concern the smooth first variation. The correction involves products of waveforms obtainable from excess covariances.

The first term equals 2πr times the angular mean of (m−ν·**r**)h² at the respective delays. At an enclosing empty rim the odd moment disappears and W=0, giving xP₀. At x=1/128 and central epoch .496 the wide wave instead gives 5.61049 before the correction and 1.92153 after it. The tests integrate the [propagated stress](rim_pulse.md) independently on sixteen cuts.

**2b · Remaining inference.** The reference chart sets the delay menu. The inverse-radius shape follows from that menu and compact support, so differentiating it cannot establish attraction. An independent [shell survey](shell_readout.md), the vacuum response and calibrated common geometry remain essential.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.cft_source` from RER and test the adjacent module with `-o consider_namespace_packages=true`.
