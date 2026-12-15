# From two launches to a radial profile

**An observer at each intervening radius can test the inverse square from a common starting signal.** The observer compares the signal with a blank trial. Two starting radii cover the whole proposed band in the available reference window. The test works with an oblique ray or, separately, two clock marks and a weighted event count. It needs no sign assumption on the intervening curvature.

[Calculation](prefix_test.py) · [Conditional examples](prefix_test.json) · [Ray, timing and precision checks](test_prefix_test.py) · [Alternative with only two averages](one_ricci.md)

## 2a · What each receiver contributes

Take the same stationary spherical band and preparation as in the [angular test](angular_release.md). Use independently surveyed areal radii, a unit reference horizon and q²=1−r². Write δ for the first change with squared drive amplitude. Inner at radius u sends either of the following on matched repetitions. A prefix ends at any surveyed radius r>u along the same path.

* **Optical.** Send an outward ray with fixed launch sine 1/2. At each crossing record incidence θ from the outward radial direction and azimuth Φ. Use h(r)=δ log sin θ(r) and k(r)=δ log ∫ᵤʳ x³ cos θ dΦ. Preserve the path identity and its coverage. Use fresh copies for destructive readings.
* **Clocks and counts.** Send two tagged radial fronts. Use h(r)=δ log(Δsᵣ/Δsᵤ) on the two local proper clocks and k(r)=δ log(Cᵤᵣ/Δsᵤ). The relays count shared events between the fronts once, weighted by u/x up to radius r. The [count identity](release_count.md) requires stable proportional sampling of proper four-volume, common coverage and clock calibration. Ordinary journal entries do not automatically qualify.

On either route form

    Qᵤ(r) = q(r)² h(r) + (r²−u²) k(r),      Qᵤ(u)=0.

A second observer at w between u and r can check the same comparison from w by subtracting Qᵤ(w). Fresh emissions at every w are unnecessary. No synchronization of clock origins or measured motion of a falling probe enters this formula.

## 2b · When would this suffice?

Assume one metric −N²dT² + dr²/F + r²dΩ², reference N=√F=q, common to the signals and geodesically released probes. For n=δ log N, p=δ log √F put j(x)=δ log(cos θ dΦ/dx) on the oblique ray. The [null integrals](angular_release.md#a-short-proof) and the [independent volume calculation](release_count.md#proof) give

    h=n−n(u),      j=h−p,      δF=2q²(h−j),
    (r²−u²) k(r)=2∫ᵤʳ x j(x) dx.

The fixed sine makes h(u)=0. At release a=−F ∂ᵣ log N in the probe's proper time. Consequently

    Qᵤ′=(q²h)′+2rj=q²n′−2rp=−δa,
    D(r)=r² Qᵤ′(r),      Qᵤ(r)−Qᵤ(w)=Q_w(r).

Determine E on the [earlier signal](incoming.md) and G from an [independent calibration](shell_scale.md). The test is **Qᵤ(r)=GE(1/u−1/r)** on every prefix, with the same GE across the two launches. For continuous D this implies D=GE throughout the covered band, by differentiation. Equivalently, −δa=GE/r². No exterior field equation is used. This strengthens the [all-subinterval criterion](release_count.md#which-single-equality-would-close-the-averaged-prediction) by reducing the required starting stations.

## Coverage, false positives and errors

Use [.20,.35] and [.35,.50] on independent repetitions of the same stationary response. The [reference window](release_count.md#double-both-radii) is [−.15,.13]. Even a radial blank flight across [.20,.50] takes at least atanh(.50)−atanh(.20)=.34657, exceeding .28. Two oblique flights with sine 1/2 take .175384 and .201119. Both fit with starts at −.080 or −.075. Radial pairs fit too. These strict margins persist for sufficiently small smooth changes. The support window alone does not establish stationarity.

The numerical check uses three prefixes per launch on each of the earlier exterior and wave controls. It follows one Hamiltonian ray per arm, stopping the integral at each crossing, and separately integrates the weighted four-volume and proper spacings. The two Q estimates agree within 2×10⁻⁸ in these examples. Subtraction recovers the two earlier band means, including the .40 to .50 segment reached here from .35.

For a control set N²=F=q²+2t(−1/r+B), where B=sin⁴(10π(r−.25)) inside (.25,.35) and zero elsewhere. Compare with B=0. All k readings are unchanged because N/√F=1 and neither start moves. The two old band means and the two new end values agree. Yet Q changes by B itself. **The .30 receiver gives 8/3 instead of 5/3**. This control matches those summaries, without requiring identical total azimuth or flight time.

For finite coverage set y=1/u−1/r. Then dQ/dy=D. Between two sampled prefixes with width Δy and absolute Q errors ε₀, ε₁, the measured secant differs from D anywhere in the interval by at most

    (ε₀+ε₁)/Δy + L Δy/2,

provided D has independent Lipschitz bound L in y. Integrate L times the distance to the point over the interval to get the second term. A linear D and opposite errors attain the bound at an endpoint. For fixed radii, Q error is at most q² εₕ + (r²−u²) εₖ. Include survey, finite-drive and interpolation errors separately, and propagate the independent strength uncertainty. Without regularity control a smooth bump in a gap can preserve any finite table. An experiment gives a pointwise conclusion only with the stated coverage or a theorem for the missing radii.

**Status.** These are checks on supplied geometries. Neither a calibrated change in the physical records on v4 nor an unfitted gravitational strength has been established here.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.prefix_test"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_prefix_test"
~~~
