# Can the two holders account for the work on a live contact?

**Holders 84 and 87 can agree on all their incident electric and matter readings in two releases while the changes of field energy differ by .00112004 radians.** A change of the pair's price based only on those readings cannot close both accounts. No contact switches during the test. The signed effect also survives a test that replaces the exchange formula by a general electric operation.

This is a prediction for the [experimental joint update](ACTION.md). The [registered tree](../../SPEC.md) has a fixed exterior. A graph bridge has zero response in this experiment. There is no inference that a visible field is necessary for mass.

[Calculation](neighbour.py) · [Predictions](neighbour.json) · [Tests](test_neighbour.py) · [Scalar proof in Lean](Neighbour.lean) · [Which changes are ruled out?](split_price.md)

## A pulse that misses both holders

Use the [same Level 3 preparation](SPHERE.md#what-observers-compare) on observer 0's complete registered chart. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The archive supplies the chart and contact, with the minimum-square incident mean, c5 fluctuations, isolation and pulses supplied on copies. Start the lower at 84 and the upper at 87. Hold the three compensating colours at 116, 344 and 119. Take one continuing comparison on the two participating clocks. Include a further free field count on separate copies where specified.

In electric thirds let B = h C A⁻¹ᐟ², p = A⁻¹ᐟ² Φ, K = BBᵀ and χ = 1/108. Here C is seam-by-face incidence, A contains face areas and h = 1/3. Use the first six-link face disjoint from the two holders with a nonzero response (Kd)ₐ on seam a = 123, oriented 84 to 87. This is face 37, with holders 81, 92, 86, 345, 350, 338. Its oriented circulation d has zero divergence. Among the two incident faces 40 and 41 it has inner products 0 and −1 with their columns. Thus dₐ = 0 and (Kd)ₐ = 1/9 exactly.

Prepare opposite displacements ±(d, α Bᵀd) of the electric and flux means, keeping the fluctuations. This additional magnetic preparation matters. It is an ordinary displacement on the zero-central-flux subspace. Set α to 0, 1/2 or 1. Compare the **change** in the complete field price χQ from each prepared launch to its own terminal reading. Let W be half of the positive-pulse change minus half of the negative-pulse change. Include the initial field price on each launch. This comparison does not price a device creating the pulse before release.

| Starting order or superposition | Change of probability at 87 | W at α = 0 | W at α = 1/2 | W at α = 1 |
|---|---:|---:|---:|---:|
| Lower at 84 | +.498844 | −.00097962 | −.00076982 | −.00056002 |
| Lower at 87 | −.498844 | +.00097962 | +.00076982 | +.00056002 |
| Strict difference | +.015846 | −.00003109 | −.00002445 | −.00001782 |
| Coherent sum | −.015846 | +.00003109 | +.00002445 | +.00001782 |
| Equal mixture or its parked control | 0 | 0 | 0 | 0 |

The mixed launch has [nonzero excess field energy](SPHERE.md) common to both orientations. The table measures only the part that reverses.

## Why the local price fails

Let P be the lower-at-87 indicator. In translated coordinates E = y + J eₐ P, with J = 3. Either orientation changes y by a circulation with zero on every link incident to 84 or 87. The electric gate is a common free electric phase times a matrix depending only on yₐ. It therefore carries the incident displacement to the same matter output with pre-magnetic displacements

    δE* = d,       δp* = (α−1) Bᵀd.

The common phase supplies the −Bᵀd. The magnetic step sends E* to E′ = E* + Bp* and leaves p* unchanged. At α = 1 both initial and final electric displacements are exactly d. They vanish on all links incident to either holder. The displacements commute with every matter and incident-electric question there, including the exchange with its charge write. Thus the two preparations agree in full distributions on that algebra at each stop. This assertion concerns terminal questions on copies. Initial face fluxes and records on the six other links do differ.

In particular adding any price on that local algebra, even one depending on those electric readings, gives the same change on both releases. On the sharp launch the difference in χQ changes is −.00112004356. The triangle inequality forces at least one total discrepancy of magnitude ≥ .00056002. A term sensitive to the initial face fluxes or to more remote readings would require another check.

## Predicting work from the motion alone

The field price is χ times Q₋(E,p) = ‖E‖² + ‖p‖² − sym(EᵀBp). [Undoing the magnetic shear](TwoFaces.lean) gives Q₊(E*,p*) at the terminal stop with the mixed term reversed. For any opposite displacements of a common ensemble all quadratic fluctuation terms cancel in the signed difference at that stop. Fluctuations can change between stops.

At α = 1/2 the shifted flux in each completed square p ∓ BᵀE/2 is unchanged. The remaining electric quadratic is Eᵀ(I−K/4)E. Only E*ₐ can differ from the launch before the magnetic step and the difference is J(P′−P). Consequently

    W(1/2) = −χ J (Kd)ₐ Δ⟨P⟩/2 = −Δ⟨P⟩/648.

[Lean](Neighbour.lean) checks the finite differences given the displacement and single-link write premises. This prediction holds for any electric gate obeying the stated translation rule with this pulse, even if the transfer probability depends on the preparation in a different way. A field-independent price of the two words, including the original exchange sign, cancels for every α. The two endpoint launches with their opposite changes are working controls. With no coupling to the circulation, or on true bridges, this differential test reads zero.

For the specific [joint exponential](ENERGY.md#why-the-sign-of-the-change-is-forced) let D be the integrated lower-at-87 projector during the electric factor. Write m = Δ⟨P⟩ and u = ⟨D−P⟩. Before the last shear p* = p − Bᵀ(E + J eₐ(D−P)). Expanding Q gives

    W(α) = −χ J (Kd)ₐ [(1−α)m + (2α−1)u].

The sharp launch gives u = .18144706. This is a force integral in the calculation. No intermediate time measurement or continuous observer clock is assumed.

## An independent electric readout

The signed pulse outcomes can be predicted from the **unshifted** copies. At launch and after one visit ask for electric means X and Y on the eleven seams in row a of K. At each stop also let a separate copy coast one free field comparison with no exchange and read the active link, Xc or Yc. Eliminating the unseen flux gives

    Z = 2Yₐ − (KY)ₐ − Yc
    m = (Z−Xₐ)/J
    u = −(Yₐ−Z−Xc+Xₐ)/(J Kₐₐ).

Here Z reconstructs E*ₐ using the coasting relation E_next = (I−K) E + Bp. The last line compares the magnetic increment to a freely held input. These formulas use no intermediate detector. The [receipt](neighbour.json) gives the two rows for each arm in that order, with the coasting result last. A calculation in field oscillators at occupation cutoffs 6 and 9 checks the independent two-word propagator and its electric derivative. Agreement of the inferred m and u is within 2 × 10⁻⁹ in this replay. This is numerical agreement.

A second check evaluates the full field quadratic of each displaced launch in oscillator coordinates. Let k be the eigenvalues of BᵀB/h² on the noncentral space, with axes V and ν² = k(1−h²k/4). The pulse adds x = VᵀBᵀd/(h k √κ) and momentum (α−1/2) h k x to the centred oscillators. Their displacement rotates freely in the first interval because the incident active electric difference is zero. Add the resulting means before squaring, retain the simulated covariance changes, and include the static price and measured exchange. The receipt's `displaced_prices` is ordered by stop, tilt, pulse (minus then plus), and the six arms above, with mixture and parked separate. Units are 10⁻¹⁰ radians. Common vacuum and initial gradient reference prices are subtracted. Exchange is off in the parked control.

On the sharp launch with α = 1 the two total changes are −.0015553503 and −.0026753939. Their signed half-difference agrees with the table within 2 × 10⁻¹⁰. The mixed launch instead changes by +.0008038455 for either pulse. The parked control gives zero on both. This is a direct numerical comparison within the supplied simulation.

At absolute error ε on each calibrated electric mean, the sum of absolute weights 4/3 bounds the error on Z by 13ε/3, hence the errors on m and u by 16ε/9 and 11ε respectively. Kₐₐ = 2/9. At ε = .001 the uncertainty on W(1) is below .000034, given exact pulse, covariance matching and gate assumptions. A separate estimate from complete field quadratics must resolve the difference on its own copies. No sample precision is claimed.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.joint_field
.venv/bin/python -B -m "$p.neighbour"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$p.test_neighbour" -o consider_namespace_packages=true
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/joint_field/Neighbour.lean)
~~~

Add `--mounted` to the first command to check the external archive.
