# A growing survey around each observer

**2b · Conditional result for homes 0 and 15.** Start with the events the two homes can match, their own clock readings and a rule assigning optical directions to signals. Each home can assign a distance and two angles to an identified reflection. The possible two-way readings in a finite clock interval form a ball centred on that home. The two descriptions of a shared event transform into one another wherever both apply. The surveyed ball can grow while inferred distances between comoving objects shrink. The de Sitter horizon has a fixed area throughout.

## Which comparisons enter

1. Match a launch, relay reading, reply and return using the [signed drives and thresholds](TRIPS.md). Each observer keeps its own origin for elapsed time. A launch after s complete writes is in the next opening. A threshold on write t uses that closing. Distinguish the two events at the relay if the response takes time. The later delivery of a journal lets others check those events. Its seal supplies no extra interval of the rolling clock.
2. Adopt the calibrated [round optical step](OPTICAL.md) and spatial bearings. Assume a first, direct light path, unit optical speed and either prompt reflection or independently corrected sender, relay and receiver delays. A threshold can depend on amplitude and pulse shape. Identifying it with a null arrival is an extra calibration.
3. Use the [two-channel assignment](../unison/round_screen/LATITUDE.md). A direction n on the screen and proposed signed latitude ψ give the four-component unit label N = (cos ψ n, sin ψ). The second channel supplies the odd latitude response in the assumed field transfer. Predictions at nonzero latitude require that transfer. They are not additional detector events. Using only equatorial labels leaves the out-of-equator directions untested.
4. Use the positive [zero-energy branch](ROLL.md) and the same calibrated transition as the unit for both clock and range. Let T be elapsed proper time in units of one common radius L with c = 1, translated so the minimum scale factor has T = 0. This is a coordinate convention. Each home must determine the offset of its own readings from that convention. The proposed calibration is

       T(η) = log tan(η/2),     0 < η < π,
       sin η = sech T,          cos η = −tanh T.

   Indeed r = χ⁻² = sin η after a phase shift and dT = dη/r. More generally, if a finite endpoint fit returns r = b sin η in the measured units, then ΔT = b ∫χ² dη = b Δphase/μ. The radius in raw phase units is μ/b. The coefficient called L in [the endpoint calculation](expansion.py) is b in this notation. Use the **edges** of the integrated bins for event times. Inverting a mean rate gives a harmonic mean of r. It is generally different from the midpoint value. Independent readings need compatible offsets, scales and orientation before changing clocks.

Under these premises a short scalar comparison with common units gives the closed metric

    ds²/L² = (−dη² + dΩ₃²)/sin²η = −dT² + cosh²T dΩ₃².

Equivalently a dimension-one scalar has gain sin η/L on this optical cylinder. Identifying that gain from the spin or [wave mass](PROBE.md) is a physical premise. The OPH [common-calibration proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1995) uses specific comparisons of centres, dilations and interval units. The following coordinate calculation alone cannot verify them.

## One home, one reflected event

Let nᵢ be the four-component unit label of comoving home i. For a reflection Q with labels (η,N), put

    dᵢ = acos(nᵢ·N),       uᵢ = (N − nᵢ cos dᵢ)/sin dᵢ.

The unit tangent uᵢ has two independent angles in the three-dimensional space perpendicular to nᵢ. At dᵢ = 0 no bearing is needed. The optical null condition gives central send and receive labels η₋ = η−dᵢ and η₊ = η+dᵢ. Conversely two calibrated stamps give the event epoch (η₋+η₊)/2 and the angular distance (η₊−η₋)/2. A bearing or a separately calibrated source label is still required.

For T₋ = T(η₋) and T₊ = T(η₊) form

    tᵢ = (T₊+T₋)/2,        ρᵢ = (T₊−T₋)/2,       xᵢ = tanh ρᵢ.

Here Lρᵢ is radar range and Lxᵢ is the radius inferred from sphere area. The half-angle identities give

    tanh tᵢ = −cos η / cos dᵢ,       xᵢ = sin dᵢ / sin η.

The two-way domain is dᵢ < min(η,π−η), equivalently cos dᵢ > |cos η|. Testing xᵢ < 1 alone also admits points on the antipodal side. If home 15 is the prompt reflector, its own central stamp is T(η), generally different from the radar midpoint t₀ assigned by home 0. For a nonzero relay delay first transport the two distinct events. Fitting dᵢ from a trip and then using it to reproduce that trip gives no independent range test.

## What grows

Suppose home i has clock coverage from Tₐ to Tᵦ. A return must satisfy

    Tₐ ≤ tᵢ−ρᵢ ≤ tᵢ+ρᵢ ≤ Tᵦ.

At a specified radar time tᵢ the permitted ρᵢ extend up to min(tᵢ−Tₐ,Tᵦ−tᵢ). Taking the union over the interval gives the closed ball of vectors xᵢuᵢ with

    |xᵢuᵢ| ≤ tanh[(Tᵦ−Tₐ)/2].

Every vector in this ball is realized by the *model's* radial null construction at the radar midpoint. Finite journals sample only the available addresses and times. With the initial mark fixed the sets of allowed readings are nested. This is a bound on two-way comparisons, independent of whether all those directions were interrogated. In optical labels the largest possible fixed comoving separation reached in that interval is (ηᵦ−ηₐ)/2. For a one-way message emitted no earlier than ηₐ the corresponding limit is ηᵦ−ηₐ. Neither follows from the number of delivery hops. The [inside-out count theorem](../../../paper/executable_observer_construction.tex#L1135) constructs different nested balls under a four-code hypothesis on logical counts.

To verify the radius interpretation, form auxiliary numbers from the readings

    X = sinh T,        Y = cosh T N,
    Aᵢ = nᵢ·Y = sech ρᵢ cosh tᵢ,       Vᵢ = Y−Aᵢnᵢ = xᵢuᵢ,
    X = sech ρᵢ sinh tᵢ.

They satisfy |Y|²−X² = 1. Differentiating gives −dX²+|dY|² equal to ds²/L² above and also to

    −(1−xᵢ²) dtᵢ² + dxᵢ²/(1−xᵢ²) + xᵢ² dΩ₂².

Thus the limiting horizon at xᵢ = 1 has area 4πL². Its radar distance diverges. A radial ruler along a slice of fixed tᵢ instead integrates to L asin xᵢ. These distinctions agree with the [central round-trip formula](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2031). A finite service that ends at settlement or saturation cannot demonstrate an eternal horizon.

By contrast, two identified comoving objects at fixed angular separation d have distance L cosh T d on a common closed slice. This decreases for T < 0 and increases for T > 0. Their light-travel observations need a comoving identification across epochs. The ratio of reception to emission periods for a fixed optical path tends to cosh T_receive / cosh T_emit. A growing survey by itself predicts no motion of any particular object.

For the [chosen zero-energy opening](PLAN.md) χ² = 5/3 and χ′ = −2χ/3 give sin η₀ = 3/5 and cos η₀ = 4/5, hence T₀ = −log 3. With the nominal Level 3 step δ ≈ 0.06147153, the minimum occurs 15.085 intervals after release. After 37 intervals the ideal two-way envelope reaches angular separation 1.1372 radians or areal radius 0.92784 L. The simultaneous comoving scale factor is then 4.5089 L. These are preparation predictions. The named `horizon` run starts its working clock after 158 active commits. Counting those preceding commits as clock duration would assign a different experiment.

## Two homes, one event

Let n₀·n₁₅ = cos D with 0 < D < π. Choose e tangent at 0 toward 15 and e′ continuing in the same direction at 15. A return bearing toward 0 is −e′. The remaining two axes can be aligned by parallel transport along the shorter arc. Then

    n₁₅ = cos D n₀ + sin D e,          e′ = −sin D n₀ + cos D e.

Split V₀ = z e + v with v perpendicular to the baseline plane. The **same** event has

    A₁₅ = cos D A₀ + sin D z,         z′ = −sin D A₀ + cos D z,
    V₁₅ = z′e′ + v,                   X′ = X.

Require A₁₅ > |X|. Then t₁₅ = atanh(X/A₁₅), x₁₅ = |V₁₅| and ρ₁₅ = atanh x₁₅. Normalize V₁₅ only for a noncentral event. Finally check whether both predicted stamps t₁₅ ± ρ₁₅ lie in the recorded interval. As a direct check, Q on the worldline of 15 has Y = cosh T n₁₅, so V₁₅ vanishes and both stamps reduce to its single T.

This map decomposes one set of auxiliary labels in two frames. Its inverse uses the reverse rotation. Changes through intermediate frames compose if the same frame choices are retained at each site. A single baseline leaves a rotation of the two transverse axes unresolved. Transporting axes independently around different paths need not agree. A moving centre would also require a velocity calibration.

For stamp errors bounded by ε₋ and ε₊, the errors in tᵢ and ρᵢ are at most (ε₋+ε₊)/2. The same bound holds for xᵢ since tanh is 1-Lipschitz. Near the new horizon the derivative of atanh diverges. If the allowed inputs include A₁₅ ≤ |X|, a finite second radar reading is unresolved. Reconstructing the relay at x₁₅ = 0 after determining D from that event is a coordinate check. An independent test holds D fixed and predicts another pair of stamps or another bearing.

No auxiliary label is a site in the repair. For any two matched events P and Q the two descriptions give the same inner product Y(P)·Y(Q)−X(P)X(Q), the same time orientation and the same assigned field comparison after transforming the detector axes. The overlap prediction depends on the same optical path, clock standard and inferred directions. The records still permit the [changing-detector alternative](../unison/round_screen/BULK.md) unless independent transported standards constrain those choices. A weight-one mass M gives an invariant interval M²ds² under a simultaneous rescaling ds² ↦ Ω²ds² and M ↦ M/Ω. Using that interval operationally requires a reproducible physical M. Equatorial mass readings alone do not fix its continuation away from the screen.
