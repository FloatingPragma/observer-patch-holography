# Four fresh record counts predict a fifth

**Synthetic controls only.** Count new production in the same comoving region on one calibrated clock. Use integrated weights over five consecutive windows of equal proper duration. Infer the nonnegative vacuum rate from the first four and reserve the fifth as a check. Include an expanding dust history with positive vacuum, expanding pure vacuum, dust alone and a one-unit change of the fifth reading. Test gain and offset changes, contraction and a clock error. The synthetic inputs are constructed with the formula known. No telescope data, first-arrival counts or memory hypothesis enter the inverse.

## When these counts measure expansion

A comoving receiver and the same neighbouring observers compare the identities of fresh events produced inside a fixed comoving region. Require complete coverage, one copy per production, a constant positive density per proper four-volume and an independently calibrated common duration Δ on their clocks. Use exact calibrated weights or expected counts. Shared background contributes a constant b per window. Neither a growing list of reports from one preparation nor a larger overlap measures this production. A changing detection efficiency can exactly imitate growth. A modular parameter needs a measured conversion to proper time.

For a flat expanding FLRW history with conserved pressureless dust and a nonnegative constant vacuum term put h = c√(Λ/3), M ≥ 0 and X = a³. With dots on proper time the Friedmann hypothesis gives

    (ȧ/a)² = h² + M/X,    Ẋ² = 9(h²X² + MX),    Ẍ = 9h²X + 9M/2.

The last step uses Ẋ > 0. At h > 0, X is a sum of two exponentials with rates ±3h plus a constant. The expanding solution has positive growing coefficient and nonnegative decaying coefficient, since their product is M²/(16h⁴). Integrate over each equal window. With a common positive gain g,

    nⱼ = b + g ∫[τ₀+jΔ, τ₀+(j+1)Δ] X(τ) dτ = A qʲ + B q⁻ʲ + C,    q = exp(3hΔ).

Here A > 0 and B ≥ 0. Differencing cancels C. Both terms obey the same recurrence, hence for dⱼ = nⱼ₊₁ − nⱼ,

    K = (d₂ + d₀)/(2d₁) = cosh(3hΔ),    h = acosh(K)/(3Δ),
    n₄ = n₃ + 2K d₂ − d₁.

This is exact for finite windows. Dust alone gives quadratic X and K = 1. Expanding histories require strictly positive, increasing increments. Also d₁/d₀ ≥ q, checked without taking a square root. These are necessary tests. Passing does not establish the matter law, clock, expanding sign, production density or physical identification. A static history gives no inverse. The cosh alone loses the sign. For pure expanding vacuum with b = 0, successive counts have ratio exp(3hΔ), the cube of the matched proper separation ratio ([Lean](Production.lean)). With dust, h is the vacuum term, and acceleration of a separation depends also on matter.

For equal **conformal** durations, dτ = a dη adds another power. The [fourth-root rule](../../../../../../paper/tex_fragments/SOURCE_NET_FLRW_RECORD_DENSITY.tex#L151-L190) uses congruent comoving windows with approximately constant profile, or a controlled shrinking-window limit, and a redshift law on the same clocks. The proper-window recurrence uses neither approximation.

## Controls and resolution

At unit duration take X = 1024 ln(2) (2^τ + 2^−τ − 2), start at τ = 1 with unit gain and add b = 2048 ln(2) + 17. The four weights 2321, 4241, 8273, 16433 give K = 5/4 and predict 32801. Raising only the held reading by one fails. Pure vacuum with a doubling per window gives the same hΔ = ln(2)/3. Integrated dust with X = 3τ² gives 7, 19, 37, 61 and 91, so even strictly increasing counts can give zero vacuum rate. A static source with detector gain doubling each time mimics the pure vacuum sequence exactly.

Use the [Level 202 calibration](../../../../../cosmology.py) only for sensitivity. Granting one Planck time per own committed record under [c6](../../../SPEC.md#declared-construction) and the screen as horizon gives 3hΔ = 2.28969 × 10⁻⁵⁷ across 7,904 ticks. Pure vacuum growth over that separation is about the same fraction. K − 1 is just 2.62133 × 10⁻¹¹⁴. For five equal whole-tick windows inside that span, Δ can cover 1,580 ticks and K − 1 is 1.04747 × 10⁻¹¹⁵. The third difference is 2(K − 1)d₁. With per-window weight error at most ε its error can reach 8ε. No such precision, qualified production sample or vacuum detection is claimed.

[Reader](window.py) · [Receipt](windows.json) · [Tests](test_windows.py). From the repository root use Python with the standard library and the local model.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.late_query
python3 -B -m "$p.window" | diff - model/candidate_laws/reciprocal_seam/openwave/row_28/late_query/windows.json
python3 -B -m unittest -v "$p.test_windows"
~~~

## Finite proof checks

[Window.lean](Window.lean) proves the recurrence, the unique growing root, the prediction of the fifth window and the dust limit. Its ratio is 2K in this note. For pure exponential expansion [Production.lean](Production.lean) gives a shorter test. If the production weights have no additive background and the same comoving endpoints have proper separation R, then n₁/n₀ = (R₁/R₀)³ = exp(3hΔ). Two matched production windows give a unique h. The third must have the same ratio. The positive second difference of R is R₀(exp(hΔ)−1)². No native record supplies these physical identifications merely by arriving later.

From the repository root run

~~~sh
cd Lean
d=../model/candidate_laws/reciprocal_seam/openwave/row_28/late_query
lake build Mathlib.Analysis.SpecialFunctions.Log.Basic
lake env lean -j 1 -DwarningAsError=true "$d/Production.lean"
lake env lean -j 1 -DwarningAsError=true "$d/Window.lean"
~~~
