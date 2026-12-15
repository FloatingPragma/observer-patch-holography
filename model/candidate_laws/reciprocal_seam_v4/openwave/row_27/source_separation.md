# Can a pooled response hide a different path?

**One launch can hide a change of direction. Two colour mixtures suffice to check the response on each of the three sharp charge histories**, under a linear handoff with fixed calibration. The signed late pilots have the same first arrivals on all three histories. When the lower ends at V, the unprobed electric change is zero. The change seen with the early electric loop comes from the source in this experiment.

[Readings](source_separation.json) · [Calculation](source_separation.py) · [Rank and controls](test_source_separation.py) · [Six contacts](aperture_delay.md) · [Early pilot](early_pilot.md)

## 2a · What to measure without sending the branch label

Use the [same registration](aperture_clock.md), Level 202 run `level202-r3000` of `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. This is a simulated follow-up. At six visits stop the release. H 1549354375 reads the distribution (v,h,g) of the lower at V,H,G from the two seam changes. Retain all trials. P 1549354416 and R 1549365868 receive the matched electric differences as in the two-stage protocol. They need no trial-by-trial pairing to H's charge outcomes.

At P8 and R10, separately at each write n, measure the half-difference of opposite unit late flux pilots on H8 and H2. Also take Y, the change from n−1 to n of the unprobed signal after subtraction of the frozen reference. The receipt lists these three numbers for P at one and two, then R at one through three. For each early loop setting use w=1/3 and 1. Reserve w=2/3 as a check on pooling. Its midpoint value follows from linear mixing alone.

Allow a different signed transfer row Lᵦ(n) on each branch b. It must be linear, invariant under a shift of the launch time and the same for both w settings conditional on b. Use a common field clock and gains, the same transfer for a pilot and a kick of the corresponding flux, and no unknown additive term after reference subtraction. These conditions hold for the retained free chart. A changed chart acting on the unsubtracted exterior could instead introduce a branch-dependent offset.

The change of initial electric field persists as a constant drive in the free recurrence. The signed incidences satisfy H0=−H8−H2. Each step adds a flux input

    z = −(ΔHV−ΔHG, −ΔHG)/3,
    z_V = (0,0),   z_H = (4/3,0),   z_G = (8/3,4/3).

Neither receiver has a direct electric jump. On branch b the raw response at n is the sum of Lᵦ(k) zᵦ for k=1,…,n. The first difference therefore reads Lᵦ(n) zᵦ, including beyond onset. Only the listed leading windows are simulated here.

## Which comparisons determine the transfer?

Order the six unknown entries by V,H,G and within each branch H8,H2. The two pooled pilot means and Y have coefficient rows

    (v, 0, h, 0, g, 0)
    (0, v, 0, h, 0, g)
    (0, 0, 4h/3, 0, 8g/3, 4g/3).

One arm misses an arbitrary multiple of (0,h,0,−v,0,0). This can add an earlier response on H2 while keeping both pooled pilots and all unprobed branch readings. At fixed early setting g is independent of w by the [two paths](early_pilot.md). Stacking a second arm with H probability k gives determinant 16g²(g−1)(h−k)³/9. Thus two are minimal for this pooled comparison with unconstrained branch rows. At (u,c)=(0,−2) both detunings vanish, h=k and the inversion fails.

At zero early loop and independently at (u,c)=(±1,−2), every recovered branch agrees to 2×10⁻¹⁴ with the [fixed late response](aperture_clock.md). P first sees (1/54,−5/216) at two and R sees (−1/324,67/23328) at three. The nonzero early settings test transfer across distinct electrical preparations. The largest inverse row sums are about 932, 1395 and 1571. With nominal inverse norm at most 1572, absolute errors ε per measured contrast and probability errors of total absolute size ζ per distribution, the coefficient matrix changes by at most 4ζ in maximum row sum. At the calculated responses the largest absolute coefficient is below .024. The inverse perturbation bound is

    1572 (ε + .096 ζ) / (1 − 6288 ζ).

For ε=5×10⁻⁷ and ζ=10⁻⁶ this is below .001, separating each leading coefficient from zero. This resolution target leaves room for weaker precursors. The exact zeros at earlier writes follow from the retained propagation chart.

## 2b · A held receiver comparison and its limits

If the same linear transfer holds on a new launch, the leading P and R readings have columns for H and G equal to (2/81,−1/243) and (1/54,−77/17496). Their determinant is −23/708588. Thus independent remote means recover both fractions, with inverse maximum row sum below 888 at exact calibration. The third follows by normalization. Reserve (u,c)=(0,−1) and w=2/3. The [two-receiver inversion](test_source_separation.py) recovers the charge tally there within 2×10⁻¹⁴ without a distance fit. This calculation generates both pooled receiver means from the same charge histogram. It checks the inversion under the assumed handoff. The earlier settings alone cannot establish that the handoff persists at the held setting.

This identifies two responses per arrival bin. Changes outside the span of these two pilots, hidden offsets, variable detector gains and a compensating change of physical delay and transducer timing can leave those readings unchanged. Even the [repeat-turn calibration](aperture_delay.md) needs its local self response. A geometrical angle, proper time and dynamical field evolution during the release remain separate identifications.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.source_separation"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_source_separation"
~~~
