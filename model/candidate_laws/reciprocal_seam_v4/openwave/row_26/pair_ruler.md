# Can the wave and entropy instruments see the same source?

**On four specified stationary changes, yes.** Six observers can recover a local quadratic wave action from who exchanged a colour, which way the turn went and how much was exchanged. A conserved quantity of that action predicts the three earlier regional entropy derivatives for every change. The spatial coefficients of the action stay fixed. Interpreting a coefficient or a conserved quantity as the gravitational area or stress would require additional measurements.

[Calculated comparisons](pair_ruler.json) · [Experiment](pair_ruler.py) · [Independent checks](test_pair_ruler.py) · [Precision](pair_precision.md) · [Local density](pair_flux.md) · [Area](pair_area.md)

## 2a · How to recover a spatial operator

Use observers 288–291–290–481–483–480 in path order, numbered from 0. Compare the matched events of [the six-holder follow-up](six_radii.md), including one continuing record on a wait. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The receipt carries the parent digest and preparation. These are calculated experiments with a fixed exterior and supplied probes on the prepared guide. No age or physical length is assigned to a record.

Each holder has three equal-charge colours. Compare the tracial preparation I/729 and four changes t times the difference between a [specified marker mixture](six_radii.py) and its dephased version, t=1/128. The marker is one colour 2 among five of colour 1. Each preparation is separately stationary under both visits. All departures from the reference are confined to that one-marker block and leave its diagonal unchanged. Those restrictions matter even when most of the ensemble lies elsewhere.

1. On fresh copies choose a common ray from four bases and compare the signed answers of any two holders before a visit and across one visit. Use the same-time products again for the final comparison by stationarity. [Individual changes and cancelling pairs](pair_increment.md) recover each partner, including waiting ends, without naming the links in the decoder. The operator bound also covers nonstationary inputs if both simultaneous comparisons are taken.
2. For a partner j, write a for the initial i,j product mean and c for the two-time i,i mean. Then sin²θ=(1−c)/(1−a). Determine the sign of sin(2θ) with [two local phase tests](pair_sign.md) on fresh preparations or use the registered positive branch and check the conjugate prediction. This uses a common colour and phase convention. The discarded common electric phase and whole turns cannot be inferred from these differences.
3. Denote the two recovered involutions by A and B. All five preparations give A=(12)(34), B=(01)(23)(45), sin²θ=1/2. In the uniform control holding 288 out of B, both 288 and 291 wait. Changing the angle to π/6 in the A simulator control returns 1/4. The latter is a detector check with a changed law.

The [binary response action](response_action.md) predicts symmetric two-time products. Here those products identify contacts. The next predictions concern a different observable, the signed colour amplitude at every holder.

## 1 · The action and its scope

Write u for the measured complex impulse relative to the all-1 preparation. On the marker the registered gate for an entire disjoint layer X is

    U_X = exp(−iθ)(c I + i s X),      c = cos θ,   s = sin θ.

Here θ=π/4. A wait fixes the corresponding component. Set α=π/2−θ and zₙ=exp(−iαn)uₙ. At an A origin the next and previous fields are (s A−ic I)zₙ and (s B+ic I)zₙ. At B exchange their roles. Thus, with D the path Laplacian including just one neighbour at an end,

    zₙ₊₁ + zₙ₋₁ = s(A+B)zₙ = s(2I−D)zₙ.

A real action for the two quadratures, summed over counts with fixed temporal endpoints, is

    I = ½ Σₙ [ Σᵢ |zᵢ,ₙ₊₁−zᵢ,ₙ|²
                − s Σ_edges ij |zᵢ,ₙ−zⱼ,ₙ|² − 2(1−s) Σᵢ |zᵢ,ₙ|² ].

Varying either quadrature gives the displayed recurrence. Retain the measured first step as a constraint on initial data. Unrestricted pairs of initial frames would add solutions. This is a discrete action for a particular response field. A uniform physical impulse has constant u and zero source score even though the coefficient 2(1−s) is positive.

**What is forced?** For any constant rotation β in place of α the difference of the two recurrence matrices is 2i s cos(θ+β)(A−B). Equality requires α modulo π, and positive spatial weights select the branch. In the class with constant positive diagonal kinetic weights mᵢ, real symmetric nearest-neighbour springs kᵢⱼ and site potentials, comparing all launch columns fixes kᵢⱼ/mᵢ=kᵢⱼ/mⱼ=s. Connectivity fixes one common m, and the potential per m is 2(1−s). This leaves a common multiplier, endpoint terms and the choice of which physical field the detector represents. No readout fixes an absolute action unit here.

## An independent impulse test

Repeat the [local single-sender protocol](../row_27/local_wave.md) for every choice of sender. Replace that colour by (1±2)/√2 on fresh copies, where the numbers label basis vectors. At each chosen stop from 0 through 8 the receiver records X or Y on these two colours. Multiply the sign by the indicator that all five other holders report 1. All other results count as zero. Subtract opposite launches, divide by twice the independently calibrated all-1 probability b=1/243 and combine X+iY. The all-1 word is preserved. Conservation of colour counts and absence of cross-count coherences isolate the requested marker column. This comparison is available when the holders pool their records.

All 54 sender and stop combinations on each preparation return the predicted six complex values, including the waits. For example 290 to 291 at the first visit gives (1+i)/2. The conjugated turn predicts (1−i)/2. The tests also compare the first three counts with an independently assembled native sector. There is no fit to the late stops. The receipt stores the common impulse matrices in units of 1/256 and each arm's two-bit means in units of 1/147456.

## Which conservation law does the experiment test?

Take α=π/4 and let E advance a sequence by one count. The real-linear variation

    w = [exp(iα)E − exp(−iα)E⁻¹] z

is the centred difference of the unrotated u in the z convention. It is skew-adjoint in the real inner product and commutes with the action kernel s(A+B)−E−E⁻¹. Hence the quadratic action is invariant to first order up to boundary terms. Equivalently, both w and z solve the same equation. Substitution conserves the Wronskian

    Wₙ = Re[zₙ†wₙ₊₁ − zₙ₊₁†wₙ].

This is a discrete Noether charge for the stated continuous linear variation of the wave solutions. The symmetry is that of the quadratic action on unrestricted fields. It need not preserve the extra initial condition. For example at an A start with u₀ concentrated at 288, w₀=(1−i)(e₀−e₁)/2. Applying U_A to w₀ reaches site 2, while exp(iα)w₁=(U_B U_A−I)e₀ has no such component. Conservation of the pairing still holds on native histories. On the constrained launches let F be the ordered next two turns. Unitarity and period two give

    −√2 Wₙ = uₙ† [2I − (1−i)F − (1+i)F†] uₙ = Q.

The multiplier specifies the earlier local score units. It can be calibrated once on the launch at 288 with Q=2 and then held fixed. The [path identity](test_pair_noether.py) proves the last equality by expanding the [local score operators](stress_balance.md) and including the two ends, for every length ≥2 in the marker sector. The [phase test](phase_source.md) still rules out using Q as the constant generator of the sweep. A [delayed work test](work_echo.md) independently tests another spectral assignment.

**A local test is essential.** The [spatial current calculation](pair_flux.md) identifies the boundary term converting the site Wronskians into the measured local scores. That term vanishes on every stationary marker change here. It can even reverse a sign on a moving launch. With the stationary [three-marker control](one_visit.md) the sweep polynomial returns 4 and the directly measured score is 7. The full tracial background is outside the identity. Only the **differences** below use it. A [separate extension theorem](pair_extension.md) determines the local score on the full colour space under explicit locality, symmetry and conservation assumptions.

## Three regional predictions on fresh copies

On the unprobed preparations compare XᵢXⱼ and YᵢXⱼ with all four other holders reporting 1, counting other answers as zero. At each pair the difference from the tracial result in the first product plus i times the second, divided by two, gives the off-diagonal entry of the marker change. This requires the stated equal diagonals and absence of zero-to-two coherences. Use these entries in the impulse bilinear above by linearity. No simultaneous history of noncommuting readings is used.

Independently, the initial ray products h on 01,12,23 give odd probabilities (1−3h)/2. [Stationarity](one_visit.md) converts these into the local score profile. The two methods agree at every holder for all six interior time windows n=1 through 6. With Cⱼ the earlier [regional ticket counts](six_radii.json), the predicted changes per unit t are Dⱼ=(j/4) Cⱼ·Δq/t. The earlier measured entropy slopes in these units are 2400 j H′ⱼ/ln 2.

| Change | First three local changes per unit t, mirrored | Total | D₁ | D₂ | D₃ |
|---|---|---:|---:|---:|---:|
| Outer | (2,2,1)/12 | 5/6 | 3/4 | 29/4 | 111/4 |
| Middle | (0,1,1)/12 | 1/3 | 3/4 | 11/2 | 31/2 |
| Inner | (0,0,2)/12 | 1/3 | 3/2 | 15/2 | 35/2 |
| Even inner | (0,0,−2)/12 | −1/3 | −3/2 | −15/2 | −35/2 |

The [checks](test_pair_ruler.py) compare all twelve numbers with the existing entropy receipt, including the stored slopes. The original slopes were written from the moment formula. The [independent detector calculation](test_six_radii.py#L112-L145) recomputes them from the probabilities of local colour changes. These were known targets for a new derivation. The weights, reference and readout are supplied. Equality is a statement about the prepared comparison, including an actual distinction between changes with the same total. It does not prove stationarity of area plus entropy at fixed physical volume.

## 2b · What would make this a gravity measurement?

* **Area.** In a specified [static tube](pair_area.md) independent clock ratios, a volume standard and an end condition could determine relative areas. Here the impulse data even admit opposite signs at fixed volume. [A second scalar](pair_modes.md) would require more than another closed six-amplitude reading of these same two colour turns. [Staggered phase probes](pair_phase.md) test a supplied local response.
* **Stress.** Set the same local proper duration or strain perturbation independently of the source. Measure its work on two changes. [Two stress assignments](pair_stress.md) with the same total and boundary forces make different predictions. A chosen scaling of a gate is an apparatus input until that perturbation is identified with geometry.
* **Strength.** Carry the independently fixed area and work units through the finite implication on the same regions. Predict a second source's free-probe, clock and light readings without fitting the attraction. The present action supplies neither the physical normalization nor those premises. The inverse-square result and the light predictions remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.pair_ruler"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_ruler"
~~~
