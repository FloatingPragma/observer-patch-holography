# What can observer 481 recover from the next two contacts?

**The same undisturbed repeat rate .65 hides scores 7 and 4.** One unread parity mark changes the next repeat to .625 or .666667. On the entire [three-mode launch space](score_clock.md) this extra comparison recovers the missing contribution to all five local scores. For general stationary inputs one further setting suffices.

[Calculation](lapse_action.py) · [Measured probabilities](lapse_action.json) · [Exact checks](test_lapse_action.py) · [Pressure balance](stress_balance.md)

A [separate three-report protocol](history_stress.md) uses just one observer’s continuing colour history at 291 on the three-mode family.

## 2a · One spatial calibration

Use the [Level 4 follow-up](shared_relays.md) on 291–290–481–483–480 with equal-charge colours and fixed exterior. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The participants count continuing records from their agreed release, including waits. Number holders from zero and links from one. A visits 1,3 and B visits 2,4. The prepared launches and terminal instruments are supplied.

Write pᵢ for the odd probability at link i on its visit and pad p₀=p₅=0. On any input stationary over a whole sweep, the [local continuity law](source_transport.md) gives

    qⱼ = pⱼ + pⱼ₊₁ + x,      x = p₁ = p₄.

Indeed each link carries current just once per sweep. Summing the scores to its left shows that current has zero mean. Thus each mean q is unchanged even at the intermediate visit. At the inactive turn of i the zero current gives qᵢ−qᵢ₋₁ = pᵢ₊₁−pᵢ₋₁. Use q₀ = 2p₁ and q₄ = 2p₄. This argument allows arbitrary colour correlations.

Give each holder a small trial lapse variation fⱼ. Scale each contact duration by 1+λ(fᵢ₋₁+fᵢ)/2. Let D(f) be the mean of iU†∂λU at zero for the ordered sweep U, divided by two continuing counts. Omit input-independent electric terms. By the [registered generators](pair_clock.md),

    D(f) = (π/8) Σᵢ (fᵢ₋₁+fᵢ) pᵢ,
    (π/8) Σⱼ fⱼ qⱼ = D(f) + (π/8) x Σⱼ fⱼ.

For **every zero-sum spatial variation** the active contacts alone suffice. At the [end-work calibration](mechanical.md) this equal division is forced among linear rules assigning a pⱼ + b pⱼ₊₁ to every holder in score units. Test the first holder minus the second, then the last minus its neighbour on X below. The equations are −3a+b = a−3b = −2. No orientation symmetry was imposed. Bounded total time differences drop out on stationary copies over long runs.

For nonzero sum the constant term matters. Uniform f gives Q = 9x + 2(p₂+p₃), including the [extra end contribution](exposure.md). The next test recovers x without measuring either end.

## Read the response of the central pair

Use fresh copies. On link 3 at A let 481 measure whether it repeats its colour. On link 2 at B let 290 do the same. Each [calibrated repeat rate](live_source.md) r gives the active odd probability 3−4r. The first reading uses a separate copy so the second sees an undisturbed A. Compare two additional settings for that second reading.

* For m, measure parity on 481–483 before A without resolving either subspace. Ignore the result and count every trial.
* For e, replace the turn on that link by a booked full exchange in the terminal apparatus. Keep the other A turn.

Here m and e denote the resulting odd probabilities on 290–481. For an extra phase exp(−iθP₃) on the odd subspace, the second reading is F(θ) = m + b cos θ + c sin θ by expanding the two parity blocks. Thus F(0) = p₂, e = F(π/2), and F(−π/2) = 2m−e. The last setting would cancel the first inner turn, leaving the isolated comparison entering q₁. Consequently

    q₁ = p₁ + 2(2m−e),      x = 4m−2e−p₂.

Only the second equality uses stationarity. In particular the term e−m measures the signed phase derivative at zero. No continuously adjustable duration is required. The held readings at both ends and all [regional entropy slopes](regional.md) agree with these predictions on the stationary controls. At absolute error ε per repeat, the predicted x costs at most 28ε and each q at most 60ε. On the unsteady odd-link control the predicted x is .8125 while the first end gives .25.

## A pair of launches that defeats local duration alone

Use normalized U, X, Y of [the clock experiment](score_clock.md). Compare X to an unlabelled mixture of U with probability 1/3 and Y with probability 2/3. Both use three stocks of colour 1 and one each of colours 2 and 3. The undisturbed rates on **both central contacts** agree at every visit. Even arbitrary one-pair measurements agree if each whole launch also undergoes the same common-colour rotation average. This optional average makes each pair uniform within its two parity sectors. It preserves every sign rate. The exclusion concerns separate untouched pair marginals, leaving their ordered correlations available.

| Launch | Ordinary repeat at either central contact | Next repeat with mark | End repeat | q₂ | Q |
|---|---:|---:|---:|---:|---:|
| X | .65 | .625 | .60 | 7/5 | 7 |
| Mixture | .65 | 2/3 | 41/60 | 16/15 | 4 |

On the span U,X,Y the [dyadic check](test_lapse_action.py) gives exactly m = e with compression diag(0,1/2,1/2) in this orthonormal basis. Both inner effects compress to the same y and both outer effects to 2m−y. The local scores have the displayed stationary form even for coherent superpositions because the two occupied modes X,Y share the same phase and U has zero odd amplitude. Hence

    x = 2m−y,       q₂ = 2m+y,       Q = 18m−5y.

The two settings recover Q within 92ε. At ε = .001 the two intervals remain disjoint. On the common regional reference dropping e errs in x by more than .056. That simpler reconstruction is sector specific.

The innermost conditional entropy slopes toward X and the mixture differ by 2s/190 ≈ .005790 nats, with s from the [common reference](pair_clock.md). No linear or nonlinear calibration using just the two undisturbed central pair marginals can predict both. The measured response supplies the extra reading.

**2b · Limit.** The spatial test functions specify variations of the contact action. Neither zero sum nor a change of the measured pressure establishes a proper-volume constraint or a physical lapse. Applying [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) still requires an independent geometric variation and normalized stress on these records.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.lapse_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_lapse_action"
~~~
