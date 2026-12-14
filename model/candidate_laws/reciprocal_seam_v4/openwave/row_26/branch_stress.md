# The three ends agree, but the action differs inside

**There is a finite obstacle to extending the path stress to this junction.** On two prepared releases every untouched end pair gives the same local statistics at every stop. Only the 481–483 contact changes its mean cost. A single unread mark at 291 exposes the difference. Two end pairs can predict the entire stationary mean and the interior reading within seven records.

[Replay](branch_stress.py) · [Frequencies](branch_stress.json) · [Exact checks](test_branch_stress.py) · [Path balance](stress_balance.md) · [Junction and native calendar](junction.md)

## 2a · The held comparison

Use the [Level 4 junction](junction.md#1--release-the-third-contact) on 291, 290, 481, 483, 480, 482 in that order. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the same fixed exterior and compensated colour on 482. A visits 481–483 and 291–290, B visits 483–480 and 290–481, C visits 483–482. Every holder counts its own continuing records from release, including waits. These are simulated follow-ups. One colour differs among the six. Supply the launch coherences and unlabelled mixtures described below.

Use fresh copies. Let a and b be odd probabilities at the first 291–290 and 483–480 contacts. Each is 3−4r from a [colour repeat](junction_marker.md) by 290 or 483 respectively. For aₖ, leave an unread parity mark immediately before that first 291–290 visit, preserving coherence within both outcomes. Read the same pair's repeat k sweeps later. Define bₖ likewise on 483–480. No other marking or reset occurs. Include all attempts.

For **every sweep-stationary one-marker input** the odd probability h on 481–483 and the sum D over all five appointments satisfy

    h = −10a + 19b + 8a₁ − 16b₁,
    D = −11a + 26b + 14a₁ − 20b₁ − 4a₂.

Thus h takes four settings through record five, D five settings through record seven. Hold out the ordinary repeats measuring h and the full sum directly. At absolute error ε per repeat these predictions cost at most 212ε and 300ε. At ε=.0001 both resolve the contrasts below even allowing separate direct errors.

| Trial | All three ordinary end repeats | 290 repeat with first mark, record four | 483 on held 481–483 | D |
|---|---:|---:|---:|---:|
| Plus | 17/24 | .70607639 | 493/720 | 167/180 |
| Minus | 17/24 | .71059028 | 527/720 | 133/180 |

For one marker initially localized at 291 the formulas instead return −3 and −2, while the direct readings are 0 and .75. This is a failure control on stationarity. In both calibrations each appointment contributes π/2 times its odd probability in radians to the ordered exposure derivative. The common electric waits cancel in differences.

## 1 · Exact calibration and preparations

Strip the scalar electric phase and let U be the ordered sweep of turns (I+i Swap)/(1+i). For each contact let P be its odd projector pulled back through earlier turns in the sweep. A mark followed by a reading k sweeps later has effect

    B = (U†)ᵏ P Uᵏ,     M = (B + (I−2P) B (I−2P))/2.

The check multiplies the six-dimensional matrices over Gaussian rationals. The columns Uʲ applied to the marker at 291 for j=0,…,5 have determinant −1/256. Thus every matrix commuting with U is a polynomial in U, by matching its first column and commuting through this basis. The two decoder identities hold in trace against every such power. The coefficients were obtained by solving these linear equations. The five columns of readings have rank five, forcing the weights within this menu.

For the two trials use ρ± = (60I ± Y)/360 with

    Y = Herm[445I − (315+719i)U + (−426+438i)U² + 296U³].

Herm takes the Hermitian part. These controls were selected for equality at the ends. The characteristic polynomial of Y is z(z−38)(z²−44z+372)(z²+82z+1338), giving trace zero and spectrum inside (−60,60). It kills the uniform coherent marker. The traces against the five pulled signs in appointment order are 34,0,0,0,0. The three bare end signs also have zero contrast at **each** of the three origins. For equality of entire pair marginals apply a common random colour rotation to all six holders in each trial and withhold its setting. Each pair then has uniform weight inside its even and odd subspaces. This averaging preserves all the rate tests.

## 2b · Why changing branch angles cannot repair one proposed balance

Test the following class on the full six-holder colour space.

* The total energy Q is conserved at sweep boundaries and is a sum of instantaneous observables each confined to a connected proper subset. Apply the same rule across preparations.
* Mean momentum balances with no additional body force or junction reaction. For each holder i at fixed proposed position xᵢ let Kᵢf be the outward vector impulse through a face at x_f, opposite on a shared face. Require the integrated spatial stress trace to be Σᵢf (x_f−xᵢ)·Kᵢf. This is the first spatial moment rule, including half cells at walls on the unit path. Each exterior wall impulse is determined by its own instantaneous terminal pair, with any fixed phase-dependent calibration.
* Use the [ordered local trace normalization](stress_balance.md) over the three visits. The sweep mean of energy less spatial trace is 4D/3 in sign units. Compare the same geometry, common subtractions and periods throughout.

The [proper-subset rank certificate](junction.md#why-the-history-matters) forces the rotation-averaged conserved sum into the span of identity and the sum of all pair odd projectors. On the one-marker space that latter sum is three times the projector off the uniform marker. Therefore the two averaged preparations have **equal Q**. This inference requires conservation on the full colour domain, even though only the one-marker launches witness failure.

By momentum balance Σᵢ xᵢ·Δmᵢ = −Σᵢf xᵢ·Kᵢf. In the spatial trace the terms at shared x_f cancel. Averaging over a stationary sweep removes the momentum moment change. Thus the mean spatial trace is just the sum of x_f·Kᵢf at exterior walls. The equal terminal marginals give equal wall terms at every phase, regardless of angles. Yet the measured difference required of energy less trace is **34/135**, or **17π/540 radians per continuing count** in the action normalization. Even a separate fixed weight on each active contact fails if the weight at 481–483 is nonzero. No positivity assumption on the putative energy was needed.

## What histories can supply

On the one-marker space even for a moving launch, the [positive 24-sweep lottery](junction_marker.md#1-and-2a--why-waiting-finitely-suffices) works for each contact individually. Choose the sweep with the recorded `SMOOTH` weights, then read that contact's repeat. The integer check verifies shift invariance **separately** on all five effects. Hence each mean p̄ is its conserved infinite-time average by the same finite telescoping argument. Assign each holder (2/3) times the sum of its incident p̄. The six readings are positive and sum to 4D∞/3. Together with zero currents they satisfy a static balance for the averaged trace. This construction discards motion. Its detector uses histories and no instantaneous pressure is inferred.

An interior reaction, correlated or delayed wall readings, an energy reconstructed through histories, or a different geometric coupling can evade the exclusion. The repeat contrast with a mark demonstrates that such histories can contain relevant information. A spatial embedding, proper times and the [gravitational source identification](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) remain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.branch_stress"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_branch_stress"
~~~
