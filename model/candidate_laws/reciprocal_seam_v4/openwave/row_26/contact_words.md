# Which holder has the original colour?

**For one contact the history and the two final colours give the same entropy response.** A separate phase pulse predicts its sign and size. Over five visits this gives a measurement of the conserved longitudinal source for every colour preparation on the guide.

[Probabilities](contact_words.json) · [Calculation](contact_words.py) · [Checks](test_contact_words.py) · [Scalar proofs](ContactWords.lean) · [Joint trial](contact_clock.md) · [Independent receiver](word_survey.md)

## 2a · What the observers compare

Use the [Level 4 path](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are prepared trials on its equal-charge contacts with a fixed exterior. Count each holder's continuing records, including waits, from release. A serves links 1 and 3, B serves 2 and 4. Alternate. Leave the evolution intact until the tested visit. Supply a fresh preparation per stop and instrument, alignment and one of the [four complete bases](mechanical.md) uniformly. Compute entropies in nats conditional on settings, then average.

* **In time.** The first holder reads x just before the contact. After it both report whether they hold x. The three possibilities j are both, second alone and first alone, numbered 0, 1, 2. Both missing x has zero probability. The shorter record keeps x and whether the first holder changed.
* **Across the contact.** Omit the initial measurement. The first holder reports x after the turn. The second reports same, successor or predecessor in a supplied cyclic ordering of the colours. Reverse this ordering with probability one half and retain the setting. The shorter record keeps x and whether the second reported successor.

In both instruments the short bit selects j = 1. Keep all nine full answers, including both ways to say no. A yes has one completion and a no has two. These are report counts. The two ways a mismatch can finish in time have identical effects at half exchange, so counting answers alone cannot establish the dimension of any external space.

## Why the slopes agree

Write P = (I−Swap)/2, p for its mean and T = I−(1+i)P for the registered turn with the common phase suppressed. At fixed basis write X for the projector onto x. The nine time effects are

    X ⊗ X,    X ⊗ (I−X)/2,    X ⊗ (I−X)/2     for each x.

The across effects are the nine ordered colour projectors pulled back by T. Sum over x and average orientation. Because the agreement projector commutes with T, both instruments give agreement and two halves of disagreement. Their full joint tables need not coincide. The four bases average agreement to (I+Swap)/4 = (I−P)/2. Thus either averaged bit rate is b = (1+p)/4, even in the presence of correlated spectators.

At a pair reference I/9 every full probability is 1/9. Write H for the entropy of the six shorter answers, Z for the conditional entropy of the missing detail and C = (1−b) ln 2 for the mean log number of completions. For every input,

    H + Z ≤ H + C ≤ ln 9.

The two gaps to ln 9 are the mean relative entropies of the full and short tables to their references. At the reference they vanish. Differentiating gives, on every normalized variation,

    δH = −δZ = −δC = ln(2) δp/4 = ln(2) δ⟨(π/2)P⟩/(2π).

[ContactWords.lean](ContactWords.lean) proves the entropy tangent including zero bins, the short bound and saturation per colour, the derivative with its normalization term and the scalar calibration. Summing over x removes the normalization term. The [instrument tests](test_contact_words.py) check the matrix identities and all 243 native columns. The action in this formula reads the [longitudinal trace](stress_balance.md). To read the conserved source requires additional visits.

## Tests on independent copies

Mix a fraction t of an unlabelled trial into the reference and take the slope at zero. On unmarked trials the [two signed pulses](mechanical.md) give a hit contrast S = (3p−1)/6. The predicted local slope is ln(2) S/2. For the conserved measurement draw one of thirteen tickets uniformly and retain its setting. The [five-visit identity](source_transport.md) prescribes outer and inner multiplicities (2,0), (2,1), (1,2), (2,1), (2,0). The weighted sum of odd rates is Q and Q at reference is 13/3. The pooled entropy slope is ln(2)(Q−13/3)/52.

Use [opposite phases of the 481 and 480 marker](edge_calibration.md) and the unread location control. At the first B, 483 compares with 480 on link 4.

| Launch | p | b | Local H′ | Q | Pooled H′ |
|---|---:|---:|---:|---:|---:|
| Plus | 1/8 | 9/32 | −.03610142 | 2 | −.03110276 |
| Minus | 5/8 | 13/32 | +.05054198 | 3 | −.01777300 |
| Unread | 3/8 | 11/32 | +.00722028 | 5/2 | −.02443788 |

With .0001 absolute error per pulse hit the predicted local slope has at most .000070 error, before uncertainty in the preparation or entropy comparison. The receipt also tests [U, X and Y](score_clock.md) with Q = 0, 7 and 6. Divide packed readings by 10¹⁰.

## What could have failed?

With d colours and turn angle θ the three time rates on the uniform reference are 1/d, (d−1)u/d and (d−1)(1−u)/d, with u = sin²(θ/2). Equal rates require d = 3 and u = 1/2. The smallest positive angle is π/2. Reversing the angle passes this particular test. No exchange and full exchange both fail. The [independent transmission](word_survey.md) gives a second selection test. The choice of bit matters too. Singling out agreement gives slope −ln(2) δp/2. The experiment fixes a readout convention.

## 2b · Which premise does this settle?

This supplies a saturated [finite record bound](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016-L1054) and its source response. A [clock test](../row_27/word_clock.md) distinguishes this derivative from modular evolution. On charged bridges [three delays](charged_words.md) require a different calibration, while a [single pulsed receiver](charged_gain.md) gives a common action contrast under specified settings. An independently measured area, fixed proper volume and common stress normalization remain open under [G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.contact_words"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_contact_words"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ContactWords.lean)
~~~
