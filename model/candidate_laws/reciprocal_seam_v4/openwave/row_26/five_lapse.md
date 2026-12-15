# A static exposure for the middle score and a separate wall response

**291 can recover its periodic score from four nonnegative live prices.** A second weighting reads the longitudinal pressure of the two-matching balance. At a transient, the first reading can even have the wrong sign. In the [shared-pointer comparison](five_reference.md) the initial score increases by .06846 when 288 and 290 change their question from sum to difference. Averaged over many returns to this stop, the score decreases and the pressure increases. The measured angle of each contact stays fixed.

[Calculated rates](five_lapse.json) · [Follow-up](five_lapse.py) · [Exact identities and checks](test_five_lapse.py)

## 2a · What the holders measure

Use [152–288–291–290–153](five_chart.md), numbered 0…4. Level 2, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. Supply the occupied preparations and fixed exterior of the [reference test](five_reference.md). Start just after 34,23. A sweep means four continuing records per holder including waits, serving 12,01,34,23 in order.

Choose an age uniformly among 0 through N−1 completed sweeps. Release without monitoring to this age on each matched copy. Beginning here, 152 and 153 run the [seven-visit end detector](five_ends.md), giving Q = 9−216 Pr(success and match). On separate copies use the [seven active prices](five_price.md) to infer Q independently, leaving the prefix undisturbed. For each active pair measure

* the same-site repeat frequency r on its left holder,
* on another copy, the incoming equal-colour frequency m of both holders.

Both use the four aligned bases uniformly. For the incoming odd rate p and common turn angle g per setting the two frequencies obey

    p = 1−2m,     sin²g = (1−r)/(1−m).

Indeed an unequal letter changes the answer with probability sin²g. Since 1−m ≥ 1/2, errors ε per rate cost at most 3ε/(1−2ε) on sin²g at the registered turn. All seven tests give 1/2 on every listed arm, fixing g=π/4 on the near-native branch. A changed turn π/6 gives 1/4. The control 3π/4 gives 1/2 too. This reader needs a branch calibration and does not resolve arbitrary mixtures of angles. The [detuned controls](five_price.md) give additional information on three links.

Write p₁₂,p₀₁,p₃₄,p₂₃ for the first sweep's rates **at their own visits**. Form

    W = (p₀₁+p₃₄)/2,     H = p₁₂+p₂₃+W.

Using repeats at the native angle, p=3−4r. The [receipt](five_lapse.json) lists the end flag, seven repeats and seven incoming matches. It uses the proved end effects and applies both sets of colour projectors to the actual pair marginals. These are predicted frequencies on simulated copies. Randomizing the stopping age is equivalent by linearity to averaging over prefixes. No individual trajectory must converge.

| Difference minus sum | End Q | H | W |
|---|---:|---:|---:|
| N=1 | +.068461 | −.010976 | 0 |
| N=8 | −.014570 | −.017755 | +.014607 |
| N=512 | −.019327 | −.019379 | +.015307 |

At N=1 the first three active rates are unchanged. Before 23 each relevant measurement depends on at most one pointer site, whose channel is identical for both questions. Only the last rate decreases. No nonnegative weighting of these four rates can reproduce the positive score contrast. More generally no repeated static nonnegative link weights recover the initial Q for every input on any fixed prefix. The [two marker controls](five_price.md) agree in their active odd rates through visit six. By then the marker at 153 has Q=0 and a positive rate at least once on every link, forcing every such weight to vanish.

## 1 · Why the static derivative works on periodic inputs

Put Pᵢ=(I−Swap)/2 and Tᵢ=(I+i Swap)/(1+i) on the pair beginning at i. For a fractional change of the registered contact exposures take the mean of the two endpoint coefficients. The two profiles

    (0,1,1,1,0)     → (1,1/2,1/2,1)     in visit order,
    (1,0,0,0,1)     → (0,1/2,1/2,0)

give the action derivatives 2g H and 2g W by the [product rule](five_price.md), after subtracting common electric contributions 5/6 and 5/18 respectively on the internal links. This specifies a virtual variation at the native point. No holder is asked to change its clock to run the test.

Write D(V) X=V† X V. With R reversing the path and U=R T₃ T₁, the actual sweep is F=U² up to a common phase. Only 01 and 34 have commuted. The four live projectors pulled back to the start are P₁, D(U)P₃, P₃, D(U)P₁. Use the [ordered scores](pair_pressure.md) at the first matching,

    q = (2P₀, P₁+2D(T₁)P₀, P₁+2D(T₁)P₂, P₃+2D(T₃)P₂, 2P₃).

Q denotes the mean of q₂. Applying the adjacent-swap identity of [five_price](five_price.md) gives

    D(U) q = (q₄, q₂+P₃−P₁, q₃+P₁−P₃, q₀+P₁, q₁−P₁).
    Y = (q₀−q₁+q₂−q₃+q₄)/2,     Y+D(U)Y=P₃.

The seven-price formula gives q₂ = P₁+D(U)P₁+P₃+2(D(F)−I)P₃. Thus with the same letters for the measured operators,

    q₂ = H + (D(F)−I)X,     X = 2P₃−Y/2.

The extra term is a difference of two endpoint readings in time. Its sum telescopes. Since X=3P₃/2−P₀/2+(q₁−q₂+q₃)/4, the spectral width is at most 17/4. Hence |Q−H| ≤ 17/(4N) for the age lottery and equality of readings holds exactly on every sweep-periodic preparation.

### What the two walls tell 291

Every preparation of the five three-colour registers invariant under F is also invariant under U. To see this, U has no pair of opposite eigenvalues. The [exact test](test_five_lapse.py) multiplies the characteristic polynomials of (1+i)²U on the inventories 00000, 00001, 00011, 00012 and 00112. Colour permutations cover all remaining inventories. The degree-66 polynomial and its value at the negative argument are coprime modulo 13 with i mapped to 5. Their Gaussian-integer resultant is therefore nonzero. Squaring U merges no distinct eigenspaces. This permits degeneracy and arbitrary coherences within them.

It follows that the initial expectations on 12 and 23 coincide at p, those on 01 and 34 at w. For example D(U)P₂=P₁ and D(U)P₀=P₃. These values persist at the respective live visits. Thus

    Q = 2p+w,     W = w = Q−2p,     mean(q₃) = p+2w.

The [longitudinal balance](pair_pressure.md) gives face readings −2P₁ and q₂+q₃−P₁−P₃ on either side of 291 at the first matching. Their mean S has expectation w, identical to the mean wall reaction over the two matching phases (twice the adjacent active odd rate in one phase, zero in the other). This is the pressure **in matching score units**. The two matching phases are a factorization of the sweep. Intermediate measurements on the actual serial visits require the actual prefixes. In particular a periodic perturbation holding p fixed and raising Q by t must raise both wall prices and S by exactly t. This implication needs no fit of a pressure coefficient.

### Certifying the signs at long times

For each of H,W the [rational calculation](test_five_lapse.py) constructs

    L = L∞ + (D(F)−I)Z,     D(F) L∞ = L∞.

Expand in the 120 permutations of the five sites and split real and imaginary coefficients. For d=16(D(F)−I), v=16L the code checks d(v−dZ)=0 exactly. Each permutation has norm one. The sum of absolute coefficients bounds the operator norm of Z by 43/40 for H and 3/5 for W. Telescoping bounds each two-arm contrast's error against its infinite average by 4.3/N and 2.4/N respectively. The infinite time average is sweep-periodic (in an eigenbasis of F only equal-eigenvalue blocks survive), so the expectations of H∞ and W∞ read the limiting means of Q and S.

At N=512, allowing 10⁻⁵ absolute error on every repeat frequency costs a further .00024 and .00008 on the contrasts. The table then implies **limiting ΔQ < −.010 and limiting ΔS > +.010**. The initial sign is resolved by the same absolute precision on the seven-visit end flag. These tolerances are requirements on the frequencies, with exact native turn assumed.

## 2b · What remains to calibrate

The two static variations separately price the ordered score and pressure on the periodic sector. The shared question changes the prices while the angle detector reads the same exposures. If a fractional change of g were the mean of two clock changes, these data would allow precisely the alternating changes (c,−c,c,−c,c). With an extra independent fractional link strain subtracted from each mean, any clock change can be cancelled. The experiment fixes neither proper time nor a change of distance. A physical work or gravitational inference requires an independently calibrated timing or strain comparison implementing the derivative on the same histories.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$p.five_lapse"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_five_lapse"
~~~
