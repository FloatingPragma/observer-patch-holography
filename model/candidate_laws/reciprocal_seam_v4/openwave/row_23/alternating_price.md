# Two separate bookings, then a return

Two independent path memories become entangled through a mobile charge. Three alternating exposures suffice. At longer runs the signed response reverses even between schedules with the same duration and the same final price distribution. Two home counts predict the change.

[Calculated rates](alternating_price.json) · [Replay](alternating_price.py) · [Independent forecast and switching check](test_alternating_price.py)

## 2a · What 14 and 34 compare

Use the [Level 1 charge placements](mutual_price.md) of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. On the path 14–32–35–34–73–53–55–54–57–77, start A at 14, B at 34, colour 3 at 55 and a lower on its low home line over 73–53. The exterior is zero. Supply two **independent** balanced coherent bits, one per probe, initially both X positive. Use no joint reference arm.

* Alternate A and B slots starting with A. In its own slots a bit 1 books its colour to the other endpoint (A to 77, B to 54), keeps it there for one continuing visit and undoes the booking. Bit 0 stays home. Use whole exchanges restoring every intermediate occupation and keeping all reciprocal writes. Only 73–53 turns during each visit. All electric prices continue.
* Follow each slot by q−1 home visits. For n slots prepend n(5−q) home visits so each participant counts 5n records including waits. This prefix gives a common phase. Routing and analysis are supplied outside that clock. Never read an intervening bit or charge. Both moves are never active together.
* On fresh trials lock the other bit to 0. Record the plus probabilities in X,Y for each bit. Align its terminal X axis with this two-component mean. Then on the joint run compare local sign products XX and YZ in those axes, with Z positive for home. Also collect XZ and A's X,Y means. The receipt gives the two calibration pairs as `ports`, the five plus probabilities in this order as `plus`, and the terminal high home-line probability on separate trials as `high`. Divide by 10¹². Keep all outcomes.

Write E for a sign mean (twice the plus rate minus one). The two independent tests are

    W = E(XX) + |E(YZ)|,
    φ = arg[(M − T)/(M + T)],  M = E(XI)+i E(YI),  T = E(XZ)+i E(YZ).

The phase compares A's fringe at the two B settings. Independent local phase costs cancel. On any product preparation, Cauchy–Schwarz on A's X,Y and B's X,Z gives W ≤ 1, hence also on any separable mixture. This requires trusted, mutually orthogonal local analysers with common trial selection.

| Slots | q | E(XX) | E(YZ) | W | φ in radians | High probability |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | .999375 | 0 | .999375 | 0 | .00062513 |
| 3 | 1 | .999687 | −.000625 | 1.000312 | .001250 | .00031245 |
| 4 | 1 | 1.000000 | −.000625 | 1.000625 | .001250 | <10⁻¹⁰ |
| 2048 | 1 | .900967 | −.298675 | 1.199642 | .640227 | .00002083 |
| 2048 | 3 | .901080 | +.298416 | 1.199495 | −.639680 | .00013413 |
| 2048 | 5 | .900462 | −.298426 | 1.198888 | .639917 | .00048537 |

**Why a return is necessary.** In a single A block followed by one B block, factor B's bit-0 evolution out of the final trace. Spectrally resolve the remaining relative unitary of the mediator. For each eigenvalue B gets only a phase and A has a conditional local state. Discarding the mediator leaves a separable mixture. This holds for arbitrary block durations in this controlled-unitary class. The [two-move fringe](delayed_price.md) on a single reference arm can already change. The extra A visit is minimal for entangling two independent controls here. Erasing A's phase after the last visit also kills both products at unchanged charge statistics.

## 1 · Eliminate the mobile charge before comparing signs

On fresh sharp launches at 73 with both probes home, 53 reports the lower with probabilities t₁=.499966445781 and t₂=.999687317765 after one and two counts. The [native price](../../SPEC.md#the-local-comparison) on these positions after subtracting its mean is −gX−dZ, with g=π/4 and d=3/(2·108). Either single displacement changes the link readings from (−1,2) to (−2,1), reversing d. Other electric changes are scalar phases local to each booking. Put w²=g²+d². Then t₁=g² sin²w / w² and t₂=4t₁ cos²w. Use the specified short branch 0<w<π/2.

    w = acos √(t₂/(4t₁)),      c = 2t₁/sin²w − 1,
    U = diag(exp(iw),exp(−iw)),   V = I cos w + i sin w (c Z + √(1−c²) X).

These are the home and displaced turns in the home low/high basis, up to a common choice of high-line sign. For each word ij start with the low vector and apply U^(q−1) times V or U as selected in each slot, obtaining vᵢⱼ. The exact reduced multiplier on the probe coherence from word k to word j is ⟨vₖ|vⱼ⟩. Thus φ is the argument of ⟨v₀₁|v₁₁⟩/⟨v₀₀|v₁₀⟩. This keeps both outgoing lines, with no return postselection. Using only the two rounded home probabilities and the reversal rule predicts both products, φ and the high probability within 10⁻⁸ in the replay. This also transfers at 2048 slots to B travelling 34–57 and 32–57, with its bit at the respective home. The reversal rule and line identification are essential. Home probabilities alone would also allow V=U and W=1.

## 2a · Control for net switching work

For each definite word compare the electric squares at each booking and reversal on fresh copies stopped there. In angular price units a displaced slot contributes the mean of H_moved−H_home before the visit minus its mean afterwards, diagonal in lower position. The unchanged exchange term cancels. Conservation within each visit telescopes the sum, averaged over the four equally probable words, to 2w times the high probability h. The replay checks this by summing all 2048 changes. Multiply by six for [bridge work](../../SPEC.md#switching-contacts).

Using just those high rates, mix q=5 with probability (h₃−h₁)/(h₅−h₁) between .24 and .25 and q=1 otherwise. Keep the chosen schedule and use its local calibration. The two-point final home price distribution now equals that for q=3. Both runs have the same number of appointments of either kind, the same stock and the same total count. **E(YZ) is below −.298 on the mixture and above +.298 on q=3.** Equal net input to the active system cannot explain the sign. The intervening work histories can differ. This test does not balance the costs of supplying the route, the controls or their phase memory.

A total error .005 per terminal plus rate costs .02 on W, sufficient on the long runs. The three-slot test needs errors below .000075. Errors of 10⁻⁶ per high rate preserve the ordering and cost at most 2·10⁻⁶ in the mixture match. These are resolution requirements. A joint controller phase or unreturned route memory could imitate an interaction. The supplied timing and path controls yield an effective response to **temporal spacing** at fixed electric coefficient. Neither overlap length nor the repetition rate establishes physical momentum, a production threshold or intrinsic running.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$p.alternating_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_alternating_price"
~~~
