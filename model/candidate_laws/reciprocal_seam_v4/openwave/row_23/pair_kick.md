# Opposite pitch changes with both charges released

**At zero bias (b=0), the two measured pitches change by −1/3 and +1/3 radian per cell after two local counts.** Only one crosses zero on the first launch. The same price calibration predicts a separate interference probability of .159123 when the two lowers meet. This tests recoil in spatial phase. The distinction between a fixed detector and a convention for labelling phases is decisive for converting it into real momentum.

[Simulated records](pair_kick.json) · [Two charges](pair_kick.py) · [Independent forecasts](test_pair_kick.py) · [Applied impulse](cell_kick.md) · [Ordered prices](../threshold_readout/rank_price.md)

## 2a · Two counts of the same release

Use Level 4 of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number these holders from zero.

    (2967,2964) (2996,2984) (3028,3031) (3030,2985) (2990,2991) (2989,2986)
        19   23     22   31     30   33     32   35     34   36     19

The second line gives priorities. Before each terminal test let every holder record zero, one or two continuing counts from release, including waits. Visit A compares within cells, B between cells. The preparations, exterior and coherent comparisons including the matching electric writes are supplied. These are calculated follow-ups. No field switching or intervening sorting takes place.

Two lowers move among vacancies. Six held colours at 1 through 6 balance charge. For lower positions x < y use the rightward reading 3+b before x, b between the lowers and b−3 beyond y. The exterior in the receipt closes all 66 possibilities. With b=0 translating both by one cell costs zero electric price. Use b=1 to control for a common force.

**Calibrate at the same site.** Launch (4,10), then (0,4) on fresh copies. Site 4 holds the left then the right lower. Sum over the distant companion. As in [the one-charge test](cell_kick.md), measure the transfer and odd probabilities p,u at 4–5 after A, then r,w at 5–6 after AB. With neutral short rotation g=π/4 the increments are

    D_even = g(1−2u)/p,     D_odd = g(p−2w)/r.

Each link gives (3+2b)/36 on the left and (−3+2b)/36 on the right in radians per count. Moving right replaces b by 3+b or b−3 by b in the electric square. The difference of increments divided by 18 gives 1/108. This uses the same coefficient on every link. At b=0 the left and right transfers p agree at .499698, while u is .473490 versus .526510. Counting arrivals alone loses the sign.

## Predict both the shifts and the encounter

Prepare one lower on the first three cells and one on the last three. Each has equal magnitude across its cells, ratio −exp(ik), and the positive internal ray of the earlier f=−1 guide at its own pitch. Use D_L and D_R for the sums of the two increments on each side. At count n compare the placement (2,7) with (4,7), (2,9) and (4,9) separately. For amplitudes a,c record

    |a|², |c|², |a−c|²/2, |a+i c|²/2.

These unconditional probabilities give the relative phase when the two magnitudes agree. The active dependencies for these ports remain on their own sides. Shifting either lower by a cell adds D to its generator and hence multiplies the translated output by exp(−iD) per count. The predicted ratios are −exp(iq_L), −exp(iq_R) and exp(i(q_L+q_R)) with q=k−nD. The combined fringe stays fixed at b=0. At b=1 it shifts by −4/9 at count two.

A separate comparison at count two uses (4,7) and (5,6). The latter puts both lowers on their common active link. The last of the four probabilities above gives the following results at b=0.

| Input pitches | Output pitches | Prediction | Measured | Extra price 2g |
|---|---|---:|---:|---:|
| 1/6, −1/2 | −1/6, −1/6 | .159123 | .159123 | .083150 |
| 1/2, −1/6 | 1/6, 1/6 | .159426 | .159426 | .084771 |
| 1/2, −1/2 | 1/6, −1/6 | .156249 | .156249 | .107040 |

For reproduction write the two measured increment pairs as (l,h),(r,t). Let M(d) be the exponential of −i times the matrix with diagonal (−d/2,d/2) and off-diagonal −g. Let u,v be the internal rays after M(l),M(r), with components numbered from zero. Write z,w for the left and right ratios after count one. Up to a common phase the two amplitudes multiplied by three are

    [M(h)(u₁/z,u₀)]₁ [M(t)(v₁,w v₀)]₀,
    exp(i[2g+(h+t)/2−(l+h−r)]) u₁ v₀.

The first compares two separate visits starting on links 3 and 7. The price at (5,6) exceeds that at (3,7) by l+h−r. Exchange fixes the occupied pair, so it contributes no price there. Charging 2g instead multiplies only this reachable occupied-contact amplitude by −i, leaving every calibration and pitch fringe unchanged. Both b settings pass within 10⁻¹² numerically. The smallest probability change exceeds .049. With exact preparation, absolute error 10⁻⁸ per raw rate and g exact, p>.499 and r>.249 give increment errors below 4 and 11 times that error respectively. Each centred rotation costs at most half its increment error in norm. Each translated phase costs at most 15 times the raw error per count. Even allowing 200 times the raw error on the encounter prediction resolves the control. At the weakest fringe |a|²>.0015, the two ratios to |a|² cost less than .00003 each. No sampling precision is claimed.

## Which real momentum can one detector return?

On fresh trials use the fixed internal ray (1,i)/√2 on both sides. Keep the right launch in cell 3 and vary the left pitch across cells 0–2. Any fixed single-trial score averaged over all attempts, including after arbitrary fixed evolution and detection, has odd part

    H(k) = [mean(k)−mean(−k)]/2 = u sin k + v sin 2k.

Indeed only cell differences 0, ±1, ±2 enter the quadratic form. This also holds with the matching writes retained. Eliminating u,v gives

    H(1/3) = 1.22403064 H(1/6) + .25891976 H(1/2)

with coefficients rounded here. The tests check this prediction on all four encounter probabilities at both field settings. A signed carrier target k±π sign(k) misses by over 1.517 at the held setting, requiring error greater than .61 somewhere even if all six targets can move. The envelope target k misses by .000132. It too is only approximate on these six settings. The test constructs an odd Hermitian score of span below 3 that reproduces the four training pitches exactly.

The bound concerns a common single-trial mean. A nonlinear phase estimate from repeated trials can assign either carrier label. Pitch-dependent internal rays also evade this three-cell argument. The measured joint pitches are still modulo a turn. They do not weigh recoil of the fixed exterior or establish a unique canonical momentum for gravity. Ordered position prices alone give these shifts even before any encounter. The comparison isolates no change in electric strength with probe scale and no onset from the lightest charged excitation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.pair_kick"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_kick"
~~~
