# What does a second probe measure after two charges respond?

**After two sweeps the broad wave gives .5764 times the direct interaction and the fine wave gives .9554. After four sweeps the broad reading rises to 1.4593.** Both waves use the same links, power and receiver. The response from inner cuts to outer cuts differs from the reverse response, even in the long average. One static quadratic interaction cannot reproduce all the comparisons.

[Calculation](dressing.py) · [Port probabilities](dressing.json) · [Checks](test_dressing.py) · [Independent charge calibration](rank_price.md) · [OW-23](../row_23/README.md)

## A source and a receiver on the same guide

Use Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies wiring and priorities. These measurements are simulated follow-ups. Number the positions 0 through 5 on

    14 → 32 → 35 → 34 → 73 → 53.

Each holder counts continuing records from release, including waits. By cut number from 1 through 5 the three successive matchings in one sweep are (3), (2,4), (1,5). Use independent copies at each stop. Park faces and other contacts.

Prepare two identical lowers among four identical colours, plus a held colour at each of holders 0 and 1 outside the guide. The total charge vanishes. Use equal coherent amplitudes over all 15 lower pairs with their electric writes. For lower positions l < r the forward readings in thirds are +4 on cuts j ≤ l, zero on l < j ≤ r and −4 on j > r. Denote this vector by E. The receipt supplies the exterior with zero internal readings for l = 0 and r = 5. The same exterior works for every pair.

Apply u = x h, x = ±1, by integer circulations on the listed returns. Set

    A = (1, 0, 0, 0, −1),       B = (0, 1, 0, −1, 0),
    broad h = A+B,               fine h = A−B.

The [independent neutral ruler](extent.md#results-with-a-separate-ruler) uses one upper among vacancies. It reads the sum of odd exchange probabilities on the corresponding normalized cosine preparations, giving 1−cos k = .5 and 1.5. Thus k = π/3 and 2π/3 per link. The normalized sine waves on the cuts are h/2. Each active cut has the same incident power across both trials. All source and receiver changes close through the exterior. Some paths overlap there.

Six is the shortest open path with two distinct sine modes that have a common interior zero. For shorter lengths only N = 4 is composite, and only its middle mode vanishes at an interior cut. The common zero permits one untouched receiver count for every illuminated cut.

### Read a second interaction

After n sweeps add a unit receiver circulation y = ±1 on one of cuts 1,2,4,5 and its return, in balanced coherent arms. Run one more **ordinary count**. Only cut 3 exchanges, so the selected cut j does not change. Undo the receiver circulation, aligning all writes. Compare the arms a,b for y = −1,+1 on separate trials at two phase settings. The plus rates ‖a+b‖²/4 and ‖a−ib‖²/4 give

    Z = (2P−1) + i(2Q−1) = ⟨a,b⟩.

In each sign bank the receipt lists cuts 1,2,4,5. Each contains two reference port pairs followed by the five rows of the table below. All outcomes of the two lowers contribute. The signed probe price difference on the guide is exactly 4χ(Eⱼ+uⱼ). It commutes with this visit, including the exchange. The corresponding exterior difference is a scalar for each setting. Thus

    Z = Z₀ ⟨exp(−4iχEⱼ)⟩,

where Z₀ is the same comparison with the lowers prepared at the two ends for readout. This reference includes the direct incident price and every exterior term. No small-angle approximation is needed.

On another calibration copy choose Eⱼ = 4s, s = +1 on cuts 1,2 and −1 on 4,5. Compare Zₛ. On 0 < 16χ < π, with Im denoting imaginary part,

    χ = −s arg(Zₛ conjugate(Z₀))/16,
    mean Eⱼ = −4 Im[Z conjugate(Z₀)]/sin(16χ).

The second identity holds because Eⱼ has only three values. All sixteen calibrations give χ = 1/108. A 5% increase in the receiver's electric coefficient reads 1.05/108. The recalibrated detector recovers the same mean on the control copies. Sharp charge reports on fresh copies independently predict the measured means.

This requires a coherent receiver, both return paths, stable calibration and no surviving record of its arm. A common phase error in the three comparisons cancels. A phase depending on the lower positions can bias the result. Using Z₀ removes any response shared with that reference. Restore the direct guide price using the calibrated coefficient and known u. This step assumes the electric square on the guide. The comparison assigns no physical significance to the wiring cost of the exterior.

## Predict the response without either wave

At zero source place the lowers at positions 2 and 5. The first contact at holders 35 and 34 moves the first lower across cut 3, changing its reading from 0 to 4. The transfer frequency p = .4990462653 and the separate odd exchange frequency o = .4529329304 give the [two local coefficients](rank_price.md#two-reports-on-the-same-contact) on this one contact,

    z = (1−2o)/p,     H = √(1+z²/4),     g = asin(H√p)/H,     χ = zg/16.

Use 0 < gH < π/2. This gives g = π/4 and χ = 1/108. For cᵢ the sum of u through cut i, the predicted electric price, apart from a common scalar, is

    16χ(5+l−r) + 8χ(c_l+c_r).

This follows by summing the squares of E+u, using the zero sum of u. Include the price on every count. Add g times the active pair differences as in the [ordered calculation](rank_price.md#an-exact-limit-on-what-the-measurement-distinguishes). A contact with both lowers contributes zero exchange. Apply the three exponentials in order. These 15-position predictions agree with all reported receiver means from the registered generator to 10⁻¹¹. Both waves and all delays were held out of the fit. The settings were explored on the known model.

## Connected price and controls

Let m(xh) denote the vector of mean E readings at a given stop. The effective strength in that wave is χ times the following gain,

    G(h) = 1 + h · [m(h) − m(−h)] / 8.

Indeed, let Pⱼ(x,y) be the mean guide price on the receiver count including exchange. Sum xy Pⱼ(x,y) over the four signs, weight by hⱼ and sum over j. Dividing by 8‖h‖² gives χG. Any price depending only on the source or only on the receiver cancels. This is the interaction of a later receiver with the source and responding charges.

| Sweeps before receiver | Broad | Fine | Broad without separation price | Inner to outer | Outer to inner |
|---|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 0 | 0 |
| 1 | .763721 | .899284 | .773741 | −.271125 | 0 |
| 2 | .576433 | .955357 | .403551 | −.617290 | −.140559 |
| 4 | 1.459293 | .977701 | .208262 | +.678938 | +.284246 |
| Uniform over 1…256 | .928369 | .944963 | .556104 | −.062525 | +.029337 |

The third gain omits only 16χ(5+l−r) during release. This diagnostic changes the model and fails the zero-source price calibration. Separately, retaining a mark of the initial positions gives the uniform mixture, preserved by every unitary. Both gains then equal one at every stop even though the initial sharp probabilities match. No choice of a stationary line or conditioning on a return enters these comparisons.

### Which part depends on the scale?

For s,t = ±1 let mₛₜ = m(sA+tB). Resolve the two cross responses

    K_AB = Σ t A·mₛₜ /4,       K_BA = Σ s B·mₛₜ /4.

The first asks how the inner setting affects the outer cuts. Expansion gives **G(A+B)−G(A−B) = (K_AB+K_BA)/2** without assuming linear response. The incident contribution vanishes in each cross comparison because the two supports are disjoint. Thus the entire scale contrast comes from the response between different cuts.

The first-sweep zero in K_BA follows for any common launch. The outer setting changes the electric price on cuts 1,5. Their readings commute with the first two visits. In the third visit the inner readings commute with both outer exchanges. Pulling the inner measurements back to launch therefore cancels every outer phase. The reverse direction has no such restriction.

### Averaging the clock readings

At the registered parameters the long averages of G are .926054 and .944953. The two cross terms tend to −.063655 and +.025856. The calculation uses the following bound for any N consecutive sweeps. Write the unitary sweep multipliers as λᵢ and launch coefficients as cᵢ in that basis. For any one of the measured diagonal functions M of the cut records, summing each geometric series bounds the error from the diagonal mean by

    (1/N) Σ_{i≠j} 2 |conjugate(cᵢ) Mᵢⱼ cⱼ| / |λᵢ−λⱼ|.

The nominal spacings exceed .001. Summing the bounds with absolute weights gives 2.239/N and .844/N for the gains, 5.427/N and 3.959/N for the cross terms. On this numerical evaluation every 256-sweep window gives fine above broad by more than .0068 and opposite signs for the two cross terms. One static quadratic price of the common cut coordinates would have equal mixed derivatives. If source and receiver are treated as distinct sets of ports, a nonsymmetric bilinear calibration can reproduce the two cross terms at one delay. It cannot give their different values at other delays with fixed coefficients. A delayed response or nonlinear dependence on these finite inputs is compatible with the data.

### Resolution and scope

At absolute error 10⁻⁶ per receiver probability let δ = 2√2 × 10⁻⁶. The calibration phase error is at most e = 2 asin δ. The error on each mean and each G is at most 4(2δ+δ²+e)/(sin(16χ)−e) < .00031. Double that bound for either cross term. At 10⁻⁸ per initial p,o, interval inversion gives |δg| < 1.38 × 10⁻⁸ and |δχ| < 2.32 × 10⁻⁹. With common phases removed, the electric multiplier has norm at most 112 and the matching exchange multiplier at most four. Telescoping at most 768 visits and taking the mean of readings bounded by four gives a gain prediction error below .00194. These budgets cover the tabulated delays under exact settings. The long-window spectral bounds use nominal parameters and floating-point arithmetic. No achieved apparatus precision is claimed.

The interaction measured here describes this prepared medium, fixed guide, finite drive and calendar. The bare coefficient agrees at both scales. The two lowers were supplied. This experiment identifies neither a lightest charged excitation of the law nor an onset in the coupling fixed by its independently measured physical scale.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.dressing" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_dressing" "$p.test_rank_price" "$p.test_mixed_scale"
~~~

Omit `--mounted` to use the deposited chart.
