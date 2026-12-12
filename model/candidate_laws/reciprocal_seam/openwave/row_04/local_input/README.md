# One local electric kick can test the charge return

**[Can one pair follow a signal without choosing the launch?](../ordinary_signal/README.md)** After two ordinary openings, holders 52 and 56 compare electric readings from fresh copies. Keeping even the silent trials gives a predicted 1.4776% chance of exactly one travelling quantum. No reversal or launch announcement is needed. A relay that measures and replaces the pulse without knowing its age fails the comparison. A relay told the age can pass. Clock, ground and receiver calibration remain supplied.

**No prepared single quantum or specified incoming waveform is needed to test for a change of passive propagation.** Owners 52 and 56 kick their shared electric record once per illuminated trial. The two owners at an opening measure only how often they can undo it. At different kick ages this comparison covers all 26 travelling directions. On the registered law the change is zero. A changed propagation that gives exactly the same vacuum reports is resolved at all three contacts.

The same local port can also reproduce the earlier [single-quantum reports](../../row_23/charge_probe/README.md) by combining many weak coherent trials. These are inferred responses to such inputs. No individual trial is certified to contain exactly one quantum.

[Design](DESIGN.md) · [Calculation](read.py) · [Receipt](result.json) · [Checks](test_read.py)

## Who measures what?

Use release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the chart and three original contacts. All experiments are calculated follow-ups. Reproduce one strict contact at a time with guards 12, 19 and 45 as in [charge return](../../row_23/charge_probe/README.md#the-observer-comparison). Keep the initial charges stationary and postpone the service during input preparation.

* On independent copies apply exp(−i w E) on 52–56 at one listed age before the opening. Take w = 0, +1 or −1. E is the signed electric reading. Its steady part gives a common phase. No pulse occurs after opening. The supplied clocks match continuing local comparisons as in c3. Age zero means immediately before the service.
* Let the original holders open, wait 1 or 13 comparisons on their records, turn move by 1 or −i and apply the dressed inverse. Use **all** results. Recover z = (2P₁−1) + i(2P₋ᵢ−1) from the two blank probabilities. The receipt stores probability pairs in units of 10⁻¹⁴. Each sequence in `opposite` follows `simple.ages`, with positive then negative command.
* On fresh calibration copies withhold the opening. Starting at its scheduled appointment, use [independent electric meters](../local_copies/README.md#two-independent-meters) at 52–56 to measure the incoming means and centred covariances over the 52 established times. Subtract the stationary charge background. Keep vacuum copies for the correlation calibration. No meter waits coherently between contacts.

## Equal propagation or a hidden rotation?

On the declared linear field, each local kick prepares a coherent displacement b. Allow the charge alternatives to give arbitrary passive rotations U and V, a relative output displacement d and arbitrary scalar phases. For incoming amplitudes +b, −b and zero the absolute charge overlaps are exp(−‖d ± (V−U)b‖²/2) and exp(−‖d‖²/2). Consequently

    L(b) = −log |z₊ z₋ / z₀²| = ‖(V−U)b‖².

This cancels even a changed displacement. Positive L rules out identical rotations **even on an unknown common incoming background** if both commands displace that same background. For U=V, the relative unitary is a displacement times a scalar. Conjugating it by an input kick changes only the phase, for any density operator. This implication assumes nonzero reference contrast. The reverse implication uses coherent input calibration.

With 26 independent complex vectors and all L zero, the rotations agree everywhere. Quantitatively the squared Frobenius norm of their difference is at most ΣL divided by the least eigenvalue of the input Gram. This is a minimum number of directions for this unconstrained linear equality test. Reflect a single direction perpendicular to the span of 25, keeping d fixed. It misses every tested input, including every vacuum report, and gives L = 0.04760 on the omitted direction in this replay. Any nonbridge contact on this chart can supply a spanning set by the [line visibility theorem](../local_flight/README.md#why-one-seam-suffices). The age selection uses pivoted QR on the vacuum Gram, before computing a charge contrast.

| Opening | Largest L at 1, ordinary | Same frequencies, changed motion | Changed motion at 13 | Extra turn on last line at 1 |
|---|---:|---:|---:|---:|
| 1–3 | 0 | 0.07496 | 0.91457 | 0.09049 |
| 10–11 | 0 | 0.12403 | 2.56028 | 0.09049 |
| 25–66 | 0 | 0.07040 | 1.20284 | 0.09049 |

The changed motion conjugates the moved step by reflection along the opening impulse. The last-line control adds −2π/13 each count. It passes at 13. Both controls are [changed comparisons](../../row_23/charge_probe/README.md#can-this-test-fail). The ordinary 13-count result is zero too. The receipt names L `loss` for the logarithmic contrast drop. It does not measure absorbed energy.

## Certifying unknown incident directions

Write G+iJ for the complex vacuum correlation matrix on the 52 receiver times. Positive lag real parts come from the two-meter products. Imaginary parts are half the signed response to a unit kick. Write the fields as a(v_s)+a†(v_s). The vectors v_s have this Gram. Let h be a measured mean column and M the corresponding centred symmetric covariance. Set l = G⁻¹ h/2 and b = Σ l_s v_s. The [displaced number identity](../local_copies/README.md#why-those-moments-suffice) tests **any** incident input, including mixed inputs. Its expected occupation relative to b is tr[G⁻¹(M−G)]/4. Zero means the input is precisely coherent. All directions are tested, including unseen additions to the intended packet. The Gram of the inferred inputs has entries lᵢᵀ(G+iJ)lⱼ. This step uses neither the source label nor a frequency template.

For the simulated preparations the two means are opposite and all calibrated covariance differences vanish to displayed precision. Each complex or real moment entry is assumed within 10⁻¹² per real part and imaginary part. The [earlier inverse bound](../local_copies/README.md#resolution) gives a true inverse with absolute entry sum below 19001. The largest column sum of absolute reported coefficients is below 250. Use the true receiver vectors with the reported coefficients to define common ideal targets ±b. Each mean mismatch is below 502 × 10⁻¹². Including its outer product gives a displaced occupation below

    19001 [2 × 10⁻¹² + (502 × 10⁻¹²)²] / 4 < 10⁻⁸.

This includes the undisplaced control. The complex Gram eigenvalue error is at most 26·2·250²·10⁻¹², leaving the measured minimum 0.0021676 above 0.0021. Vacuum failure after displacement is below 10⁻⁸, so trace norm error is at most 0.0002 by purification. Under a common unitary comparison this bounds the complex contrast error. With an additional 10⁻⁶ per blank probability the total is below 0.000203. Every reported contrast modulus exceeds 0.214. Thus each L error is below 4·0.000203/(0.214−0.000203) < 0.004. This resolves the changed comparisons above. It does not prove exact equality from noisy numbers. All budgets are conditional on calibrated expectations.

**A false positive with exactly the correct means.** Add a fair random displacement ±0.05 i c/‖c‖² to the illuminated trials only, with c = (I−S†)a, S the registered rotation and a the opening write. The charge phase then fluctuates by ±0.1 at one count. Every apparent L becomes −2 log cos(0.1) ≈ 0.01002. Yet the input meter finds 0.134 to 0.254 excess quanta. Including the same jitter on the reference restores zero L. This is why testing means alone fails.

## Recovering the single-quantum response

Here a second, more demanding protocol replaces one kick by a sequence of local kicks on the earlier 52 ages. In the mode coordinates of the [free step](../quantum_flight/PROOF.md) let B have unit-kick columns −i S^s F, where F is the receiver's real electric coefficient vector. Successive pulses add up to B times their real weights, up to an irrelevant scalar phase. Local vacuum correlations at lag t−s give H = B†B. One extra lag gives H₁ = B†SB. Choose W with W†HW=I on the 26 positive directions. Then BW is unitary and diagonalizing W†H₁W recovers the line basis up to phases. If T lists those eigenvectors, T†W†H is B in that recovered basis. The replay inverts its stacked real and imaginary rows. This supplies each unit direction f and if by electric pulses, without a spatial mode sorter. The spectral program requires stationary linear pre-opening motion. A repeated or dark line would invalidate this inversion.

For each direction use coherent amplitudes √μ times f, if, −f and −if. At power μ let Q(μ) be exp(μ) times the four-phase average of z. For **any fixed charge comparison** z represented by an operator of norm at most one, number expansion leaves only terms with occupation indices differing by multiples of four. The coefficient of μ is exactly the return on a single quantum in f. Two opposite phases would also retain the vacuum–two cross term. Use h = 0.001 and

    [−11Q(0) + 18Q(h) − 9Q(2h) + 2Q(3h)] / (6h).

Degrees zero, two and three cancel. At degree k, each of the 2k+1 possible coefficients is bounded by 1/k! since m!n! ≥ (k!)² for m+n=2k. The tail from degree four has modulus at most 9μ⁴/[24(1−μ/4)]. Applying all absolute weights gives error below 2.1 × 10⁻⁸ for ideal inputs and exact contrasts.

A second calculation assumes the passive affine histories above. Use four phases at **one** power 1/4. For L_j = log(z_j/z₀) in quarter-turn order, set u=(L₀−L₂)/2 and v=(L₁−L₃)/2. The single-quantum return is exactly

    z₀ [1 + 4 mean(L_j) + u² + v²].

Indeed the relative operation is a displacement D(c) after the rotation R = U†V, times a scalar. At amplitude t in f the log ratio is |t|²(f†Rf−1) + t* f†c − t c†Rf. The four values give the quadratic coefficient and minus the product of the two linear factors. The principal branch suffices since ‖c‖ < 1 here and |t| = 1/2.

The one-count quarter turns also determine the **phase** of the impulse relative to this same local port. In each recovered direction the component of c is u + i v. On the ordinary write and return, c = (I−S†)a. Divide each component by 1−exp(iφ) using the calibrated line angle φ. The phases of the line basis itself are arbitrary and cancel between analysis and synthesis. Use this inferred a to generate the matched packet and the [three-band phase change](../../row_23/free_response/README.md), which is orthogonal to it at the same line powers. On new copies take the four strong settings in each packet at thirteen counts. All six held complex signals agree with the independent direct single-quantum reports within 10⁻¹⁰ in the replay. The receipt stores the one-count and held quarter turns in `calibration_raw` and `held_raw`.

Averaging over the 26 reconstructed lines gives the uniformly mixed single-quantum response. Both calculations check it against the previous direct preparation on **all 18 comparisons**, and check the 78 ordinary one-count line reports separately. These are ideal calibration comparisons. The derivative can magnify errors by over 6,600. The finite 0.004 budget for the single-kick test does not certify these finer numbers.

The supplied ingredients still include a calibrated local electric coupling, stationary references, postponed opening and a trusted charge erasure. The comparison identifies differential propagation, with no sensitivity to a common change. It neither supplies an onset scale for OW23 nor establishes free material motion for OW04.

From the research root omit `--archive` without the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.local_input
.venv/bin/python -B -W error -m "$m.read" --archive
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_read"
~~~
