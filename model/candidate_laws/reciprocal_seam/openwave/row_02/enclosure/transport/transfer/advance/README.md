# Can an unseen support pay for both signs of an incoming pulse?

**The opening gains 1/12 of field work on one preparation and loses 1/12 on the other. Three readings of one seam test whether a common independent support could have paid the difference.** On the ideal c5 records the support finishes in the same condition for both signs within each outcome. A separate copy of the sign given to the service defeats this inference.

[Calculation](measure.py) · [Readings](readings.json) · [Controls](test_advance.py) · [Balance across the opening](../birth/README.md)

## Equal incoming work

Use the [balanced ring](../birth/README.md) at Level 202 footprint 79044661257994, release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. A = 1553752664 and H = 1553752688 compare opposite signed readings. Only the contacts and original opening come from the archive. This calculation uses the restricted two-ring apparatus with a quiet second ring. Opening the surrounding faces [changes the instrument](../escape/README.md).

Index the first ring from A toward H. With propagation and primary service parked, exchange seam 4 then seams 3,2,1,0,5,0,1,2,3. Seam j goes from j to j+1 modulo six. This restores every label and adds −1 to each oriented electric mean. Reverse the word for +1. Supply the stationary gradient and the c5 transverse ground before each word. Both launches have work 31/72 above the common fluctuations. Keep the preparation record away from the opening. The test of independence below requires a common fresh service at the end of preparation.

Let the ordinary strict comparison run once. On fresh copies read the outward seam at release and after one or two free counts on the matched c3 and c6 records. H sorts by the lower moving to H or staying at A. Both coins count. Each outcome has probability ½.

| Launch | Stay means | Move means | Mean work change |
|---|---|---|---|
| −1 | −5/2, −11/6, −17/18 | 1/2, 5/6, 23/18 | −1/12 |
| +1 | −1/2, −7/6, −37/18 | 5/2, 3/2, 1/6 | +1/12 |

Only a move changes the instant electric reading at A, adding three thirds. With launch sign s the prior reading is −3/2+s, so the moving bill is s/6 from the difference of squares divided by 36. The [principal additive generator](../../../../../row_26/catalogue_source/transfer/NOTE.md) gives a mean difference between signs of **0.188068672114** instead of 1/6. The stationary change is identical for both signs and the oscillatory difference gains θ/sin θ with cos θ = 2/3. Its local placement is a separate question.

## A purity test at the same seam

At fixed charges on the first ring there is one oscillator. Subtract the stationary seam value fixed by the outward sums and zero circulation. The remaining electric coordinate u and magnetic mean B advance by

    (u,B) → ((u+B)/3, B−2u).

The work numerator is 6u²−2uB+B² with symmetric products. Apply the same map to deviations from the target displacement. The numerator equals (9/2)u₀² + u₁² + (9/2)u₂². The three quadratic forms are linearly independent and both end coefficients are nonzero. Two consecutive electric squares do not suffice in this class.

For each table entry take the expected square of the raw reading minus its listed target, with the subtraction **before** squaring. Call this V. For each outcome the residual mean occupation is

    n = ((9/2)V₀ + V₁ + (9/2)V₂)/(36√5) − 1/2.

This uses the oscillator bracket [u,B] = 18i and gap √5 in quadratic units. The c5 prediction V = 9√5/5 gives n = 0. A displaced first excited level has the same means but gives n = 1. The nonvacuum probability after removing the target displacement is at most n. The test requires the actual second moments, calibrated noise and tails. No count precision is claimed.

## What can a common support learn?

The inputs are coherent shifts of the same oscillator by opposite unit circulations. Their overlap magnitude is γ = exp(−1/(3√5)) = 0.861508, using 1/6 of work per displacement. Within each outcome both signs receive the same further write, so the target overlap is still γ.

Assume the same isometry including all supports, with the same independent initial support, no other sign input and unchanged sharp charge sectors. For exact pure targets, each conditional output factors into its target and a remaining record. The global inner product is the sum of the two target overlaps times their respective record overlaps and branch weights ½. Its magnitude can reach γ only if both record overlaps have magnitude one. Thus even a private record cannot make a different payment between signs through an observable of the support alone. This conclusion allows different payments between stay and move.

For an error bound let ε bound the residual occupation averaged over outcomes on each sign. Project the global output in each branch onto its target and collect the remaining amplitudes, with their branch weights, in one vector per sign. Each has norm at most one. The discarded vectors have norms at most √ε. Each cross term in the input overlap is bounded by √(ε(1−γ²)) because the residual in each branch is orthogonal to its own target. The residual pair contributes at most ε. Absorb target phases separately on the branch labels. The two retained vectors then have absolute overlap at least

    L = max(0, 1 − (2√(ε(1−γ²)) + ε)/γ).

The half trace norm of their outer-product difference is at most √(1−L²) by the rank-two formula. Dephasing the branch labels cannot increase it. Tracing the field adds only the discarded positive terms, at most ε more in distance. Thus the change in a support reading of spectral width W, even one chosen by the outcome, is at most **W(√(1−L²)+ε)**. For ε ≤ 10⁻⁶ this is below 0.049 W. A splitter diverting part of the pulse to a fresh oscillator tests the bound with nonzero disturbances.

## What would the boost balance require?

Project the baseline with A at 0 and H at 1. Assign the opening square to its midpoint, as on the supplied regular hexagon. The immediate quadratic field moment changes by s/24 averaged over outcomes. The differential is **1/12**. Any stationary stock terms have identical mean changes for the two signs. Under the [complete boost balance](../birth/README.md), the difference in advances must therefore be 1/12 plus the difference in remaining moments. If that remainder is solely an independent support observable of width 1, the stated precision and a measured 1/12 differential imply an advance difference greater than 0.034 before other errors. No initial momentum or common rest frame is inferred from equal incident work.

For a check of the moment itself, let gⱼ be the six stationary electric readings for that branch, xⱼ the link midpoints and W the measured work including the static part. Place the remaining magnetic square at the face centre. Then the moment is W/2 plus Σ(xⱼ−1/2)gⱼ(gⱼ+2〈u−B/6〉)/36. The three squares of the **unshifted** oscillator readings recover its contribution to W, and 〈u−B/6〉 = (7〈u₀〉−3〈u₁〉)/6. Subtract each launch's own incoming moment and the common ground. Carry errors on this reading and on the stock frequencies separately.

The scalar energy balance is already restrictive. With exact output purity and these fixed stock terms, a common independent support alone cannot pay the observed **1/6** work difference. A drive, a field-dependent interaction, a prior sign record or a failure of the assumed energy balance would change the inference. For example, give the service an orthogonal sign label. A store at the midpoint starting at 1/6 can end at 1/6 on stay and (1−s)/6 on move, covering both mean differences with unchanged targets. This is an accounting control with an extra record. It proves no spectral conservation law. The signed test constrains changes in the payment. It leaves the [common reversible payment](../birth/README.md) and the absolute price of the lower unresolved.

Run from RER. Omit the Collider option for the deposited inputs.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.advance
python3 -B -W error -m "$m.measure" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_advance"
~~~
