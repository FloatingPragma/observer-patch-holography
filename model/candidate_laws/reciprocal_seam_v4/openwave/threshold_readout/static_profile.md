# Can a static charge profile identify the electric price?

**Yes, on the tested pure stationary branch.** A broad probe sees .00656805 and a fine one .00891362 after one charge has redistributed on six holders. Doubling the guide halves each deficit relative to 1/108. The stationary charge frequencies themselves recover the same underlying 1/108 on both waves and predict a third profile. The inverse detects a 25% change confined to the fine wave. Preparing a stationary mixture can fool it.

[Readings](static_profile.json) · [Calculation](static_profile.py) · [Interval bounds and controls](test_static_profile.py) · [Earlier phase shifts](collapse.md) · [OW-23](../row_23/README.md)

## What the holders record

Use the [same Level 1 path, exterior and neutral ruler](extent.md#a-common-preparation) and [integer circulations](collapse.md#what-the-holders-compare). Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` supplies wiring and priorities for simulated follow-ups. Release the first six or all twelve holders on

    4 → 7 → 6 → 20 → 78 → 37 → 39 → 36 → 74 → 33 → 13 → 10.

One lower moves among identical colours with all corresponding link writes. Keep other contacts and faces parked. A sweep spans three matched continuing counts including waits. The broad and fine probes h are (1,1,0,−1,−1) and (1,−1,0,1,−1) on six holders. Insert a zero and repeat for twelve. Independent neutral exchange probabilities give 1−cos k = .5 and 1.5, hence k = π/3 and 2π/3 per link. Apply +h or −h through every visit, keeping bypass prices fixed within each setting.

At each setting supply a pure sweep mode. The simulation prepares the lowest angle on [−1,2π−1) after subtracting the spatial mean electric price per visit. The inverse below needs no angle value or absolute phase reference. It applies to **any** pure stationary mode passing the branch checks.

* At one sweep each holder reports whether it carries the lower. Call the frequencies pᵢ. Count every release.
* On separate identical copies just before each contact measure its odd exchange sign including the write. Only a coarse orientation is needed.
* Compare independent copies at release and one sweep later with the whole-guide odd swap. For a common preparation ρ and sweep U its rate is (1−tr(ρ UρU†))/2. Exact zero certifies purity and stationarity by Cauchy–Schwarz. Numerical zeros here are consistency checks on the supplied modes. No robustness to arbitrary preparation error is assumed.

## Remove the motion using the measured profile

Allow an arbitrary static site price dᵢ in radians per count when the lower is at i. No quadratic field model is needed yet. Use the separately [calibrated](origin.md) exchange g = π/4 on its short branch. Since a link is the only exit from either side of its cut and acts just once per sweep, stationarity forces zero net transfer on that visit. Thus every position frequency is constant at all visit boundaries.

For neighbours i,j set t = (dⱼ−dᵢ)/2, w = √(g²+t²), b = cos w + it sin(w)/w and q = g sin(w)/w. From the [registered generator](../../SPEC.md#the-local-comparison), stripping exp(−i(g+(dᵢ+dⱼ)/2)), the outgoing amplitude at i is b ψᵢ + iq ψⱼ. Its ratio to ψᵢ has modulus one. With r = pⱼ/pᵢ and a = |b|, its angle relative to b is ±α, where

    α = acos((1 + a² − q² r)/(2a)).

The odd rate o gives Re(ψᵢ* ψⱼ)/√(pᵢpⱼ) = (pᵢ+pⱼ−2o)/(2√(pᵢpⱼ)). Require this above .75. Since Re b > .7 and |Im b| ≤ .1 on the stated interval, Re(b* ψᵢ* ψⱼ) is positive. This selects +α at both ends. Relative to an idle visit at i the angle gained is therefore

    ηᵢⱼ = −g − t + arg b + α.

Every nonparticipating count pays the same dᵢ. Thus the phase accumulated at i over a sweep is −3dᵢ + Yᵢ with Yᵢ = Σⱼ ηᵢⱼ over neighbours. This must be common modulo a turn. For the oriented gradients Dᵢ = dᵢ₊₁−dᵢ the closure is

    Dᵢ = (Yᵢ₊₁−Yᵢ)/3.

This equation depends only on D, the measured p and g. On |Dᵢ| ≤ .2, .7853 ≤ g ≤ .7855, .49 ≤ r ≤ 2.05, the [interval test](test_static_profile.py) gives .4 < α < 1.26. Hence |η| < .8 and 3|Dᵢ| + 4 max |η| < 2π. No turn is omitted.

**Uniqueness and precision.** The same interval calculation bounds the absolute derivatives of η in t, r, g by .5, .85, 8 respectively. It uses sinc(w) = ∫₀¹ cos(wx) dx so sinc′(w)/w lies in [−1/3,0], and |∂q/∂g| ≤ 1. Each closure has at most four terms and t is a half difference. Its maximum-norm contraction factor is at most 1/3. Clip to the gradient box during iteration and require a solution of the original equation afterwards. This proves uniqueness within the box. If pᵢ ≥ .048 and each p and g costs at most ε, the ratio costs at most 64ε while staying in the stated box. Gradient errors are bounded by

    (4/3)(.85 × 64 + 8) ε / (1−1/3) < 125 ε.

At ε = 10⁻⁶ the measured profiles stay inside these bounds. The odd comparisons only need to certify the orientation. These are sensitivity requirements conditional on a pure stationary preparation and a valid static price model.

## Which interaction changes with scale?

Write Sᵢⱼ = +1 when position i is at or beyond cut j, −1 otherwise. The internal field in thirds on placement i is E = 2Sᵢ + u. Assume the internal price at a visit is Eᵀ K E plus a fixed linear term, with K symmetric. An arbitrary fixed site price and any scalar depending only on u are invisible in the following comparison. A hop to the right changes only one cut by +4. The signed price gradients thus give the whole vector

    K h = [D(+h) − D(−h)]/16,      χₕ = hᵀ K h / ‖h‖².

For the pure waves the inferred χₕ costs less than 16ε. This identifies the coupling acting on the moving charge. It assumes calibrated writes and no other position-dependent response to the setting.

A second quantity keeps the **static polarization**. Read the electric means after allowing a stationary preparation at each sign. Their half difference is F = h + Sᵀ(p₊−p₋). The gain is h·F/‖h‖². Define the screened price as (K h)·F/‖h‖². It compares the internal directional electric force 2hᵀ K E on the two preparations, divided by 4‖h‖². For the quadratic price that force is also its central unit difference at fixed placement, up to a constant from the linear term. The calculation infers it from the stationary reports. It excludes wiring costs and gives a finite field comparison, distinct from the [weak phase curvature](extent.md#does-the-same-scale-enter-a-continuously-applied-price).

| Holders | Broad gain | Fine gain | Broad screened price | Fine screened price | χₕ on either |
|---:|---:|---:|---:|---:|---:|
| 6 | .709349 | .962671 | .00656805 | .00891362 | .00925926 |
| 12 | .854675 | .981336 | .00791365 | .00908644 | .00925926 |

## A held prediction and two ways to fail

For a static quadratic price, D(u) is affine in u. The average gradient of each opposite pair gives D(0). Add both half differences to predict the gradient on the sum of the waves. Reconstruct the site prices by summing, remove their mean, and use the same three visits and stationary branch convention. Holder 4 on six sites has probability **.26141553** of the lower on the positive sum. All positions on both signs and lengths agree to 2 × 10⁻¹² at nominal simulated rates. The prediction uses the supplied branch choice. The inverse error bound alone gives no such precision for predicting near-degenerate eigenvectors.

* Add (h_fine·E)²/(432 ‖h_fine‖²) to every visit as a changed-law control. The recovered broad price stays 1/108, the fine one becomes 1.25/108, and the same mixed trial now gives .26764185. The control changes the stationary preparations as well as the field law.
* Mix the first two modes 95 to 5 on six holders at each broad setting. All sharp profiles remain stationary and the orientation checks pass. Applying the pure inverse would give .00894184, low by over 3.4%. The odd swap rate .0475 catches the mixture. Equal location frequencies over time alone cannot certify the inference.

The physical charged onset in [OW-23](../row_23/README.md) remains open. The static response on this guide changes with a supplied mobile charge and its dilution. Its measured first excitation gap changes with guide length. Eliminating the motion recovers a constant on these waves. The calculation leaves other preparations, other effective interactions and an independently identified lightest physical charge untested.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.static_profile" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_static_profile"
~~~

Omit `--mounted` to replay the deposit alone.
