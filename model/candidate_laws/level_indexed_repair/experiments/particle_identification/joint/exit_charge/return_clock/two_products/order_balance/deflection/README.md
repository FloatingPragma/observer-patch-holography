# Same deflection setting, different recoil partner

On the two-order release, a paid turn at the candidate catcher changes **which outside observer receives the current surplus**. It does so identically whether the other product goes to the high-work or low-work reference. This makes a clock-free measurement possible in principle. The mass hypothesis predicts different incoming momenta for the two partner choices at *each* catcher. A physical deflector would have to distinguish them or exchange a different impulse. [Four original stopping readings](../README.md) · [Experiment plan](PLAN.md)

### An observer comparison on the released pair

The original emitter deposits into a vacant catcher. On the comparison arm we give that catcher a resident before the release so that it can forward the surplus. If the enrolled emitter acts second, we first complete the other emitter’s original two-grant release and retain its deposits and clocks.

| Emitter | Candidate catcher | Outside monitor on initial door | Outside monitor on next door |
| --- | ---: | ---: | ---: |
| 33360896 (A) | 33360903 | 33360898 | 33360900 |
| 32674305 (B) | 32674310 | 32674307 | 32674309 |

Give one additional grant at the candidate catcher before emission or after the pair has settled. In the **early** arm the preparation pays the initial monitor and rotates the catcher. The science payment then reaches the next monitor. In the **late** arm the current released pair pays the initial monitor and the subsequent grant pays the next. Each monitor ends with exactly one received payment in either timing. The catcher can identify its first outward door after the receipt from its own emitter using its uninterrupted local notebook. Its payee confirms the corresponding ticket. At the science cut the receiving monitor alone saves one grant on each of its three tasks. Withhold the current emission and neither monitor gains a task during the science window. Matching the pre-rotated door and resident holdings by preparation gives the early result without the conditioning ticket.

Every other payment in the science stage matches the original capture, including the nearby emitter's two issues and the distant partner's unchanged receipt. In first position the reference catcher is 33363974, priced at H; in second position it is 33358343, priced at L. The work meter counts grants. Interpreting its two levels as stopping energies requires a separate calibration. For each given deflection setting, the full local door books and priced stock/door readings at the direct catcher and both outside monitors agree across these two partner choices. Two admission orders per emitter, four steering preparations, source on/off and two inlet priorities give 64 exposures. Physical collars of widths three and six reproduce the books. [Native records](books.json.gz) · [Acquisition](acquire.py) · [Independent ticket and task reader](read.py)

### The momentum ratio required by the same four assignments

Assume the original events have two freely stopping products with balanced momenta in a common frame, the same reference rest energy R, and two positive translational stopping energies H > L on both arms. Set c = 1, k = H/L, and u = R/L. The reference momentum satisfies p² = Y(Y+2R). For either candidate catcher's first versus second release the required ratio ρ obeys

$$
\rho^2 = \frac{k(k+2u)}{1+2u}
        = k+\frac{k(k-1)}{1+2u}.
$$

The crossed pairing with candidate work H and reference work L has candidate rest energy $R/k-(k^2-1)L/(2k)$. Requiring a nonnegative mass gives $u\ge(k^2-1)/2$. Hence **$\sqrt{k}<\rho\le\sqrt{k+1-1/k}$**. For the nominal task calibration k = 3/2 the lower and upper limits are approximately **1.225 and 1.354**. The exact endpoints are $\sqrt{3/2}$ and $\sqrt{11/6}$. Under the [terrestrial charged-lepton assignment](../SPEED.md), the central input values instead require **ρ = 4.09388** at both direct catchers.

Given independent measurements of k and ρ, the reference scale follows from $R/L=(k^2-\rho^2)/[2(\rho^2-k)]$. Substitution into the original mass shells fixes all three candidate-to-reference mass ratios; an absolute time, length or atomic frequency is unnecessary. A common transverse impulse J in both partner orders would give $\tan\theta=|J|/p$ for a free incoming body, so $\rho=\tan\theta_L/\tan\theta_H$ using angles relative to the incoming directions. An impulse with an unknown longitudinal component requires an independent correction.

### What the two monitored directions already test

Suppose a momentum reader assigns one magnitude z to the candidate's identical local steering response in both partner orders. If the two reference momenta are p_H and p_L, the fractional unaccounted vector momentum in either pair is at least $|p-z|/(p+z)$ by the reverse triangle inequality. The worst of the two is smallest when $z=\sqrt{p_Hp_L}$, and is then $(\sqrt\rho-1)/(\sqrt\rho+1)$. For each candidate catcher, at least one of its two events would therefore have an unaccounted momentum above **33.8%** of the pair’s summed scalar momenta under the terrestrial reference calibration. This excludes a momentum-closed interpretation that assigns momentum by these catcher and monitor records alone. Guide recoil, a different stopping-work calibration and an incoming distinction invisible to this apparatus remain possible.

There is a second test that needs only the **two outgoing axes** to be calibrated. For each partner order, require the same incident momentum vector across the two settings. For each setting, require the same net apparatus impulse across the two orders. The difference between incoming momentum vectors must then equal the difference between the outgoing vectors in either setting. If each monitor measures a common sharp outgoing direction across orders, that difference must lie along both monitored axes. Two non-collinear axes force the difference to vanish, in conflict with the positive lower bound on ρ. The proof permits different incident bearings in the two orders. A coarse aperture can contain two different outgoing bearings. [Finite implication](AngularMomentum.lean)

The paid steering shows a reproducible choice of recipient on the same paired releases. Native detector identity alone gives neither a sharp inertial bearing nor a common mechanical impulse. The source-off, preset-door and late-payment controls display the work-funded explanation that an independent bend or stopping experiment must distinguish. OW-02 remains Conditional. The stopping-energy and mechanical-impulse calibrations are open.

Three further observers each identify a different one of the catcher and its two exit monitors as the weakest source of receipts. If weaker signals mean greater range for each witness, this excludes collinear positions in a stationary Euclidean reconstruction. With a common range calibration and sharp directions the terrestrial mass assignment predicts an order-dependent apparatus impulse greater than 30.36% of the two budgeted momenta combined. [Third-party range comparisons and impulse bound](landmarks/README.md)

Run `python3 -IBS read.py` for the archive and inference, and `python -IB acquire.py` in the simulator environment for both collar widths. From RER's `Lean/` directory run `lake env lean /absolute/path/to/AngularMomentum.lean`.
