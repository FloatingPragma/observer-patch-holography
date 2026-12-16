# A neutral current read at two leaves

**A charge question at X sends a signal to 1 and Y. Its change measures an independently testable neutral current.** Each half of the neutral preparation alone has the same records in the two arms. No sender or receiver needs a phase reference for the charge questions. A comparison three writes later fails as a current meter.

[Calculated probabilities](fork_current.json) · [Replay](fork_current.py) · [Checks including interval bounds](test_fork_current.py) · [Earlier phase experiment](fork_fringe.md)

## 2a · Preparation and signal

Use the [1235 fork](tree_reply.md), Level 202 r13952, release 20261203-electric-seams-v1, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups. At X (1370899760) start one +1/3 colour, park its [balancing companions](visitor_balance.md), start all active fluxes at zero. Independently put 0 or 4 fairly at Y (1370901771). Both have zero charge. This extra preparation changes neutral inventory between trials.

On 123456 take u = 040440 or v = 044040, then apply one isolated registered turn to 34. Up to phase this gives (u ± i v)/√2 respectively. On separate copies before attaching the visitor, [holder 3's two label rates](../row_23/neutral_stress.md) give the rightward neutral current J = ±1 before the 23,45 matching. Both have total Q = 6 and odd probability P = 1/2 on 34. The attached visitor changes the dynamics. J refers to the preparation, with no assumption it remains conserved on the fork.

Repeat (45,3X,2Y), (56,23), (34,12). Each holder counts continuing writes including waits from a matched start. After write one X either asks for positive charge and discards the answer (**on**) or waits (**off**). On fresh attempts measure positive charge at the named holder and write. Let C be on minus off, counting every attempt. No other observations intervene. If A and B give terminal hits via X-hit and X-miss, C = −2 Re⟨A,B⟩. The question removes interference without changing instantaneous charge frequencies.

| Holder and write | C on + | C on − | Difference |
|---|---:|---:|---:|
| 1 (1370901816) at 6 | −.11200438 | −.13235687 | .02035249 |
| Y at 7 | −.01877954 | −.03003843 | .01125888 |
| X at 4, reserved | .06638012 | .13146033 | −.06508021 |

At the prompt appointments 1 at 3 and Y at 4, C is exactly zero. Only the X-miss branch can arrive. Hit rates are .12499720 and .06249907 on both arms. These first rates and the impossible earlier hits also calibrate stable affine charge displays. A population-only evolution with an innocuous unread check would give zero at every appointment.

## Why the second arrivals work

Allow arbitrary joint preparations on u,v and their 0↔4 complements ū,v̄, requiring matched marginals on banks 123 and 456. The four words differ separately on each bank. Thus matching is exactly equality of all four diagonal frequencies, testable on either bank. No instrument confined to a disconnected bank can see the difference.

Through these three late readings, seat 6 cannot affect the result. From 6 the earliest sequence through 56,45,34,23,12,2Y uses writes 2,4,6,8,9,10. Reaching X requires 3X at 7. This argument uses the [local exchanges and link phases](../../SPEC.md#the-local-comparison) before reducing to placement words. Seat 6 is 0 on the first two words and 4 on the last two, so the effects are block diagonal. Simultaneously interchanging 0 and 4 at all neutral seats including Y commutes with every gate and charge question. Fair independent Y therefore makes the two blocks identical.

On either block J has off-diagonal entry −i and P has −1/2. Thus a response with upper off-diagonal z has difference ΔC = −Im(z) ΔJ − 2 Re(z) ΔP. These two coefficients can also be checked with the two current launches (half difference) and odd minus even superpositions of u,v (supplied calibration). The calculated rows are

    1 at 6      .01017624546   −.02303504149
    Y at 7      .00562944112   −.01923105071
    X at 4     −.03254010298    .06681610675

At fixed P one leaf suffices. Without that promise the first two rows recover both differences and predict the reserved X contrast as −3.78101032 ΔC₁ + 1.05452495 ΔCᵧ. Using the exact gates, the determinant is below −.000066. For absolute error ε per charge frequency the errors on ΔJ and ΔP are below 2564ε and 960ε. The reserved residual costs at most 23.36ε including its own observation. The bounds require calibrated detector rates and preparation, including the fair Y lottery.

## 2b · Controls and limits

* Keep Y vacant. Mix the + launch and the complemented − launch equally. Compare with the opposite signs at the same weights. Both bank marginals match. Complementation preserves every neutral exchange stress reading at every neutral cut, so both mixtures give the same stress. Yet ΔC is −.017719 at 1 and +.003899 at Y. Filling Y with 4 reverses these changes. Fair Y removes this sensitivity.
* Even with fair Y, supply (u ± ū)/√2. Every proper neutral subset agrees at launch, including all local stresses. The preceding three contrasts vanish. At 1 at 9 and Y at 10 the contrasts are −.00495331 and −.01049277. Information from the sixth seat can now contribute.

This is a current-sensitive material signal on the stated code. Its earliest contact times are unchanged. Neither this current nor the [two-bank scalar shear](../consensus/shear_source.md) has been identified with a common source for a calibrated change of range, clock rate or bearing.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.fork_current`.
