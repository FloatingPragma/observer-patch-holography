# A moving neutral source changes a tagged arrival in opposite directions

**Both receivers first detect a visitor at write 7. At 10 the moving source raises the forward first-hit probability and lowers the reverse one.** Recording five electric answers erases this asymmetry. A single answer can reverse it. The contacts and their clocks stay fixed throughout.

[Rates and controls](visitor_flight.json) · [Path calculation](visitor_flight.py) · [Independent native replay](test_visitor_flight.py)

## 2a · Matched senders and first hits

Use [entry 1235](guide_scale.md) at Level 202 r13952, release
`20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups. Attach L = 1370901771 at 2 and R = 1370901769 at 5 to the six neutral holders in guide order. Prepare either the uniform or the [moving launch](../row_26/moving_ceiling.md) on 1…6. Put a single colour 1 at L with its [frozen compensation](visitor_balance.md), R vacant and all active fields zero. Reverse the visitor and its account on fresh copies keeping the source fixed. No other active label carries charge.

The priorities give (L2,R5), (23,45), (12,34,56), repeating. Each holder counts its continuing writes including waits from the matched release. This three-write schedule differs from the two-write unprobed preparation test. At each receiving spoke visit ask only whether the charge arrived. Stop on yes. Preserve coherence within no. Include timeouts after 13. The aligned starts and intermediate nondemolition tests with no added phase or wait are supplied.

| First yes, probability per launch | 7 | 10 | 13 |
|---|---:|---:|---:|
| Uniform either direction | .01562453 | .03145107 | .03904002 |
| Moving L to R | .01562453 | .03262703 | .03808116 |
| Moving R to L | .01562453 | .03002293 | .03953900 |

Capping the first-hit time at 13 gives mean 13−6p₇−3p₁₀. Forward minus reverse changes by **−.00781230** aligned writes. This is a difference of ensemble means. Omitting the earlier inquiries defines a different instrument.

## 1 · Where the timing difference comes from

With one charge, each seam carries one unit of flux in magnitude precisely when it separates the sender and visitor. For a specified charge trajectory the other letters evolve by neutral turns and permutations, an isometry multiplied by a scalar. A move changes the number of nonzero seams by one. Its probability from the [v4 generator](../../SPEC.md) is P = (g sin w / w)², g = π/4, w² = g² + (1/216)². All idle electric phases are retained. The unique earliest trajectory L234455R makes five moves, one forced stay at 5 and one idle step. Thus p₇ = P⁵(1−P) for **every** source. Visits 1 and 4 cannot hit.

The contact schedule is reflection symmetric. On the moving family reflection exchanges a and b while fixing the complement term t. The difference of two rates is linear in the preparation, so the directional difference at 10 obeys

    p₁₀(L→R) − p₁₀(R→L) = .01302050610 [Pr(odd 45) − Pr(odd 23)].

The coefficient is rounded from the six interfering trajectories. The signs are measured separately at release. Reflecting the source reverses the difference while preserving full entropy and conserved exchange. Both [steady pairs](../row_26/exterior_pair.md) are reflection invariant. On −V₀ the two directions both change from .03080846 to .03036066 at 10 despite unchanged exchange and pressure profiles.

**Electric control.** There are exactly six trajectories that hit first at 10. Their positions at counts 3 and 6, sorted from the farthest along the path, are (4,6), (4,5), (4,4), (3,4), (2,4), (L,4). At every earlier cut they occur in that same weak order along L23456. Thus a yes or no question about nonzero flux on one link separates at most one successive pair. Five questions are necessary to distinguish all six by predetermined, individual seam readings. Ask on L2, 23, 34 after 3 and on 45, 56 after 6. Reflect these choices with the sender. This suffices.

Keep all outcomes, ignoring the answers when counting hits. Mutually distinct records remove the cross terms. Each path separately has source-independent probability, so p₁₀ becomes **.02734302** both ways. With just the 23 question at 3 the difference instead becomes **−.00001531**. Absolute errors below .000007 per rate resolve both signs. The receipt includes all 32 subsets. No minimum is claimed for other instruments.

## 2b · Timing versus transfer

Apply the [extra-wait test](packet_clock.md) on either direction independently. Normalize each first-hit sequence by its first nonzero value. A positive gain and independent nonnegative random delay in integer writes preserving this onset can only increase each later normalized entry, because the immediate term already reproduces that entry. Here the changes at 10 and 13 have opposite signs on each direction, even allowing .00005 absolute error per rate before normalization. Neither sequence is a delayed copy of the other. These are required resolutions on ideal probabilities.

The tag transports a calibrated colour unchanged on successful detection, since every path transports the same single colour and its price is independent of colour. The charge-only flight experiment needs no angular identification. The result establishes shape changes from material interference at fixed first contact. A time-dependent medium, path-dependent loss or sub-write sampling can evade the extra-wait comparison. Physical light propagation, a proper clock ratio, bearing and area remain uncalibrated.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.visitor_flight`.
