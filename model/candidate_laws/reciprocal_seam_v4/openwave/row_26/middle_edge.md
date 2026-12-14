# Can the two ends of the middle triple read its entropy slope?

**Yes, with one reversed yes/no question.** Five single-visit experiments between them suffice. If every success must mean an ordinary repeat, no nondecreasing combination works on arbitrary variations, even with access to all past and future visits.

[Exact checks](test_middle_edge.py) · [Registered Level 4 path](shared_relays.md) · [Local transport](source_transport.md) · [Reference and branch costs](edge_calibration.py)

## 2a · Two recorders, four visits

Use 291–290–481–483–480 on the same fixed exterior. Link numbers start at one. A visits 1,3 and B visits 2,4. Immediately before A, label the upcoming visit 0. Include a preceding B by preparing the trial one visit earlier, so visit −1 starts its own run. The symbol −1 does not require reading an unrecorded past. Use fresh aligned copies for each test and count all outcomes. For a prescribed input at 0 the earlier preparation must evolve to it by B. No stationarity of the variation is assumed.

At the selected contact the named holder asks whether its own colour repeats across the visit in a uniformly chosen [calibrated basis](live_source.md). An ordinary repeat has probability r with active odd rate p = 3−4r.

| Visit | Holder | Link | Tickets | Success |
|---:|---:|---:|---:|---|
| −1 | 290 | 2 | 2 | Repeat |
| 0 | 290 | 1 | 1 | Change |
| 0 | 483 | 3 | 3 | Repeat |
| 1 | 290 | 2 | 1 | Repeat |
| 2 | 290 | 1 | 2 | Repeat |

Draw one of nine tickets uniformly. Write R for success, o and i for the outer and inner active odd rates. By the [continuity identity](source_transport.md#five-visits-suffice-on-every-input), q₂ = −o₀+i₀+i₁+2o₂. Link 2 retains its own sign across B. Thus

    M = q₂ + 2p₂ + 2p₃ = 2i₋₁ − o₀ + 3i₀ + i₁ + 2o₂ = 25 − 36R.

The check covers all 243 colour words and their coherences. At a faithful middle reference with per-outcome probabilities proportional to exp(−gM) in this branch basis, the entropy differential of that register is g δ⟨M⟩ = −36g δR. This predicts the derivative from separate boundary trials. A calibrated error ε in R costs 36gε for a single reading. Reversing one success convention is part of the supplied instrument.

**Stationary control.** If the preparation repeats after BA, then o₂ = o₀ and i₋₁ = i₁. The same M now has mean o₀ + 3i₀ + 3i₁. Draw ordinary repeat tickets in proportions 1,3,3 at visits 0,0,1 respectively. Their success rate Rₛ gives ⟨M⟩ = 21 − 28Rₛ. The [stationary identity](full_branches.md) gives x + 6y, also recoverable on the common-plane family from [later messages between 291 and 480](boundary_history.md). Those messages use different observers and a different instrument. The identities predict a score. Converting its change to an entropy slope requires checking the reference probabilities and support of the chosen register before reusing g.

## Why the change question matters

Here are two possible input mixtures with the same inventory. Entries are numerators over **3873**. The first five columns are odd probabilities in ticket order.

| Preparation | i₋₁ | o₀ | i₀ | i₁ | o₂ | Mean M |
|---|---:|---:|---:|---:|---:|---:|
| Minus | 64 | 64 | 64 | 64 | 64 | 448 |
| Plus | 65 | 917 | 65 | 497 | 269 | 443 |

In fact **every** active odd rate increases by at least 1/3873 on plus while M falls. This also gives a tangent at the supplied full-rank five-holder extension of the reference. Add a sufficiently small multiple of the difference of these preparations, with common colour averaging if desired. All ordinary repeat rates then fall together with the entropy. A nondecreasing function of those repeats cannot cancel the slope if the direction is admissible at fixed volume. The complemented score instead rises by 5/(36·3873) between the two preparations.

To check every integer time, use five words with one marker and four identical colours. Each pⱼ is the projector onto the normalized difference of neighbouring positions. Set F = BA, L = Re(F+F²) with Hermitian real part, E the projector onto the two extreme positions, and S the projector onto the uniform word superposition. Prepare

    3873 ρ₊ = 32L + 69I + 1728E,
    3873 ρ₋ = 64I + 3553S.

Both are positive since ‖L‖ ≤ 2. An active projector P pulled to the origin is a sweep conjugate of p₁,p₃ or of A†p₂A,A†p₄A. It kills S. Since L commutes with F, tr(LP) is always −1/8 on inner and −1/2 on outer contacts. For inner contacts the excess numerator is thus at least 5−4 = 1. For outer contacts use

    24L + 10I + 288E > 0.

Its five leading minors are 316, 4444, 47164, 85429, 791362. Thus tr(EP) > 1/144 on every outer contact, and the excess is greater than 5−16+1728/144 = 1. The proof includes both directions of time. In contrast tr(EM)=0, tr(M)=7 and tr(LM)=−5/4.

The exclusion is for monotone use of ordinary active repeat marginals on undisturbed copies. Other joint records, restricted variations and altered contacts have separate tests. Neither a proper volume nor a physical area follows from the chosen success convention.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_middle_edge"
~~~
