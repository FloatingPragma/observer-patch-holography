# A two-date test for a proposed mass reference

**2a · Two ratios are −10 and −21 on all four Q closures.** The
available field supplies the reference arm. A second scalar of a known
mass could turn a change of these ratios into a duration comparison
without transferring detector gain between dates. A local change in
the springs can imitate every original listener. One extra side
distinguishes the example below.

[Replay and controls](test_q_ruler.py) · [Pulses](q_strip.md) ·
[Reciprocal gains](../row_27/q_reciprocal.md) · [Earlier six-seat test](pair_modes.md) ·
[A charge transfer that imitates the sign](q_live_ruler.md)

## Which entries are available?

Repeat the Level 202 r3000 [Q release](q_release.md), DE compensation,
release `20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Hold the charges on each sharp word. Compare opposite electric phases
±1/6 after field record one, taking half the positive-minus-negative
electric mean. Keep separate copies for each terminal reading.
Lag one is field record **two**. The test continues the same free update
to lag two, beyond the [first strip receipt](q_strip.json). These are
simulated controls on displaced inputs with matched initial means.

| Source dart out of M | Q rim, lags 1,2 | M rim, lag 1 | BK rim, lags 1,2 |
|---|---|---|---|
| q = 7412→7456 | 1, 10/9 | −½ | 0, −1/18 |
| b = 7764→7784 | 0, −1/9 | −½ | 1, 7/6 |

Add 1597170000 to the short addresses. Q, M, BK read 7413→7458,
7414→7415 and 7765→7786. The face indices are 12, 3, 1 respectively.

## The conditional inverse

In the [surface scalar](surface_metric.md) let ψ be the signed potential
response relative to the blank, K the diagonal kinetic matrix and L the
weighted graph Laplacian. Here ψ uses the raw units called φ in the
[scale comparison](q_scale.md). Match the raw impulse profiles between
species. The diagonal shift commutes with a static change of field
units. A known mass could calibrate duration without setting an
independent unit of the rescaled field. Test a second scalar changing only the local
quadratic potential by ½ Σ Kᵢ dᵢ ψᵢ² where dᵢ=m² Nᵢ². Here m is one
common inverse proper time and Nᵢ the duration of a write. Require
matched intervals, couplings, boundary response and impulse profiles
up to a common action scale and a multiplier per pulse. For pulse
momentum b and zero initial potential response,

    ψ₁ = K⁻¹ b,       ψ₂ = (2I−K⁻¹L−diag d) ψ₁.

Both species must have the indicated first profile. In particular the
far end of each rim read has zero ψ₁. It need not have zero ψ₂. With G
the rim difference and a nonzero first hit, the difference of lag ratios
G₀(2)/G₀(1) − Gₘ(2)/Gₘ(1) is dᵢ. This removes static receiver gains.

Allow an independent gain even at each date and for each species.
Write i(q,2) for the reading at i from q at lag 2. Compare

    R_Q = Q(q,2) M(b,1) / [Q(b,2) M(q,1)] = −10 + 9d_Q,
    R_B = BK(b,2) M(q,1) / [BK(q,2) M(b,1)] = −21 + 18d_B.

The cross arrival has zero first hit on both ends and therefore
no diagonal mass correction at the next date. The coefficients use
the calibrated reference table. Every pulse scale and site-by-date
gain cancels if it multiplies the matching entries. A gain varying
by source at a receiver, timing slip or pulse-dependent drift need
not cancel. Offsets must be removed by the paired signs.

**2b · Prediction.** For positive shifts the squared duration ratio
is 2(R_Q+10)/(R_B+21). Absolute durations require the mass calibration.
Compare this ratio to the squared time ratio from independent local
standards on the same intervals before using it with optical areas.
The present entries alone do not test the second species.

## Distinguish an altered spring

Take d_Q=1/16, d_B=1/64, d_M=1/32 and d₁₀=1/24 as controls.
Alternatively put no mass anywhere and add symmetric spring weights
Kᵢ dᵢ from faces (12,1,3,10) respectively to (26,8,6,11).
All four new neighbours have zero first response. The springs give
exactly the diagonal change at the driven faces. The new neighbours'
recoils miss all seven original readouts. This holds for every linear
combination of the three strip pulses through lag two.
On q the extra dart 7458→7459 from 12 to 26 reads **1/80 lower** in
the spring trial. It sees the extra 1/16 divided by face weight five.

A more general check uses q minus b, normalized so ψ₁ is +1 on Q and
−1 on BK only. Sum lag-two potentials with weights 6Kᵢ over the two
faces and every neighbour, using face 10 as a quiet reference.
Call the signed sum S, **using the lag-two response itself**, with
no subtraction from the massless prediction. Read M to 10,
Q and BK to M, and each other neighbour to its driven parent.
Choose the lexicographically first directed address pair on parallel links.
Use the same calibrated units on all links. Each ungrounded reciprocal
spring contributes zero in the sum, even if its value changes between
trials. Its two contributions cancel since every active endpoint and
its neighbours are included. The first term also sums to zero.
The result is S = d_B−d_Q, here −3/64 versus zero for the spring control.
The replay uses the registered weights 6Kᵢ equal to the face weights,
including those beyond the three calibrated sites. With exact weights
and impulses, errors ε per signed difference cost at most 48ε by the
weighted path lengths. This uses nearest-neighbour support and the
quiet reference. A spring to a fixed external anchor acts as an on-site
term and defeats the distinction.

## A signed prediction on the four preparations

The twelve electric differences give S = 0 on every registered
massless arm. For a second scalar with one fixed positive m, use the
[area table](q_scale.md) and the [surface relation](surface_metric.md)
Nᵢ² = Areaᵢ √det Vᵢ, with each optical determinant fixed across words.
Then the proposed fixed-volume comparison requires

    S_AD = S_BC,     S_AC = S_BD,
    S_AC − S_AD = m² (ln 2 / η) (√det V_Q + √det V_BK) > 0.

This sign uses 6K_Q = 6K_BK = 1 and first increments +1 at Q, −1
at BK. Changing (d_Q,d_B) from (1/16,1/64) to (1/64,1/16)
gives +3/32 even with the tested spring perturbations. In this control
the sign survives errors below 1/1024 per link in each of the two
signed responses. The prediction requires a common calibration on
all four words. An arbitrary word-dependent mass would spoil it.

**Boundary of the inference.** Electric readings determine potential
differences. The mass hypothesis needs a fixed scalar origin or a
specified zero-mode prescription. A hidden uniform addition a to ψ₁
would add a(dᵢ−dⱼ) to the mass correction on i→j. The registered
[c4 bracket](../../../reciprocal_seam/SPEC.md#declared-construction)
keeps total magnetic flux fixed. A bare nonuniform diagonal kick
can violate that constraint. Subtracting a spatially constant change
of velocity to restore it is invisible to these rim differences at lag
two. The table checks a free field and supplies no clock-sensitive
mass term, independent anchor or matched massive copy. Setting a local
pin by hand would measure that setting.

From RER run `python -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_q_ruler.py`.
