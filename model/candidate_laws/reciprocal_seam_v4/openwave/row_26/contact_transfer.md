# Does a different contact predict the source?

**2a · Yes on these preparations.** Two trials at D and L predict
two withheld return frequencies on a second guide and the early
B–K sign on all three [work launches](free_return.md). The energy
unit here belongs to the field action. The signs alone do not give
a rest energy or a proper time.

[Four trials and six survey rows](contact_transfer_input.json) ·
[Predictions](contact_transfer.json) · [Replay](contact_transfer.py) ·
[Independent checks](test_contact_transfer.py)

## Calibrate before inspecting the B–K answers

The particle survey of 16 December supplied the three-contact stars
with D = 1597177739 lower and L = 1597177738 positive. The extract
pins both inputs and the r3000 and r13952 Level 202 manifests for
`20261203-electric-seams-v1`. These are simulated follow-ups. Only
the contact chart and local loads come from the survey. The apparatus
sets the colours, biases, held exterior and order of visits.

Count one visit from release. Ask on separate copies whether the
stocks exchanged (probability p) and whether the exchange sign,
including the electric write, is odd (o). On a third copy visit all
three leaves once in order and ask whether the first leaf retained
its original stock. It has no second visit, so the prediction is 1−p.
All trials count.

For the [registered two-order generator](../../SPEC.md#the-local-comparison)
let g be the exchange phase, d the signed half difference of electric
prices and ω = √(g²+d²). On the supplied
short branch 0 < ω < π/2,

    r = d/g = (1/2−o)/p,   ω = asin √[p(1+r²)],   g = ω/√(1+r²).

Orient D→L. On the L-centred guide the two biases give electric
values 0 and −1 in thirds. The jump is +4. Thus for d = k(e+2),
k = g(r₀−r₁). The two g readings agree at π/4 and k is 1/27.
At the D-centred guide the two values are 0 and +1. The predicted
retentions .50095373 and .50214387 agree with the held records.
The replay checks all three probabilities to 10⁻¹². This is numerical
agreement of calculated probabilities. Finite counts require their
own uncertainty and branch check.

The original stars allow a fixed charge background at the centre,
even with all three ports used. Repeat each preparation with the
last edge adjusted so total outward flux equals the centre charge.
The first visit sees the same difference of prices because the
spectator contributes a common phase. Later visits leave the
first leaf alone. All twelve readings survive this control. Exterior
flux at the leaves remains supplied.

## Withhold the material signs on the work launches

Now D is positive and L lower. Both releases on each link are
independently certified to reverse the stocks at equal prices.
At the first field write the [six exterior holders](return_six.md)
report sums S = 2, 11, 20. The exterior identity gives W = k(S−11)/9.
On this family D–L starts at resonance, so B–K accounts for all W.
Its early d equals W on copies tested **before** field evolution.
Predict p = (g sin ω / ω)² and o = 1/2−p W/g. The withheld o readings
are .52356726, .50000000 and .47643274. Absolute errors below .01
separate these predictions. The outer raw B–K to D–L frequency ratio
1.00111127 becomes 1 after removing electric detuning. This tests
a common contact calibration per visit.

## 2a → 2b · Which entropy could balance an area change?

Mix the two outer launches without reporting the label. Let x be
the probability of positive work and o(x) the mixed odd frequency.
For the one-visit binary report,

    H′(x) = (o₊−o₋) log[(1−o(x))/o(x)],    W′(x) = 2k.

At x = 1/4 the slope is +.0022220744 nats, or +.029998 per unit
of mean work. It vanishes at 1/2 and reverses at 3/4. The sign is
exact since o₊ < 1/2 and o₋ = 1−o₊. A [stationary comparison](return_charge.md)
uses different stopping ages and its own entropy reference.

On matched copies P and Q instead compare the [signed pilot and its
even energy](../row_27/return_pilot.md). On two routes, three amplitudes,
three settings and both activation choices these differences are
independent of the work setting. Absolute backgrounds do change.
Every area and volume inferred solely from the calibrated differences
is therefore constant throughout this mixture. With these choices
at 1/4, the [fixed-area control](FirstCurvature.lean) gives
|H′ + ηA′| = H′ > 0 at fixed inferred volume for every η. Even an
error budget covering this residual cannot meet the strict margin
in `one_direction`.

This excludes pairing this binary entropy with area read solely from
these pilot differences. The full source including control work,
the physical regional entropy and an independently responsive
geometric reading are still needed to infer attraction and its
strength. The test leaves other reconstructions open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.contact_transfer` from the repository root.
