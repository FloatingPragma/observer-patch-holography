# Does a phase shift here measure a change of clock rate?

**A neutral signal first reaches holder 950 after two counts on both source placements. Its phase differs by a quarter of π.** One more visit to the donor and a second passage give two opposite phase changes at the same stop, distinguished by where the observers find the colour. A single phase delay of the signal cannot explain these readings. A material encounter under the registered contacts predicts them.

[Joint frequencies](neighbour_phase.json) · [Replay](neighbour_phase.py) · [Independent calculation](test_neighbour_phase.py) · [Source comparison](../row_26/screening.md) · [Law](../../SPEC.md)

## Signal and reference

Add 1553752000 to each address. Use footprint 79044661257994, blocks 1485 and 1486 of Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [ballots](../../../reciprocal_seam/openwave/row_26/catalogue_source/transfer/support/static/release/ballots.json) supply the neighbours and strict order. The signals are simulated follow-ups.

Keep the low and high placements of the two screened centres. The tested colour starts at 919 on low and at 917 on high. Release a junction of three contacts in decreasing ballot order, repeated in this order.

| Visit | Contact | Initial outward field, low and high |
|---|---|---|
| 1 | 917 to 925 | 0, 0 |
| 2 | 917 to 950 | 0, 0 |
| 3 | 919 to 917 | 0, −1 |

Keep the exterior fixed within each run and all other exchanges and faces parked. Include every electric wait and write. The exterior sums on 917, 919, 925 and 950 are 0, 1, 0, 0 on both preparations. Each holder counts continuing records including waits from a matched release. Alignments and the preparation are supplied.

Move the neutral upper originally on 664 into a coherent choice of emission at 925 or parking at 951. This preserves charge, inventory and the launch electric comparison. Preparing the split arm and maintaining its phase without leaking the choice are extra apparatus. The charge comparison of OW-26 is unchanged **at launch**. Its isolated-pair work identity does not apply to this larger guide.

Even at launch the probe matters for the **active** price. Write χ = 1/108 and g = π/4. On the three enrolled links the high minus low electric term is χ. On emission the first exchange sees distinct labels in either placement, so the odd rate is 1/2 on both. On parking it sees two vacancies on low and distinct labels on high. This adds g to the high minus low price. In the equal split the alternatives have orthogonal records at 951 and the first generator leaves 951 alone, giving an initial contrast χ + g/2. These are angular units per count on the live guide, omitting parked exterior terms.

* On fresh sharp emission trials record the frequency A of the upper reaching 950. On separate parked trials record the frequency B that 950 is vacant.
* Launch an equal sum of emission and parking with relative amplitude z on parking. At the stop, the neighbours 950 and 951 ask whether their pair is the even combination of upper-vacant and vacant-upper. Call its frequency M(z). Exclude every other answer by scoring zero. This compares identical electric writes because the upper and vacancy are both neutral.
* At the same stop record the location k of the colour on the other three holders. For each joint frequency keep the denominator of **all attempts** for that setting. The location comparison commutes with the pair detector. There is no observation in flight.

For amplitudes a,b from emission and parking with the same k, the six columns of the receipt give Aₖ = |a|², Bₖ = |b|² and Mₖ(z) = |a + zb|²/4 at z = 1, −1, i, −i. Thus the observers read

    Zₖ = Mₖ(1) − Mₖ(−1) + i [Mₖ(i) − Mₖ(−i)] = a conjugate(b).

Sum over k for A, B and Z. The angle of Z is relative to the parked arm. The strength of the phase test depends on the size of Z. An unread mark of the arm kills Z without changing either sharp frequency.

## Prediction from the two one-contact calibrations

No path sends an upper to 950 at count zero or one. On low the first two contacts are neutral transfers. In the registered quarter turn the hop amplitude is t = (1+i)/2. The [neutral calibration](../row_26/screening.md#calibration-and-limits) fixes its magnitude on the supplied short branch. Its phase uses the sign convention of the generator. At count two A = 1/4, B = 1 and Z = t² = i/2.

On high, the colour on 917 must move to 925 at the first contact to let the upper through. The first charged [one-contact probability](../row_26/screening.json) p ≈ .499996271665 applies here because the changed square goes from 0 to 1 and the other cuts only wait. Its amplitude is the same for an upper and a vacancy on 925. In this branch the second contact passes the upper with amplitude t or leaves two vacancies. The common electric phase cancels. In the remaining parked branch the colour must stay at 917 twice for 950 to be vacant. Thus

    A = p/2,     B = p + (1−p)²,     Z = pt.

The phase difference is exactly −π/4, independent of the electric coefficient whenever p is nonzero. This contrast precedes the first donor visit.

Could one complex transfer amplitude, with arbitrary attenuation and phase, account for the received signal relative to parking? Such a description requires proportional vectors a and b over the remaining records. On low this holds even if each of the first two empty contacts has its own duration. On high

    AB − |Z|² = p(1−p)²/2 > .0625.

Even the best scalar predictor leaves squared residual A − |Z|²/B above .083 with the tolerance below. Restricting high to the k = 925 answer alone makes the determinant vanish. That restriction discards a measurable part of the parked arm.

## After the live donor contact

| Matched count | A low | A high | Phase high minus low, radians |
|---|---:|---:|---:|
| 2 | .250000 | .249998 | −.785398 |
| 5 | .593751 | .595586 | −.210305 |
| 8 | .408195 | .406187 | +.746630 |

At count five allow **each** k its own low response and its own real gain rₖ. A common phase change δ at that stop would give Z_high,k = rₖ exp(iδ) Z_low,k. Form Wₖ = Z_high,k conjugate(Z_low,k). The observers find

    W₉₁₇ = .01160208 − .01941117 i
    W₉₁₉ = .01562523 + .02343785 i
    Im[W₉₁₉ conjugate(W₉₁₇)] = .00057523.

A common phase gives zero even allowing negative gains or a common reference drift. Holding the donor exchange off but paying its electric waits gives zero. Turning off the electric term in a separate changed-law control still gives over .00057. The exchange of stock is enough to create this effect. These settings were explored before choosing the comparison.

## Resolution and scope

The independent check evolves the 16 joint positions of the colour and upper, including the parked reference. It checks every recorded probability against the separate-arm simulation within 10⁻¹². Assume absolute error 10⁻⁵ per raw joint frequency including calibration. Then each Zₖ has error below .00003 and each Wₖ below .000061 by the unit bound on the contrasts. Both reported |W| are below .03, giving under .000004 error on the last imaginary part. The determinant from the three location sums has error below .000241 and B below .750031 on high at count two. With |Z| above .35 in the table the phase differences have error below .00052 radians. These are precision requirements on simulated predictions.

The exclusions concern a single surviving mode with a common phase at a specified count. A broadband time translation, different paths or frequencies, other unresolved modes and a simultaneous metric response can evade them. This test neither calibrates the upper as light nor derives a proper clock ratio, a propagation speed or a bent bearing from the source. OW-27 requires those comparisons on one measured geometry.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$p.neighbour_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_neighbour_phase"
~~~
