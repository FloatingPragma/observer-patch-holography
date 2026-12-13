# When can the issuer see neutral exchange in its own charge?

**Three visits suffice after the first contact with the lower, counting that contact.** On all 164,592 eligible triples at both supplied field settings, the issuer can distinguish the sharp release from an equal in-phase superposition of the two neutral orders. Its probability of reporting a lower differs by more than .0129399. The direction depends on the preparation.

[Twelve panels](neutral_order.json) · [Calculation](neutral_order.py) · [Independent intervals](test_neutral_order.py) · [Eligible issuers](eligible.md) · [Earlier staged detector](../../research/repair_geometry/SIGNALS.md#what-the-lower-detects)

## One local question

Use release 20261203-electric-seams-v1, Level 202 radius 13,952, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [primary records and assigned panels](../slice202/long_13952.md) fix the sharp launch and priority order. These are **simulated follow-ups on fresh copies**. Isolate H–A–B, keep the prescribed exterior fixed, park the faces and alternate the two visits in priority order. A counts continuing records from release. Use the strict write at A–H and supply the gate reference 0 or −1 at A–B. The archive gives no absolute starting field or later charge history.

Call the sharp input L. Keep the lower where it started and interchange the upper and vacancy to make R. Since both have zero charge, their exchange leaves every electric reading unchanged. Prepare the even and odd references (L ± R)/√2 on separate copies with calibrated relative phases. In each trial A asks only whether it holds the lower at the chosen count. All attempts enter the frequency.

| Panel suffixes | Issuers | Count | Sharp minus even at 0 | At −1 |
|---|---:|---:|---:|---:|
| 00, 01 | 20,758 | 3 | +.044290 | +.012940 |
| 02, 03 | 20,656 | 4 | +.044290 | +.046142 |
| 04, 05 | 30,909 | 3 | +.044290 | +.046142 |
| 06, 07 | 30,639 | 3 | +.049878 | +.048006 |
| 08, 09 | 30,692 | 3 | −.049878 | −.048006 |
| 10, 11 | 30,938 | 3 | −.044290 | −.046142 |

Count three covers 143,936/164,592 (87.450180%). The other 20,656/164,592 (12.549820%) start with the lower at H while A–B goes first. Both settings give the positive contrast on 102,962/164,592 (62.555896%) and the negative on 61,630/164,592 (37.444104%). Each issuer counts once. The JSON keys match `panel_00` through `panel_11`.

## Predict the earliest contrast

In path order the two neutral labels keep their order on a lower hop. A contact missing the lower turns the neutral pair, multiplying the even and odd components by 1 and −i respectively. Every charge question ignores their relative phase. Thus for **any** initial mixture or coherent combination with the lower at the specified site, each charge probability is

    P = (1−w) E + w O,     w = (P−E)/(O−E),

where E and O are the corresponding even and odd rates and w is the initial odd probability. This [order reduction](README.md#how-an-unloaded-reference-survives-the-extra-stock) holds through every free visit. A possible initial idle visit changes no weight. The next two visits reach each lower position by at most one route. Before their first recombination, even and odd give identical charge probabilities at all three holders. This minimum concerns sharp terminal charge populations on undisturbed copies. Coherent interference ports may answer earlier.

From the first visit touching the starting lower, call the visits X,Y,X. With x the A–H write minus three if the lower started at H and y the A–B reference, the electric prices at A,H,B are [x²+y², (x+3)²+y², x²+(y+3)²]/108. Let Dⱼ be the price at leaf j minus that at A. Calibrate each contact alone with the lower staged at A and the corresponding electric writes. Record the crossing rate pⱼ and odd exchange rate oⱼ including the write. The [two-site calibration](../slice202/calibrate.md) gives, on the short positive branch,

    r = (1/2−o)/p,    u = √(p(1+r²)),    g = asin(u)/√(1+r²),
    D = 2gr,    b = √(1−u²) + i r√p,    t = i√p.

With the common electric price at A removed, the active block on A and the leaf is exp(−i(g+D/2)) times [[b,t],[t,b*]]. The prediction also uses the registered neutral turn at g = π/4. The charged calibrations alone do not establish that same turn on neutral labels. For a start at A the two paths ending at A give the amplitude, up to a common phase,

    exp(−i(g+D_Y/2)) b_Y b_X² + z exp(−iD_X) t_X²,

where z = 1 or −i. The start at leaf X gives the opposite probability contrast by orthogonality of the first visit's two columns. Since a sharp order has equal weights, the predicted sharp minus even for the A start is

    √2 p_X(1−p_X) |b_Y| sin(D_X + 2 arg b_X + arg b_Y − D_Y/2).

The [interval test](test_neutral_order.py) verifies the sign of D_X for this contrast on the twelve panels, reversed for a leaf start. The calibration uses no terminal frequency. The two neutral references also support the direct ratio for w without a phase branch.

## An earlier comparison using a link

Stop **one count earlier**, just after Y, on separate copies. At the other leaf ask whether the lower is absent. If present, count a miss. Otherwise ask for an odd exchange on X, including the link write. The two tests commute. This requires coherent access to the exchange on the pair. At this stop the three sharp charge probabilities are still blind to w.

For amplitudes a at A and c at leaf X on the even preparation, the joint rate per attempt is |a−c|²/2. The odd preparation gives |a+i c|²/2 since the lower at X misses Y and the two neutral labels turn there. An initial idle visit supplies only a common phase within each branch. The [independent rotations and full exchange test](test_neutral_order.py) give an absolute rate difference **above .49470 on every panel**. Even gives the larger rate for a lower starting at A, odd for a lower starting at H. At panel 00, count two, these rates are .591946 and .095698. The sharp launch gives their midpoint .343822.

## Controls and resolution

Panel 00 at count three gives sharp .128803, even .084513, odd .173092. Panel 10 gives the same sharp rate and exchanges the even and odd rates. A matched calibration matters. Swapping L and R on a sharp input alone changes nothing in the charge detector. So does recording which of L and R was present and discarding the answer on any equal-magnitude superposition with w = 1/2. The charge data measure a weight and cannot reconstruct the whole neutral preparation.

As a check, launch (L + exp(iπ/3)R)/√2. The early ratio returns 1/4 and predicts A's charge probability at count five on every panel from the two count-five references. Assuming independent absolute errors at most ε = .0001 per frequency and repeatable preparations, the inferred w costs at most 2ε/(.0258798−2ε) < .0078. The count-five reference separation lies between .00534 and .107. Even allowing calibration and observation errors, the residual costs less than .00104. Replacing w by 1/2 changes the nominal prediction by more than .001335. These are resolution requirements. No sampling precision or rest mass was measured.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.neutral_order"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_neutral_order"
~~~
