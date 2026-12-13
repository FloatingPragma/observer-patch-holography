# Does the positive exchange reading survive a charged sweep?

**On one contact a single field coefficient restores conservation. Two contacts suffice to defeat it.** On 12–16–0 the reading rises from 2 to 2.00508420 at unchanged electric price. On 2–5–21 two launches exclude every additive correction diagonal in the complete position and field reports.

[Registered law](../../SPEC.md#the-local-comparison) · [Calculation](detune.py) · [Probabilities](detune.json) · [Independent interval checks](test_detune.py)

## The comparison

Let A act first and B second. Each holder counts its continuing records from release, including waits. At counts 0 and 2 compare the mean of

    Q = (3/2) X_A + X_B + T_A† X_B T_A,      X_j = I − S_j.

Here S is the full exchange with its electric write. T_A is one registered A visit, paying both links. Use three independent copies per stop. Measure the odd sign on A, on B, and on B after one further A visit. Weight the three probabilities by 3, 2 and 2. The comparison assumes a calibrated exchange sign. The third reading requires one extra continuing record. No measurement interrupts a sweep.

With only 5–21 released, lower at 5 and colour at 21, the link reads −1 or 3. The one-link formula Q = 2X falls from 2 to 1.90573096 in one visit. Write F for the electric square sum divided by 108. The corrected reading Q + 2F/g equals twice the generator divided by g and stays at 2.02357851. This identity holds on every one-link sector.

## A sharp counterexample with two contacts

Use A = 12→16 and B = 16→0, priorities 6 and 25. Hold a balancing colour at 3. Prepare a lower at 0 and identical colours at 16 and 12. In order of lower position x = 12, y = 16, z = 0, the two outward readings are

    x (−3,−2)       y (1,−2)       z (1,2).

The first visit leaves z alone. The second gives (iy + z)/√2 up to common phase. Both occupied alternatives cost 5/108, exactly the initial field price. The extra A visit for the detector can access x. Removing the common field phase, its y stay amplitude is

    t = 1/27,     g = π/4,     w² = g² + t²,
    r = exp(−i(g+t)) [cos w + i t sin(w)/w].

The three weighted contributions at count two are 3/4, 1 and |ir−1|²/2. Subtracting the initial 2 gives 1/4 + |r|²/2 + Im r. The interval test encloses this between .00508419 and .00508420. No multiple of the field price at the comparison boundary can cancel the rise.

## Can a different diagonal field reading work?

On the [three-holder guide](SCREEN.md#two-spatial-scales-one-calendar) use A = 2→5 and B = 5→21, priorities 10 and 11. Hold a colour at 24. Supply outward readings (−1,0,0) at the three exterior ports in guide order. Write x,y,z for the lower at 2,5,21 with identical colours elsewhere on the guide. The two internal readings are (−2,−1), (2,−1), (2,3). Thus the first pair is resonant and z pays an extra 2/27 each visit.

Prepare two coherent copies with opposite relative signs,

    h = (x − iy)/√2,       v± = (h ± z)/√2.

At release h and z have disjoint support. A sends h entirely to x and leaves z at z. B leaves x at x and spreads z over y,z. Hence the two signs give **identical position and field probabilities** at each of counts 0, 1 and 2. Each sharp reading uses a fresh copy.

| Detector | Launch | Initial Q | After a sweep |
|---|---|---:|---:|
| Registered A visit | Sharp x | 2 | 1.89908036 |
| Registered A visit | Plus | 2 | 2.02651389 |
| Registered A visit | Minus | 2 | 2.08451624 |
| Undetuned detector | Plus | 2 | 1.97573445 |
| Undetuned detector | Minus | 2 | 2.09528454 |

The last two rows replace only the extra detector visit with (I+iS_A)/(1+i). This diagnostic omits the idle phase. The sweep always pays both links.

For U = T_B T_A the difference of the two changes is 2 Re⟨h|(U†QU − Q)|z⟩. The interval check puts it between −.058003 and −.058002 with the registered visit and between −.119551 and −.119550 with the undetuned detector. Adding any common diagonal reading contributes zero to this difference by disjoint support. This includes a separate function of each link or a joint function of all sharp reports at a stop. With absolute error ε per odd probability the four Q readings give error at most 28ε in the difference. A resolution of .001 would suffice for the registered comparison on exact preparations.

As a control, use the guide's zero profile with fixed exterior (−1,1,−1). All three positions pay 8/108. The replay checks conservation as a matrix identity to numerical precision. The obstruction concerns the displayed Q and additive diagonal corrections. A [phase comparison](RESPONSE.md) succeeds for a single moving marker. Additivity and a separately measured controller remain open.

## Replay

Prepared calculations on Level 1, release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From the research repository, omit `--mounted` to check deposited data only.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.detune --mounted
    .venv/bin/python -B -m pytest -p no:cacheprovider -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_detune.py
