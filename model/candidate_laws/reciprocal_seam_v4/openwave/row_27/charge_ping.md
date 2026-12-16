# A signal hidden in the charge records

**One local comparison at holder 2 predicts a signal at 4 and three joint return rates.** Both stationary launches look identical in all unprobed charge snapshots. Their measured action differences and all four signals have opposite signs. The first arrival changes in strength. The subsequent return intervals and conditional probabilities are identical.

[Calculated frequencies](charge_ping.json) · [Simulation](charge_ping.py) · [All 128 joint words](test_charge_ping.py) · [Launch and registration](../rest_reference/reply_span.md)

## 2a · A binary sender and a delayed reply

Use entry 1235, holders 2,3,4 = 1370901768, 1370899716, 1370899719. Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07` provides the registration. These are simulated follow-ups. Supply one lower among two vacancies, the two stationary preparations in the link above, held exterior, matched continuing writes including waits, fresh copies and sharp charge questions preserving coherence within a miss. Repeat the registered contacts A=23, B=34. Retain the electric prices.

At release **on** asks whether 2 has the lower and discards the answer. **Off** waits without asking. Use on minus off throughout. On separate copies let L be the change in 2's hit rate at write 3, with no intervening questions. Measure p by a sharp launch from 2 and a hit at 3 after one write.

* On the joint copies 4 asks at writes 2,4,6,8. Holder 2 asks at 5,7,9. Match the records afterwards. The schedule needs no message during the trial.
* Record the first hit at 4 at write 2. If its first subsequent miss is at 4+2j, count a return when 2 sees the lower at 5+2j. Count **per original attempt**. The eight bins are initial absence, return and failure for each j=0,1,2, and no departure by eight.
* Reverse the roles on fresh copies starting just after one free A, counting from that new launch. The two sets of readings agree. No global time origin is used.

| Plus, field f | Local L | Hit at 4, write 2 | Return 5 | Return 7 | Return 9 |
|---:|---:|---:|---:|---:|---:|
| −1 | .03118008 | −.06236435 | −.01558899 | −.00779502 | −.00389777 |
| 0 | .03068369 | −.06140445 | −.01533258 | −.00767092 | −.00383778 |

Minus reverses every contrast. The far station has zero response at write 1. The outbound signal is a change of probability over trials. An individual hit need not have travelled from 2. After that hit there is just one lower, at 4. Every successful stay resets it there. The first miss then puts it at 3 and the next contact can return it to 2. No home hit is possible earlier on that branch. The forecasts from the local trials are

    far change D = −L/p,       return change at 5+2j = −p(1−p)^j L.

Both hop rates are between .4996 and .5. With absolute error ε ≤ .001 on each local rate and p, the propagated errors here are below 4.3ε and 1.2ε respectively, using |L| < .032 and |D| < .063. Allow another 2ε on each observed difference. These are resolution requirements.

## 2a · Independent action calibration and proof

Subtract the stationary uniform mixture's mean generator at A. Call the excess W in radians per unit exposure. A [repeat of A](../rest_reference/switch_action.md) as a terminal analyser on separate unprobed copies gives it from the probability T at 2 after AA. This extra detector comparison lies outside the alternating free run. Put

    g = π/4,     h = (2f+3)/72,    w² = g²+h²,    C = cos w,    s = sin(w)/w,
    v = C−i h s,     x = i g s,    k = exp(i(g+h)),    p = |x|².
    W = −(T−1/3)/(2h s²),        D = −W Re(x v³/k)/(g C).

The [contact calibration](../../SPEC.md#the-local-comparison) is supplied. W on plus is .18399112 at −1 and .16329045 at 0. Its error is below 45ε for error ε in T and exact gates. The launch measurement itself removes W from the incoming A price. The recorded source quantity is a relative exposure cost. Work of operating the detector and a calibration as gravitational mass are separate questions.

For any stationary launch with equal position rates, let z be its incoming 23 coherence and R its real part. Up to a scalar, A has block [[conj(v),x],[x,v]] and idle entry k. B is its reflection. The sweep BA has simple spectrum since an eigenvector zero at 2 must vanish successively at 3 and 4. A commuting preparation is a polynomial in BA. Reflection and conjugation by A both take BA to its transpose, hence both take the preparation to its transpose. In particular ρ₃₄=z and reversing one write later restores the launch in the new order.

Zero change at 2 on A gives z=Rv/C. Directly W=−2gR since the diagonal prices cancel. Applying A to the transposed preparation gives T−1/3=4ghs²R. After the on question the only surviving coherence is ρ₃₄=z. The columns 3,4 in row 4 of BA are xv and conj(v)k, so D=2 Re(xv²z/k). In row 2 of ABA they are x(conj(v)k+v²) and x²k. The term with conj(v)k contributes zero since x is imaginary and conj(v)z is real. This gives L=−pD. On a far hit the charge projection has rank one. **Every** subsequent fixed instrument on that guide, with fresh memory and blinded to the send setting, has the same conditional law. The chosen return multiplies D by (1−p)^j p².

## 2b · A clock comparison and a false echo

The far observer measures 2,4,6 writes between the initial hit and departure report. The sender measures 5,7,9 from launch to the corresponding home hit. For affine clocks with tick durations a at home and b far, assume that the two travel legs and fixed apparatus delays have the same total K across these three histories. Then

    a(5+2j) = K + b(2+2j).

The first two classes force b/a=1 and K=3a. The third checks this relation. Matched appointments are supplied. A class-dependent delay can absorb any change of rate. Even with equal rates the first miss reports the departure **after** one return contact. Dating it one tick earlier gives K=4a instead. No unique reciprocal distance follows without an endpoint convention and independent delay calibration. This is the distinction between record counts and an [identified duration rule](../../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean).

A double subtraction alone would give a false early echo. Toggle a second read-and-discard at 4 after write 1, before any response there. At home write 3 its change of L is **+.03118427** for plus at −1. Overlapping interventions can affect a later home rate without conveying a reply to a received signal. Resolving all three initial positions and forgetting the answer erases the source distinction. A stationary input with unequal populations violates the local forecast by over .01 in |L+pD|. The test constrains this charge relay. A light bearing, proper range and a universal change of lapse with source remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.charge_ping"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_charge_ping"
~~~
