# Two returns change order at one home

**Janus Scatter · 2a · Observer measurements.** Home 0 launches two signs together and records which of two contacts first returns a negative sign. Changing one opening on home 10 reverses that order. This rules out a common increasing change of clock readings applied to the same two return events. The [local operation](law.py) explains the reversal by changing the paths at home 16. The final law remains open.

[Prediction and selection](ORDER_PLAN.md) · [Reader](order.py) · [Full-book digests](order.json) · [Checks](test_order.py)

## What home 0 receives

Use the positive comparison hand on 80 homes. Give the second pulse of each opening a positive sign except for a chosen subset of three pages. Set the first signs to preserve the verdicts. The probe leaves home 0 on contact 0, the reference leaves home 0 on contact 1 and the background leaves home 10 on contact 1. Compare only the negative signs addressed to home 0 in incoming words, using the [three-sign product](CAPACITY.md). Exclude forwarded openings.

| Preparation | Contact 2 | Contact 0 |
| --- | --- | --- |
| Empty or background alone | None | None |
| Probe alone | 5, 10 | None |
| Probe and background | 11 | None |
| Reference alone or with background | None | 6, 12 |
| Probe and reference | 5, 10 | 6 |
| All three | 11 | 6, 12 |

Contact 1 receives no negative sign in these releases. These are local receipt indices. In the last two rows the first returns change from $5<6$ to $11>6$. With the fixed positive rotation the last two rows both give 5 and 10 on contact 2 and 6 and 12 on contact 0. No home needs an elapsed time or a match to another clock to report this order. The words identify contacts and signs. They do not identify a unique object passing through a meeting.

## A difference outside the encoded signs

Keep the reference present. For background choice $b$ and probe choice $p$ let $U_{bp}$ be the product of the three signs at receipt 10. Under the majority rotation, $(U_{00},U_{01},U_{10},U_{11})=(1,-1,1,1)$. Their product is negative. In any affine binary response the four signs multiply to positive one because each input contribution occurs twice. Here adding a probe has a different effect depending on the background. In the fixed rotation the four signs do multiply to positive one.

This makes a further prediction for home 0 at entry 11. Use the [three-direction score](SIGNAL.md) $D$ with $k=0$. It uses verdicts and requests, with no individual pulse signs. Write $F_{bp}$ for its expectation for each preparation. The conditional calculation gives
$$
F_{bp}=-\lambda U_{bp}(1-e_{bp})/3,\qquad
|e_{bp}|\le\rho^2,\quad \lambda=32/729,\quad \rho=(2+\sqrt5)/36.
$$
Hence
$$
F_{11}-F_{10}-F_{01}+F_{00}
\le -2\lambda(1-2\rho^2)/3 < -0.0284 .
$$
For the fixed rotation the leading terms cancel and the absolute value is at most $4\lambda\rho^2/3<0.00082$. This is an implication of the measured sign pattern and the finite reply rule under ideal draws. The released paths do not estimate the expectation.

## 2b · Where the records meet

Without the background the two negative arrivals first meet at home 4 at receipt 11. With the background home 16 records two negative contacts at receipts 3 and 9. Two negatives reverse the choice of rotation. The [full comparison](order.json) gives the meeting contacts separately for every subset. A local change of route explains the switched order. It provides no measurement of gravitational time dilation.

The [reader](order.py) checks all eight preparations in both rotations on all 60 oriented copies. All 960 settlements matched the [planned arrivals](ORDER_PLAN.md), and independent Python settlements gave the same complete books. The 60 copies are relabellings with separate draws. The sign predictions follow deterministically. They do not give 60 independent estimates of the probability of a physical effect.

With the [pinned kernel](README.md#replay) set, run from the repository root.

~~~sh
python -m model.candidate_laws.janus_scatter.order "$KERNEL"
python -m pytest -q model/candidate_laws/janus_scatter/test_order.py
~~~
