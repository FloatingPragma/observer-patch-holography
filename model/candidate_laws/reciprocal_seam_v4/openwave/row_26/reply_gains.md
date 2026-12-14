# Can three holders calibrate a first reply without knowing their gains?

**Yes, if the gains factor by timed endpoint and the relative channel response is stable across a calibration pair.** Four contrasts on each of two preparations suffice. The [test](test_reply_gains.py) recovers all 171 two-contact contrasts from the [first-reply simulation](first_replies.json) after applying distinct synthetic gains. The local and calibration arms are calculated controls. The archive supplies the [five-holder wiring](shared_relays.md).

## 2a · Four comparisons on fresh copies

Use the path 291–290–481–483–480 on Level 4. Choose three consecutive holders i,j,k in the direction whose first contact is active at release age n. On the matched local records set I = (i,n), J = (j,n+1), K = (k,n+2). In each arm use the same uniform [twelve-ray protocol](../consensus/volume_response.py#L16-L22). Replace the sender by the sampled ray or the mixed blank. Test the ray at the receiver and retain every answer. Define contrast as 3/2 times the difference of match rates.

| Arm | Record | Ideal contrast |
|---|---|---:|
| IK | Send at I, read at K with no intermediate intervention | C |
| IJ | Send at I, read at J | 1/2 |
| JK | Leave the source undisturbed to J, send at J and read at K | 1/2 |
| JJ | Replace at J and test immediately, before the next visit | 1 |

The direct contrast is independent of the incoming receiver, by the one-contact effect I₃/2. The receipt tabulates direct arms at their first active opportunities. The test proves their reuse at any matched age by evaluating this operator. The two-contact effect is (I₉+3P_odd)/8 on the receiving pair with the scheduled remote turn accounted for. Use a separate calibration with all five stocks the same colour. This preserves the exterior and every visit leaves the unmarked colour word fixed. Hence C★ = 1/8.

Let a measured contrast F_ab equal its ideal value times g_a h_b D_ab. The sender and receiver factors can differ across counts and preparations. Require positive factors common to the corresponding arms within each preparation, including the local test, after averaging settings. The exact cancellation is

    T = F_IK F_JJ / (4 F_IJ F_JK) = C D_IK D_JJ / (D_IJ D_JK).
    C = T / (8 T★).

Only the displayed ratio of directed factors must agree between the experiment and calibration. No comparison of distant clock origins is needed. Correct each path and age before [pooling](reply_design.md). At relative error ≤ .0001 on each of the eight positive contrasts, the recovered contrast has relative error at most (1.0001/.9999)⁴ − 1. Since C ≤ 1/2, the pooled score Q = 13(8 mean(C)−1)/3 has absolute error below .014. This is a required precision, separate from simulation rounding.

**Controls.** Without JJ, the same IK,IJ,JK readings on a path can hide either C = 1/8 or 1/4. Halve g_I and double h_J when doubling C. A 10% attenuation specific to IK between preparations biases the estimate by 10%. Unrestricted gain drift or a new gain specific to the local measurement is outside the calibration. This comparison recovers a tag contrast. A proposed conversion from that contrast to proper area needs its own independent test.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_reply_gains"
~~~
