# From nine local questions to the singlet prediction

**Two groups of three holders can reconstruct the ideal singlet probabilities for every pair of calibrated binary spin directions on a specified branch.** The experiment uses three local settings on each side. Recording the first exchange order leaves the separate hit rates and the branch frequency unchanged but destroys two components of the joint response.

[Counts and predictions](wing_records.json) · [Exchange replay](wing_records.py) · [Generator checks](test_wing_records.py) · [Decoder proof](WingRecords.lean) · [Delft data](delft_transfer.md) · [One wing and the field](current_rank.md)

## 1 → 2a · Preparation and apparatus

Use the six [registered holders](../row_26/offset_inputs.json) of entries 1235, 1544 and 21352 in Level 202 r13952, seed 2026120202, shot 0, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. On 1235 they are 1370901816, 1370901768, 1370899716, 1370899719, 1370899718 and 1370899724 in order. The receipt lists the other two registrations. Use fresh copies of the supplied sharp preparation 004044 at zero field. These are simulated follow-ups on the registered paths.

Follow the controlled six-holder release. Each holder counts four continuing writes including waits. Turn 34, turn 23 and 45 together twice, then turn 34. In the control, register seat 3's label after the first turn and pool the subsequent outcomes without selection. The local gate on 0 and 4 is (1−i)I/2+(1+i)Swap/2. Both labels are electrically neutral. The dyadic calculation checks against the [full generator](../../dynamics.py) on all three paths.

No further contacts cross 34. The left three holders count 0, 1 or 2 marks with frequencies ¼, ½, ¼. Keep every attempt. The central branch has one mark at left and one vacancy at right, with seat 1 empty and seat 6 filled before analysis. This support check is made on separate undisturbed copies. Each side can recover the branch from its own final count, which is unchanged by every subsequent setting. Thus the conditional comparison uses a setting-independent event.

Label the three slots **spare, first, second**. Read them in order 1,2,3 at left tracking the mark, and 6,5,4 at right tracking the vacancy. To express both logical labels in the same orientation exchange 4 and 5 by two local turns at right. Both orientations are recorded. Pad the other side with waits. An undecoded vacancy label reverses the Y and Z axes at right.

## 2a · Local inference

Each side uses one of three settings and asks whether its tracked object occupies the first slot. After the four source writes, count six analyzer writes. These include the two orientation turns, up to two measurement turns and waiting on the remaining appointments. On the selected two-slot support the effects are

| Setting | Contact order after orientation | Hit effect |
|---|---|---|
| z | wait | (I+Z)/2 |
| y | first with second | (I−Y)/2 |
| m | spare with first, then first with second | 3I/8−Z/8−X/4−Y/4 |

X,Y,Z are Pauli matrices in the first, second basis. The effects follow by multiplying the stated gates. The ninth setting pair completes the joint table. Include the marginal hit frequencies and normalization to form R in the order I,z,y,m. The result on the conditional branch is

    R = [ 1    1/2   1/2    3/8  ]
        [ 1/2   0    1/4    1/4  ]
        [ 1/2  1/4    0     1/16 ]
        [ 3/8  1/4   1/16    0   ].

For each side recover X=I−z+2y−4m, Y=I−2y and Z=2z−I. Applying this linear map D on both sides gives T=DRDᵀ=diag(1,−1,−1,−1). In the order-marked control, T=diag(1,0,0,−1). Omitting the orientation contacts instead gives diag(1,−1,1,1) on the coherent release.

[Lean](WingRecords.lean) checks inversion, the binary law and a maximum error of 64ε per recovered entry for absolute conditional table errors ε and exact instrument calibration. The coefficients and signs are fixed by the local turns. For ideal two-outcome spin detectors with unit directions u,v and signs a,b in {−1,+1}, the conditional probability is

    P(a,b | u,v,flag) = (1−ab u·v)/4.

This is equality of an entire family of predicted joint probabilities under the stated detector correspondence. The inference uses the same preparation across settings and the calibrated two-slot support. It does not implement every spin detector by a single contact.

## Held comparison and physical scope

Test additional settings on the original vacancy orientation. Let 1 mean the local outer link and 2 the inner link. At left wait or apply 2. At right apply 121121 and ask about the first slot, or 111212 and ask about the second. Pad to six writes. Predict the four pairs of signs by applying those **local** effects to T with the right orientation restored. The full generator reproduces all 16 conditional probabilities within 3 × 10⁻¹⁴. These settings were known before tomography. They check the inference on a different instrument.

The CHSH sum of the first three correlations minus the last is 21/8 on the selected branch. Assign both signs +1 on the other branches and it is **37/16 on all attempts**. The order mark reduces those scores to 11/8 and 27/16. The [Delft comparison](delft_transfer.md) uses different detectors. Space-like separation in the reconstructed geometry, independently generated settings and identity of the experimental herald are additional physical questions.

The [same detector on a long path](screen_return.md) can reconstruct the ordered field comparison. Extending the three holders by propagation is material. The [rank bound](current_rank.md) explains what one isolated group cannot see.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.wing_records"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_wing_records" "$p.test_delft_transfer"
~~~
