# Can separate groups agree on a hidden launch?

**Yes, up to four possibilities that give the same reading.** In Janus Crossing three groups of homes can each report exactly the same four possibilities after seven local words. They can then predict a different group's later readings. Two more local bits select the actual launch. The groups know that the opening is zero and that the difference is one of two patterns. They receive no launch, no label of the pattern used and no other group's records for that release.

This is a finite result about two controlled channels on the [Crossing repair](README.md). [Janus](../janus/README.md) is the reference candidate. The final law remains open. The controller places a comparison in the relative orientation of two requests. That design explains the signal. The experiment supplies no evidence of a particle persisting between sites or of an independent clock.

[Plan](PAIRED_PLAN.md) · [Reader](paired.py) · [Checks](test_paired.py) · [Original releases](field.json) · [New releases](paired.json)

## 2a · What one home reads

Use the zero opening on the 80-home chart. Write $A_t,B_t$ for the two masks of negative first-sign products and $D_t=A_t+B_t$. Throughout the calculation add bits modulo two. The launch gives $a=A_0$ and $d=D_0$. Either $d=C$ marks all 20 central children or $d=C+e_3$ omits home 3. Allow **every** $a$. A local word number counts entries from launch. It measures no elapsed time.

Give home $h$ only its two first signed directions $X^A=x^Aq^A$ and $X^B=x^Bq^B$ on each of three gateways. These are local combinations of the request and its answer. Use the same entry and gateway correspondence on both sides. Take the sign on each pair and multiply the three signs.

$$
(-1)^{c_{h,t}}=\prod_{k=1}^3\operatorname{sgn}(X^A_{h,t,k}\cdot X^B_{h,t,k}).
$$

A common frame rotation or common permutation preserves the product. The [single-channel test](FIELD.md) found no signal in either first direction alone. The comparison works because the three pairs of answer signs contribute $(-1)^{D_{t,h}}$ and the three pairs of request directions contribute the three outgoing marks. By the four-home parity rule their sum is the centre's own extra comparison. For $t=1,\ldots,10$ this gives

$$
c_{h,t}=D_{t,h}+
\sum_{\{j,k\}\subset N(h)}\sum_{r+s=t-1}
 (A_{r,j}D_{s,k}+A_{r,k}D_{s,j}).
$$

Here $N(h)$ consists of the three contacts and $r,s\ge0$. Substituting $B=A+D$ cancels the two terms in $A$ alone by exchanging $r,s$. The first word with a mark comes one position before that mark changes the products. The equality holds for every draw on these preparations.

**What else could the directions reveal?** Under the ideal independent draws, condition on the unoriented axes and the past. The first request orientations are fair. The marks fix the other three orientations relative to them. On each channel the three raw first signs are independent fair signs by antipodal symmetry of each fresh pole draw, including conditional on earlier signs. The controller sends them uniformly to the four triples with the required product. Thus the first signed triple has uniform orientations. Given it, the three relative signs are uniform on the four triples with parity $c$. Indeed the 16 allowed pairs of answer triples give each of those four triples four times. The known axes fix the conversion from relative signs to the second signed triple. The axes themselves carry no preparation information.

Iterate over words and homes. All the launch dependence of this particular pair of streams is in $c$. This distributional statement assumes fresh draws. The exact equality above also applies to the indexed runs. The reader never gets the seed, raw requests, separate signs, second signed directions or incoming copies.

## 2b · Why three groups suffice

At fixed $d$, the difference follows the free update. The extra comparison in the [product update](reader.py) is bilinear in $A,D$ by the same cancellation. Consequently $A$ depends linearly on $a$, and $c$ depends affinely on $a$. Calculate the offset at zero and the 80 columns by reversing one launch bit at a time and subtracting the offset.

Two changes preserve every comparison everywhere.

- Complement both masks. Every $A_t$ changes by the all-ones vector. Every disagreement is unchanged, and each neighbouring $D$ enters the extra term twice.
- Exchange the channels. This adds $d$ to $a$ and $D_t$ to $A_t$. The extra terms cancel in pairs.

Write $\mathbf1$ for the all-ones vector. The four choices $a,a+\mathbf1,a+d,a+\mathbf1+d$ are distinct. The rank can be at most 78. They are the only ties for each group at seven words.

Order the homes by $(19j+2)\bmod80$ for $j=0,\ldots,79$. Split after 27 and 54 homes. The chart and correspondence between words are supplied. We selected the groups by searching the calculated ranks before the new releases. Compute ranks over the binary field. Test separation by adjoining the difference of the two offsets to the combined columns. A rank increase of one proves that the two affine images are disjoint.

| Group | Words 1–6, ranks | Banks separate | Words 1–7, ranks | Banks separate | Extra homes |
| --- | --- | --- | --- | --- | --- |
| First | 78, 78 | No | 78, 78 | Yes | 59, 21 |
| Second | 78, 78 | Yes | 78, 78 | Yes | 35, 54 |
| Third | 77, 77 | Yes | 78, 78 | Yes | 7, 68 |

The [tests](test_paired.py) repeat the elimination on transposed matrices. Six words cannot suffice for all three proposed groups. The first group can confuse the banks and the third still has an extra ambiguity within each. No claim concerns the best possible group selection.

**A shortest fixed-length report on this domain.** There are $2\cdot2^{78}$ distinct answers. Send one bank bit and 78 launch bits after choosing the unique representative with bits 0 and 7 zero. These addresses have different $d$ in either bank. The report identifies the whole class, so all 79 bits are necessary in the worst case for a fixed-length binary report. This count excludes a rejection symbol and gives no protection against errors. For a known single sender only one member has weight one. More generally, at most nine senders are unambiguous because the smallest nonzero invisible change has weight 19.

**Removing both ambiguities.** Independently request the first product on word 1 at the two listed homes of each group. The first has $D_1=0$ and the second $D_1=1$, in either bank. Complementing reverses both answers. Exchanging reverses only the second. Either answer alone leaves two choices. The pair selects one, meeting the two-bit lower bound. These are extra measurements outside the signed-direction interface.

## Test on full settlements

Group one predicts group two, two predicts three, and three predicts one. Withhold all target records. Score words 8 through 10, including the transition from 7 to 8. Predict both $c$ and whether $D$ changes. Only the bank is needed for the latter. With the two extra measurements also predict the two individual products.

| Releases | Count | Correct group reports | Correct later comparisons | Correct change decisions | Changes seen | Correct individual products |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Earlier singles | 160 | 480 | 38,400 | 38,400 | 14,400 | 76,800 |
| Fresh blanks | 2 | 6 | 480 | 480 | 180 | 960 |
| Fresh multiple launches | 64 | 192 | 15,360 | 15,360 | 5,760 | 30,720 |

There were no misses on these tests. All 48 changes within the sixteen groups of four preserved all 800 comparisons despite fresh draws. Each allowed release gave three agreeing reports. Every one of the 678 reports became inconsistent when the second side's gateways were cycled alone. All twelve reports on four challenges with home 7 omitted were rejected. Other preparations could still imitate a permitted one. The groups read disjoint sets of homes on one settlement and share a deterministic controller. The table counts checks, with no assumption that they are independent samples.

Replay the [fixed bookings](PAIRED_PLAN.md) at the [same kernel pin](README.md#replay). The SHA-256 receipts cover authored pages and complete books by batch.

~~~sh
python -B -m model.candidate_laws.janus_crossing.locate
python -B -m model.candidate_laws.janus_crossing.paired
node model/candidate_laws/janus_crossing/collider.mjs "$LDC/docs/kernel"
~~~

The measured changes belong to the difference counter. Both that counter and the forecast follow from the prepared masks. A screen with classical communication explains every result above. Elapsed time, a spatial metric, gravity, a stable excitation and its mass remain open.
