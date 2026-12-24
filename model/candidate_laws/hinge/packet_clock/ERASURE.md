# Six readings across four missing homes

[Plan](ERASURE_PLAN.md) · [Reader](erasure.py) · [Records and addresses](erasure.json) · [Independent check](test_transport.py)

**On Level 6, six distant stations per missing home recover its launch count from one late sum each and shared early measurements outside the hole.** This works on arbitrary settled signs with the regular sixfold votes on the stated chart. No periodic preparation, comparison replica or second release enters a decision. A pair of releases with identical early exterior data shows exactly why the late reading matters.

This is classical error correction in the [Hinge](../README.md) settlement and free packet law. We recover one of three counts. The experiment neither encodes an unknown quantum state nor shows that a particle travelled. The final law remains open.

## 1 and 2a · What the stations get

Remove the records of 16383 and its three neighbours 16380, 16381 and 16382. Also remove every first word sent **from** any missing home. Give the reader the cyclic contacts through distance 73 from 16383. For each missing home use the six stations 36 links out along the six straight directions. For 16383 they are 15047, 14827, 13803, 12779, 14023 and 12999.

* On the surviving links the first delivered signs fix the relative frames. A first magnitude divided by three is the sender's count. The reader needs exterior counts only at the sites in the sum below.
* Each station reports just the sum of its 36th incoming triple modulo 81. Use its own ordinal. No earlier intervening record, absolute time, launch label or tree enters the reader.
* Convert that sum to the signed comparison frame, divide by three and remove the invertible factor $2^{35}$ modulo 27. Subtract the known contributions. What remains is the missing count up to a sign. Exactly one of 3, 4 and 5 fits.

| Preparation | Tree root | Recovered counts in order 16383, 16380, 16381, 16382 |
|---|---:|---|
| 14130190 | 0 | 3, 3, 3, 4 |
| 14130191 | 0 | 3, 3, 3, 3 |
| 14130191 | 40911 | 3, 3, 3, 3 |
| Two reversals | 40911 | 4, 4, 4, 3 |
| Three reversals and two frame changes | 40911 | 5, 5, 4, 3 |

All 120 station answers agree with the first magnitudes revealed after inference. The six answers per target form a repetition code conditional on the common exterior calibration. A strict majority survives two arbitrary erroneous decisions. All 73 possibilities with zero to two substitutions per group were checked. A three-against-three split is unresolved. A bad shared calibration can spoil more than one vote. The flat control on 14130191 produces 1,995 frame conflicts and no reading.

## Derive the six reports

Use the [regular frame](FIELD.md) before the final alternating change on doubled cells. Let q be the launch in this frame, including its unknown signs. Its absolute values are three plus the number of incident tree sides reversed. At most two of the three sides of a triangle can belong to a tree. Let $s_t$ be the raw sum divided by three. With signed incoming adjacency A,
$$
s_0=q,\qquad s_1=Aq,\qquad s_{t+1}=2As_t+9s_{t-1}.
$$
Induction gives, for $t\ge3$,
$$
s_t\equiv (2^{t-1}A^t+9t\,2^{t-3}A^{t-2})q\pmod{27}.
$$
Terms using two factors of nine vanish. At $t=36$ even the second term vanishes.

Write X and Y here for the **ordinary shifts by two** on the first and second axes. Put
$$
H=X+X^{-1}+Y+Y^{-1}-XY^{-1}-YX^{-1}.
$$
On either set of homes $(A^2+3I)^2=6I+H$. Thus $A^4$ and H commute and agree modulo three. Cubing commuting operators that agree modulo $3^r$, for $r\ge1$, gives agreement modulo $3^{r+1}$ by expansion. Cubing twice gives $A^{36}\equiv H^9$ modulo 27.

The signed coefficients of $H^9$ at the six extreme shifts are $\pm1$, each from nine identical moves. There are 253 nonzero coefficients modulo 27, including these six. For each chosen station, one extreme shift ends at the target. All 252 other entries are at least four contacts from that target and at least three from the centre. Their counts are readable on surviving links. Every coefficient is known without fitting. Carry the exterior signs along a tree around the hole and check every other surviving edge. The regular frame extends across the hole by the sixfold votes. The reader needs no sign in the interior since only one unknown contributes to each sum and its magnitude suffices.

The same argument gives a family of spacings. For $D=4\cdot3^j$ with $j\ge2$,
$$
A^D \equiv H(X^{3^{j-2}},Y^{3^{j-2}})^9\pmod{27}.
$$
Indeed, in arithmetic modulo three raising the commuting shift sum to a power of three raises the shifts individually. Lift the result twice by cubing. The spacing between distinct possible contributors is now at least $D/9$ contacts. To infer a missing count one still needs the entire regular dependence region, access to the other contributions and consistent frames. The [independent calculation](test_transport.py) iterates the original two-set sum recurrence for unit responses through 36 and 108 steps. Only the 36-step comparison above is a Level 6 measurement.

## The exact failure at lower resolution

Use the first signs of the settled 14130192 pilot. Reverse tree sides 16381–16383 and 16380–16374. In the other opening also reverse 16383–16380 and change frames at 16383 and 16380. Repair corrects the tree reversals. In the first frame the two affected launches change from 4 to $-5$, all others agree. The measurement of the first surviving links is identical. Every first packet from the difference is a multiple of 27 since the change is nine in magnitude and the equal-lane first step multiplies by three. The integer rule preserves that divisibility forever. The frame change is confined to the hole.

Consequently **even the entire exterior book modulo 27 cannot distinguish these two launches**. All 36 arrivals agree at that resolution. At arrival 36 the sums modulo 81 differ at exactly the twelve stations for the two changed homes. Reducing the divided sums modulo nine would retain both 4 and 5. This establishes the distinction for these nested resolutions. It gives no general optimum over other instruments.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.erasure
python -B -m pytest -q model/candidate_laws/hinge/packet_clock/test_transport.py
~~~

Both the individual and array implementations run on the full sphere and must agree on every word. SHA-256 covers the compact JSON array of flat raw integers for each triple number in order, followed by a newline each time. The pilot has its own hash. For the paired comparison the separate early hash covers the masked first triples as signed bytes in home and lane order. Late residues appear in ascending station order.
