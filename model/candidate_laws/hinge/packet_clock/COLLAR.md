# When one more report reveals a shared fact

[Plan and follow-up](COLLAR_PLAN.md) · [Reader](collar.py) · [Records](collar.json) · [Six-way recovery](ERASURE.md) · [Three-cell balance](../BALANCE.md)

**Three Hinge homes at different ranges sort eight releases into the same two groups using only their own incoming triples.** They can agree which releases belong together. The names of the groups can be interchanged. One of these homes also realizes the three error rates of a finite OPH record model in successive prefixes of its full record.

These results concern the free packets on one settled Level 6 preparation family. [Hinge](../README.md) is a candidate. The final law remains open. The source bit, the instruments and the inference about gravity are separate questions.

## 2a · Keep the amount of repair fixed

The controller uses the first deliveries of a pilot with seed 14130193 and root 40911. Number the six homes around that corner in order, starting at 16383 and continuing through 16380, 16374, 16375, 16373 and 16381. The six sides between successive homes are in the repair tree. Reverse sides with a one in the list
$$
(x,y,1-x,1-y,z,1-z).
$$
Use all eight settings once. The repair always reverses exactly three sides. The launch counts at the six homes, starting with index zero, are
$$
q=(4+x-z,\,3+x+y,\,4+y-x,\,5-x-y,\,4+z-y,\,4).
$$
The neighbours read these counts by first magnitudes. The first three counts determine the settings. In particular $2x=q_1-q_2+1$, $y=q_1-3-x$ and $z=4+x-q_0$. Let the shared bit be the parity of $x+y+z$.

Outside the ring every other count is three. The first words on surviving links agree in all eight releases. The complete first sign tables agree too. The total count is fixed. The normalized strength $\sum_i q_i^2$ is 737324 on six releases and 737326 on two, checked independently on arrival 36. Complementing the settings exchanges the parities and takes each ring count to eight minus itself. Its sum of squares is unchanged since the ring total is 24. Hence both parities have the same strength distribution.

## 2b · Ask one, two or three stations

Withhold the entire ring. On each of six rays use the [exterior comparison](ERASURE.md), extending the chart to radius 75. Each of the 36 stations supplies just its own 36th sum modulo 81. Early calibration uses only surviving links. Different ring sites cannot occur in the same sum of launch contributions since distinct contributors are at least four contacts apart. All 288 count readings agree with the reserved reports. For each station the residue itself and the count it recovers give exactly the same partition of the eight settings. This last check matters. A decoder might otherwise have discarded relevant evidence.

For each ray retain the first one, two or three station residues in ring order. For example, on one ray these are 15047, 15044 and 15088. Group identical reports before revealing their shared bits.

| Stations retained | Classes of indistinguishable releases | Fraction p that determines parity | Least bit error |
|---|---|---:|---:|
| One | Two pairs and one quartet, all balanced | 0 | 1/2 |
| Two | Six singles and a balanced pair | 3/4 | 1/8 |
| Three | Eight singles | 1 | 0 |

All six rays give the table. With two reports the tie is between 010 and 101. Their first two counts are both 4. Every tied class contains equal numbers of both parities. Guessing on that class costs half its mass even with randomization. Read the bit on every pure class and write an erasure on every tied class. The result has weight $p/2$ on each correctly carried bit and $(1-p)/2$ on each erased bit. No random deletion was applied.

This realizes the joint weights and the least error $(1-p)/2$ in [SparseRecordDefectWitness](../../../../Lean/ObserverPatchHolography/EinsteinBranch/SparseRecordDefectWitness.lean) for these measurements under the uniform panel. Here p is calculated from measured equalities. Uniform panel weights and the chosen aperture are supplied. It would take a separate argument to identify this error with the recovery defect of a physical region.

## Does the effect survive keeping the whole book?

This follow-up uses full integer triples. The errors above do depend on the instrument. For example, through arrival 36 the whole book at 12779 distinguishes all eight settings. At 15047 a whole book still gives chance performance on the bit. The [partitions](collar.json) retain the changes of each first station's complete record.

At 12779 alone, the error is 1/2 through arrival 34, 1/8 through 35 and zero at 36. At 35 the tied settings are 011 and 100. This is the same error curve with a different ambiguous pair. No precision was dropped in computing those classes.

After inspecting the distant stations we reserved two shorter ranges and tested a reader that receives **no station number, settings, first signs, initial position in the sequence or reference release**. Give each home its eight books in a different order with corresponding triples aligned locally. The small panel is supplied. This is a joint classification of that panel, not prediction on an arbitrary ninth preparation.

| Home | Contacts from 16383 | First varying triple | First complete decision |
|---|---:|---:|---:|
| 16363 | 4 | 2 | 4 |
| 15527 | 12 | 10 | 12 |
| 12779 | 36 | 34 | 36 |

Use the first varying triple, the next whole triple and the next sum modulo nine. In each column one value occurs four times and two values occur twice. Two releases contain no common value. Give them opposite labels. Each remaining release has exactly one uncommon value. Give it the opposite label to the release sharing that value among the first two. Each home recovers the parity partition up to a global exchange. To compare decisions the controller restores the correspondence between releases. One matched example suffices to agree on a convention. Cyclically permuting the lanes and multiplying by 2 or by $-5$ preserves the result. A gain of three destroys the last column and the reader abstains.

### Why the three columns suffice

On the negative first axis at distance $D=4\cdot3^j$, the six distances from the ring in order are
$$
(D,D+1,D,D-1,D-2,D-1).
$$
Use the regular chart throughout the dependence region. Through the first change only $q_4$ can contribute a difference, along a unique shortest path. One triple later only $q_3$ and the constant $q_5$ have the right parity and distance. The coefficient from $q_3$ is nonzero on the lane that takes the final negative second-axis step. The path taking that step last is unique since every other negative step must use the first axis. Thus even a cancellation in the sum cannot hide that contribution in the full triple.

For the third column the [shift identity](ERASURE.md#derive-the-six-reports) reduced modulo three gives $A^D=H(X^{3^j},Y^{3^j})$ in that arithmetic. Of the ring sites only home zero contributes at this station. Its three possible counts have different residues modulo three and its coefficient is a unit. The raw sum modulo nine retains them. The columns therefore distinguish respectively $z-y,1-x-y,x-z$ with unknown value names. The two settings without a zero among those differences are 001 and 110. Substitution gives precisely the opposite-label rule above. This argument uses the repeated common background and the reserved choice of axis.

## 2a · A signed comparison at fixed mean and covariance

Give the settings weights $(1+s\chi)/8$, where $\chi$ is 1 for even parity and $-1$ for odd. Averages of any function of just two of the three bits x, y, z stay fixed. All signed packet words are affine in the settings since the counts are affine and the settled signs agree. Every first and second moment of every signed packet history is therefore independent of s. Every individual station residue also has a fixed distribution.

Freeze the reference at $s=1/2$, three copies of each even setting to one of each odd one. For each aperture take $K=-\ln P_{\rm ref}(\text{report})$. On a balanced class the probability is constant. On the pure classes the change from the reference to uniform gives
$$
\langle K\rangle_0-\langle K\rangle_{1/2}=\frac p4\ln3.
$$
The changes for the three apertures are zero, $3\ln3/16$ and $\ln3/4$. The reverse tilt $s=-1/2$ doubles them. The replay verifies the exponential of sixteen times each change using rational arithmetic. The tangent of the measured entropy at reference equals the tangent of this fixed score by normalization. A finite entropy difference also includes the relative entropy term in the [balance identity](../BALANCE.md).

This gives a signed regional comparison that a fixed quadratic packet source cannot reproduce on this family. It also shows a limit of the inference. Add the same disjoint repair on a spare tree side to each opening. It changes the launch by the same two unit increments and leaves the settled signs unchanged. Linearity makes the change in every raw probe word independent of the three settings. This is an implication for differences between releases. It supplies no source-dependent focusing of that probe. The physical ruler, stress normalization, radial weight and fixed-volume comparison needed for gravity remain open.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.collar
python -B -m pytest -q model/candidate_laws/hinge/packet_clock/test_transport.py
~~~

The [hash convention](ERASURE.md#replay) applies. The signs hash covers the signs of the complete first arrivals as signed bytes. The eight records are in binary order from 000 to 111. Prefix classes use the corresponding indices 0 to 7. Both implementations run the full sphere. No detector value is substituted into the evolution.
