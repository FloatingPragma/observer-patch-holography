# A range check from three signed echo samples

**On the 34 marks of the five placements, the relative signs and sizes of two-port returns recover the blank range table.** The decoder uses only home writes 2, 3 and 4 and a triangular-grid calibration. It receives no route counts, port directions, positions or ordering of the two marks in a booking. A control outside this set fails the calibration.

[Field replay](mark_phase.py) · [Order bits and coordinates](mark_phase.json) · [Exact direct-transfer checks](test_mark_phase.py) · [First-return test](turned_clock.md)

## 2a · One clock at a time

Use the [induced patch and flux convention](mark_fields.md) of Level 202 r3000, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. These are stopped field follow-ups on registered names. The [five placements](../row_26/port_turns.md) were selected using the independent signed routes and local rank. The link rule was investigated on this set. This is a reconstruction check on those data.

For each of the 561 unordered pairs use the smaller name as home. Use slots 0 and 1 of the even holder at both ends. Send a signed unit flux impulse on each home slot on separate trials. The supplied persistent mirror adds both of its electric samples times their respective incidence rows to flux after each update, with one common random sign fixed during the trial. Read both home slots each continuing write. Weight by the product of the independent fair launch and mirror signs. A row of the recorded response matrix \(H_n\) is the resulting mean for one drive. One free step corresponds to one continuing write including waits. No mirror clock origin enters the comparison. All four updates are interior to the known patch.

Let z count writes. Write \(T(z)=zB+z^2C+\cdots\) for the two-way apparatus's **outward** transfer matrix, \(U(z)=O(z)\) for the mirror's self response and \(H(z)=\sum H_nz^n\). Linear launch subtraction removes any matched initial field. The mirror sign keeps only odd numbers of turns. Here H is symmetric on the unit controls. Reciprocity gives

\[
 H=T^\top(I-U^2)^{-1}T,\qquad
 \det H=(\det T)^2(1+O(z^2)).
\]

Keep a link when either the fourth or sixth coefficient of \(\det H\) is nonzero. They are
\(\det H_2\) and \(\det H_3+\mathrm{tr}(\mathrm{adj}(H_2)H_4)\).
Thus an invertible first transfer passes immediately. If B has rank one, the test asks whether C couples the input and output directions blind at the first write. A vanishing B always fails. Exact order is unchanged under independent invertible drive and read basis changes. A fixed invertible prompt mirror gain matrix M also preserves it, replacing the middle factor in receiver-by-drive order by \((I-(MU)^2)^{-1}M\). A delay or a lost direction can change the order.

There are 70 links with some first-write transfer. Four give order four, another 61 give order six. The rest fail. Exact rational B and C give minimum nonzero leading determinant coefficients \(1/45^2\) and \(1/405^2\) respectively. For unit controls the replay checks \(|H_{ij}|<2\) on each bin. Error e per entry moves either coefficient by at most \(24e+6e^2\) from the six products. A threshold \(3\,10^{-6}\) suffices at \(e\le10^{-7}\). These are resolution requirements. Changed gains require their own margin.

## 2b · Predict the paired squares

Interpret each connected component as distinct sites in a triangular lattice, with a kept link **if and only if** the two sites are at unit separation. This hypothesis is tested against the routes below. Fix a labelled triangle at (0,0), (1,0), (0,1), using squared norm \(a^2+ab+b^2\). Translation, rotation and reflection justify this choice. Place each new mark at every still admissible unit neighbour of one placed contact, testing all already assigned links and absences. Connectivity permits continuation until every site is assigned or the branch fails.

* The 16- and 18-mark components each have one solution up to these symmetries. Ignoring absences leaves seven solutions on the second component.
* Each booking contains one mark in each component. Take the mean of the two reconstructed squares with a common unit. All 28 squares repeat in all five orientations, including \(OX=3,\ OY=OZ=1,\ Y\text{ to }X+Y=3\) in squared units. The [first-count discrepancy](turned_clock.md) disappears. Independently, all 273 within-component squares equal half the squared signed route difference. No relative orientation or offset of the two components is identified.
* On the same registration, marks 1597149480 and 1597149690 give order six but route square **3**. This explicit failure precludes applying the unit-link rule to the full patch.

The triangular form, common unit and averaging are supplied. The active measurement checks a common **blank** within this set. Changing only the initial electric field on this fixed linear channel leaves every signed transfer unchanged, even before decoding. A source-sensitive ruler needs another response or a calibrated change of the transfer itself. No proper flight time, gravitational bearing change or area slope follows here.

Run from RER with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.mark_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mark_phase"
~~~
