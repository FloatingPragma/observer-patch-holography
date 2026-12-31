# Which readings survive a change of appointment?

**Nine messages, each recovered on every complete report.** Two ways of setting initial doors on level-indexed repair v0.1 give the same reading from later payments. Among 30,294 opportunities the required matches exist 8,940 times. This is memory on a prepared apparatus. Its nine values count neither species nor units of electric charge. The final law remains open.

The [intermediate receipts](INTAKE.md) raised a question about the choice of phase. Could a different payment balance provide an independent clock? On these two paths all additive phases of the form below repeat together after 15,408 appointments. Quotienting out that advance leaves exactly nine possible values. The [test plan](MEMORY_PLAN.md) specifies how to write and recover them.

## 1 · What other additive phases could have told us

Here is a limit on the clock search. It concerns a class of **additive payment balances**. Give a spendable unit at each site a fixed value in turns modulo one, give a unit in transit the value at its destination and allow a periodic correction depending on the ready door at each site. Require balance for every possible individual internal payment, with exterior issues costing zero modulo one. A whole payout at a chosen exit meets the last condition. This class includes all the [fractional cut charges](CUT.md). It excludes counters that remember other history, change their weights, or respond to the order of previous encounters in some further way.

Let \(A\) be the internal adjacency of the two devices together and \(B=3I-A\). If the site values are \(x\), issuing from \(u\) to \(v\) must advance the door correction by \(x_u-x_v\), with exterior value zero. Three advances return to the same door. Thus **every** such phase has \(Bx\) integral. Conversely this condition gives a periodic correction by adding those differences from door zero. The only other freedom is an additive reference.

This gives a direct test of a proposed free clock. At each internal payment the change is zero by hypothesis. Between any two reported boundaries its entire fractional advance is the sum of the measured incoming exterior weights, including transfers crossing the boundary. Removing that sum leaves an exact constant. This conclusion needs no estimate of the length or precision of the books. An additional observable with a varying residual would fall outside this class.

The matrix is invertible. Its quadratic form is the sum of squared differences on internal edges and one square at the site for each external door. Both components reach the exterior. Up to a constant every phase therefore comes from integer combinations of the columns of \(B^{-1}\). If \(z\) is the vector of spendable units, transfers to their destinations and accumulated door corrections expressed in unit vectors, all the observations together reduce to

\[
      P=B^{-1}z\pmod1 .
\]

An issue contributes \(e_u-e_v\) to the door part of \(z\), with \(e_v=0\) at the exterior. A complete turn of one door register adds a column of \(B\) to that correction and can be dropped. This is why the reader can use the last door alone for the door part.

### Exactly nine classes after forgetting appointment count

The possible fractional vectors in this calculation constitute \(B^{-1}\mathbb Z^{12}/\mathbb Z^{12}\). Multiplication by \(B\) identifies this group with integer vectors modulo the columns of \(B\). Its size is the volume \(|\det B|\) of a fundamental cell. This is an algebraic space of reports. We do not assume every vector occurs in a settlement.

* The left determinant is 144. The consecutive path determinants are 1, 3, 8, 21, 55 and 144, starting with the empty path.
* Eliminate 514 and 516 on the right. Each contributes a factor three and changes its spine neighbour's diagonal to \(8/3\). The path determinants are then 1, 3, 8, \(55/3\), 47 and 107, so the right determinant is 963.

On one fully supplied appointment, the change in \(P\) between matched cuts is the vector

\[
             d=-B^{-1}(e_{273}+e_{275})\pmod1 .
\]

Indeed the working exterior contacts supply \(B\mathbf1-e_{273}-e_{275}\). The two missing inputs are at collection. This proves the change \(Nd\) over any separation of \(N\) appointments between complete reports, including gaps in availability. In spine order the positive columns at 273 and 275 on their respective arms are

\[
 \frac{(55,21,8,3,1)}{144},\qquad
 \frac{(123,48,21,8,3,7,1)}{321},
\]

with 514 and 516 last on the right. The order of \(d\) is \(\operatorname{lcm}(144,321)=15408\). Even observing **all** these balances, or an arbitrary function of their current joint value, cannot extend the appointment period beyond what the [two first-site readings](CUT.md) attain. This says nothing about extra information from missing reports, absolute ticket counts or other book entries.

Identify two fractional vectors if they differ by an integer multiple of \(d\). There are \(144\cdot963/15408=9\) classes. The coordinate

\[
            J=9(48P_{567}-107P_{516})\pmod9
\]

is unchanged since \(48/144=107/321\). To see it takes integer values and distinguishes all classes, use the following weights \(w\) in order of the sites above.

| Arm | Sites | Weights modulo nine |
| --- | --- | --- |
| Left | 273, 520, 609, 560, 567 | 3, 0, 6, 0, 3 |
| Right | 275, 524, 537, 542, 541, 514, 516 | 6, 0, 3, 8, 3, 1, 1 |

Direct substitution gives \(w=9B^{-1}(48e_{567}-107e_{516})\bmod9\). Thus \(J=w^\mathsf{T}z\bmod9\). A unit vector at 516 changes it by one, so it is onto. Its nine values label the nine classes exactly. This is an upper bound on information invariant under arbitrary appointment shifts **within this class of readings**.

## 2a · Writing the message

Changing the initial hand from zero to \(h\) adds the first \(h\) door advances to the starting correction. The effect on \(J\) persists at each complete report. To compare two different openings, count exterior payments from the opening to the selected cut. The depth of each site and its lane fix the number of input opportunities up to that cut. The initial lane offset is the same across the preparations. All exterior working contacts pay throughout the window. Thus the exterior contributions at equal call numbers agree, and changing the call number adds only a multiple of \(d\) to \(P\).

The three doors at 273 all have destination weight zero. At 516 the first two lead outside. Starting at hands \(a,b\) therefore adds \(3a+b\). At 514 the first two advances are \(-2,1\), giving the correction \(b-3[b>0]\). At 520 and 524 a first advance contributes three each modulo nine. The [second encoding](MEMORY_PLAN.md) consequently writes the same value by changing different sites.

## 2b · Reading the message

Each observer keeps its own book. Match the issues to receipts using the [two trees](CUT.md) from 520 and 524 to 527. Give the reader only the contacts, last doors and outward payments after matching. Compare the full fractional calculation against a second sum using integer weights, with each door correction computed from the unused suffix of the three doors instead of the issued prefix. Both give the same answer on every complete report.

[Complete Level 3 openings](memory_settle.py) · [Reader](memory.py) · [Preserved books](memory.json.gz) SHA-256 `479a8baac2768145fa2c92f2ea72948d197c1547961659d5429785802c17010d`

Use placement one, seed 61081, 51,000 units and the supplied reserves from the [two-path opening](BRANCHES.md). There are 17 distinct preparations per priority because the zero opening is shared. The two traversals of each opening agree in complete settlement fingerprint. At both priorities compare calls 100 through 990 inclusive. The first matched report of the ordinary zero opening gives origin 2. Use this same origin for both priorities and both encodings. The origin is a calibration.

| Openings | Complete | Missing | Wrong on complete reports |
| --- | ---: | ---: | ---: |
| 17 ordinary | 4,470 | 10,677 | 0 |
| 17 opposite | 4,470 | 10,677 | 0 |

All openings give between 257 and 276 complete reports each. Even when the plan called for the same message through different hands, the fraction of available reports could change. These counts include the calibration reading and repeated reports from the same preparation. A complete report requires cooperation across both devices. A missing report gives no answer by this rule.

**Test the transfers.** Deleting the in-transit contributions changes all 8,940 raw readings. A constant offset would also do that. In a follow-up check give the reduced reader its own zero from the first report, 4. It makes 2,472 errors. Even a lookup chosen after seeing all the answers gets only 6,468 right when it may use just that reduced residue. To obtain the ceiling, for each residue count the most frequent true message and add the nine counts.

**Scope.** The proof classifies the fractional balances under the specified supply. The runs show that all nine classes can actually be prepared and distinguished during the observation window. Nothing here establishes a freely evolving clock, survival after the supply ends, motion of this memory through a reconstructed space or a gauge action on it.

The [outside instruments](OUTSIDE.md) recover the same message from ordinary receipts, with no internal books.

Run `python -IB memory_settle.py` to reproduce the archive and `python -IBS memory.py` for the readings and controls.
