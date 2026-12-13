# Does the weighed angular excitation add positive recoil work?

**It reduces the work measured by A.** A kick on every negative charge costs less on the selected angular line than on either reference. At unit phase the difference is **−0.37122 to −0.36875** from the zero exchange origin and **−0.22001 to −0.21715** from the last step. The sign holds for all five degenerate angular copies and their superpositions, including those reached by the [spin comparison](WEAK_MOMENT.md). The work in each individual chamber is positive.

[Preparation and work counters](weak_kick.py) · [Independent integer and detector tests](test_weak_kick.py) · [The two energy comparisons](WEAK_ZERO.md) · [Angular minimum](WEAK_ANGULAR.md)

## Read the same preparation at three stops

Use replicas at opening 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A 1553752664 uses ports 2, 8 and 0 in order with Z 1553752996, B 1553752667 and H 1553752688. Keep the [zero preparation, supporting charges, three signed services and both collar coins](WEAK_ZERO.md#four-observers). Z, B and H keep their reciprocal readings. The archive supplies the contacts. The phase plates, shutters, selections and simulated counts belong to the replica experiment.

Use a separate bank from the prepared blank for each stop and phase. A first has the uniform six D and six V word at zero exchange price. After the first two services select the slow singlet with one U and one L at price $(5-\sqrt5)/2$. This gives the reference for the last step. After the third service select the charged weak doublet on the lower angular line at $5-\sqrt{10}/2$. Park the exterior, faces, further services and all other evolution. The last service changes the external field cost by $5/4$. The phase plates leave each link unchanged, so this cost cancels within that bank.

For each accepted copy draw one of the twelve slow bearings $v_x$ uniformly. At every port $i$ let $n_i=1$ for L or D, zero for U or V. Apply
$$
 U_x(q)=\exp\left(iq\sum_i (v_x\cdot v_i)n_i\right).
$$
Independently choose one of the thirty internal edges uniformly. Score one for the odd result of exchanging the whole labels, zero for even. Thirty times its mean reads the expectation of $K=\sum_{ij}(I-S_{ij})/2$ in neutral exchange units. Keep all outcomes after the plate, including exits from the launch line. Average the two prices at opposite phases and subtract the unpushed price.

## Work read from counts

The middle column predicts the final setting from the unit phase measurement alone. The last column uses separate preparations. Each interval includes a simultaneous 99% counting allowance.

| A's preparation | Work at 1 | Prediction at 3 | Work at 3 |
|---|---:|---:|---:|
| Zero origin | 1.42627 to 1.42630 | 8.13881 to 8.13893 | 8.13885 to 8.13888 |
| Last-step reference | 1.27467 to 1.27509 | 7.27373 to 7.27609 | 7.27479 to 7.27521 |
| Charged line | 1.05507 to 1.05752 | 6.02063 to 6.03455 | 6.02601 to 6.02846 |
| Skip intermediate selection | 1.05117 to 1.06054 | 5.99839 to 6.05181 | 6.02294 to 6.03231 |
| Negative positions copied | −.00105 to .00140 | −.00594 to .00798 | −.00124 to .00121 |
| One service on the zero origin | 1.38659 to 1.38673 | 7.91242 to 7.91317 | 7.91272 to 7.91286 |
| One L on vacancies | .43576 to .43586 | 2.48662 to 2.48715 | 2.48683 to 2.48693 |

The two charged routes differ in angular preparation. Copying all twelve negative flags after selection removes the coherence between distinct charge assignments. This raises the unpushed reading to 9.47733 to 9.47856 and makes all plate work vanish. The [single service at H](WEAK_ZERO.md#clock-comparison-and-control) gives the same charge increment at zero exchange price and a different work reading. For a positive sensitivity control change the opening to all vacancies at A, one D at H backed by three colour thirds there, all links zero. Retain the L at A and its uniform projection, with joint probability $1/24$. A's vacant reading stays zero under the same plate. This control gives positive added work.

Seed 79044661258022 uses $2^{48}$ simulated attempts per bank at phases $0,1,-1,3,-3$. The recorded triples give rejections, even and odd. The accepted totals at zero phase are 578,628,312,930 for the last-step reference and 16,492,094,023 for the charged line. Conditional on $N$ accepted copies use the binary radius $\sqrt{\log(8192/.01)/(2N)}+10^{-9}$ with a numerical allowance. The union bound covers all 35 rates. Apply the same linear combinations to the errors with absolute coefficients. These intervals assume the specified preparations and settings.

## Why the sign holds on the entire minimum

Define the crossing operator and its mean by
$$
 T=\frac{1}{30}\sum_{ij}(n_i-n_j)^2 S_{ij},\qquad \eta=\langle T\rangle .
$$
On one edge the difference between the two exchanged words' plate phases is $q(v_x\cdot(v_i-v_j))(n_i-n_j)$. Opposite phases remove the sine term. For every edge four axes give zero projected difference, four give magnitude $1-1/\sqrt5$ and four give $2/\sqrt5$. Hence
$$
 W(q)=15\eta A(q),\qquad
 A(q)=\frac{2-\cos[q(1-1/\sqrt5)]-\cos(2q/\sqrt5)}{3}.
$$
The prediction multiplies the first measured work by $A(3)/A(1)$. The two frequencies have irrational ratio, so $A(q)>0$ for every real $q\ne0$. At zero the curvature is $10(1-1/\sqrt5)\eta$.

On a uniform word the exchange fixes every amplitude, so $\eta$ equals the probability of unlike negative flags. This gives $6/11$ at the zero origin, $35/66$ after one service with the uniform flag, and $1/6$ on the single L control. On the slow singlet the result is
$$
 \eta_R=(145+29/\sqrt5)/324.
$$
Indeed $T$ commutes with every proper rotation. On the single slow three-dimensional representation the compressed operator is scalar. Compute the trace on one edge and divide by three. Restrict the matrix $V$ of rows $e_L-e_U$ to words with unlike flags on that edge. Contract $V^TV$ with its columns exchanged on this edge against the slow projector $(I-J)(I+G/\sqrt5)/4$, where $J$ is the antipodal permutation and $G$ the adjacency. The normalization is $24\cdot252$ before dividing the trace by three.

On the angular minimum, rotation invariance makes the compression of $T$ an operator on the five copies times the identity on the four-dimensional factor. Its expectation in the copy reached by either charged route is $(2093/90+323/(30\sqrt{10}))/66$. It has the same copy eigenvectors as the [current matrix](WEAK_MOMENT.md). This last equality requires a calculation, since rotation invariance allows mixing.

| 44 times the current eigenvalue before the bearing gain | $a$ | $b$ in $\eta=a+b/\sqrt{10}$ |
|---:|---:|---:|
| −26 | 839/3080 | 1831/9240 |
| −11 | 167/840 | 181/840 |
| −5 | 1403/3696 | 239/1232 |
| 10 | 281/924 | 169/924 |
| 25 | 349/924 | 125/924 |

Here is the finite check. Use the five unnormalized lifts of unordered pairs in the [exact current test](test_weak_moment_exact.py). For the matrix element at sample pairs $l,r$, retain all inventory words with unlike negative flags on edge $xy$. Sum the outer products of their five coefficients at $l$ and at $(xy)r$. Permuting the other ten ports preserves this sum. The two memberships of $x,y$ in each sample and the size of the sample intersection give 26 cases. Contract the resulting pair matrices against $C$ and $(10I-2K_{\rm pair})C$ separately, where $C$ is thirty times the odd type-four projector on pairs. Divide each by $126\cdot60\cdot4$. This is the normalized angular trace for the two coefficients of the [lower line projector](WEAK_ORBITAL.md#how-to-isolate-the-lines), since all edges have the same trace. On each current eigenvector the two forms give exactly $a$ and $b$ times the copy Gram matrix in the same normalization. The tests verify these vector equalities in rational arithmetic and check the sampled probabilities independently.

Every row has $b>0$ and $a+b/3<4/9<145/324$. Thus every input on this minimum, including coherent mixtures with a retained reference, gives less work than both blanks at any nonzero setting. The inequality concerns the specified angular average and includes internal excitation. It rules out interpreting the work as an unchanged reference plus a positive kinetic increment of one free body. An interaction that changes the reference response can give the same reading. The plate coordinate has no independent calibration as a free momentum. These records therefore supply no cyclotron or rest mass.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_kick
python -B -W error -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_kick.py
~~~
