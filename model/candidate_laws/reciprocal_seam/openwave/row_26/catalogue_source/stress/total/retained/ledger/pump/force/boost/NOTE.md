# Can the measured energy transfers supply three conserved momenta?

**Four independent energy comparisons on the same spacetime cells would suffice. The existing rest comparison already tests a necessary consequence.** Three free releases force a change of energy-centroid velocity if the assigned face centres are distinct. One release is a ticket of the externally powered source. The other two use the same stock-restoring circuits. The result holds for every common division of the mixed field term between its seam and face.

This rules out interpreting this particular local quadratic ledger as the complete isolated relativistic energy on four distinct fixed face centres. A different location of the energy, momentum carried by supports, or additional measured flux through the boundary would change the test.

[Exact replay](read.py) · [Circuits, readings and certificate](readings.json) · [Independent four-site checks](test_boost.py) · [Lean identities](Boost.lean) · [Original delivery](../../NOTE.md) · [Force boundary](../NOTE.md) · [Regular-chart comparison](../../../../../../../../vacuum_release/retarded/cold/region/disk/held/stress/NOTE.md)

## What the observers compare

These are calculated follow-ups on release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Use the [power circuits](../../readings.json) around the first three stations of the [timed transfer](../../strain/range/NOTE.md). Call the faces 77348, 77458 and 77352 **L, R, M**, and the shared face 77339 **S**. The original two rims are L and R. The connections LM, RM, LS, RS, MS have multiplicities 1, 1, 5, 5, 4. S also meets the exterior.

Each receiver compares the energy of its face and half of every incident seam. Read three successive endpoints of **two undriven intervals** after the last booking. Use equal intervals on the paired c3 and c6 records. No scheduler time is used. On separate repetitions reverse every launch sign with probability one half and withhold the sign. Compare with the same undriven material labels, gradients and c5 blank. The readings below are differences of means. Use symmetric products, obtainable by comparing sums and differences of quadratures on fresh copies with a supplied analyser. A product of observed means would erase the signal.

### Check both accounts of the flow

Set $h=1/3$. Write $e$ for the electric reading on a seam with positive incidence at $i$, negative at $j$, and $B_i$ for the magnetic reading. A prime denotes the next endpoint. At mixed-term share $t=0$ count
$$
 w_i=\big(A_i B_i B'_i+\tfrac12\sum_{e\sim i}e^2\big)/36,
 \qquad B'_i=B_i-h(C^T E)_i/A_i .
$$
The prime in the price is a quadrature at the same endpoint evaluated by this formula. At $t=1$ give the magnetic square to its face and half of $e^2-he(B_i-B_j)$ to each end. Interpolate linearly at the same $0\le t\le1$ everywhere. The sum is the measured conserved field work $W$. Individual shares need not be positive.

A separate signed product gives the energy sent from $i$ to $j$ in one interval,
$$
 J_{ij}=\frac{h}{72}\big[(1-t)(B'_i+B'_j)(e+e')+
 t e(B_i+B_j+B'_i+B'_j)\big].
$$
Here $e'=e+h(B'_i-B'_j)$. Factoring the two updates gives $w'_i-w_i=-\sum_j J_{ij}$ with every seam counted once in that face sum. The [single-seam proof](Boost.lean) checks the identity with arbitrary endpoint readings. The replay checks the two accounts on every face. On these intervals the transfer across every exterior connection vanishes. The shared magnetic displacement stays zero through the final endpoint. On the next interval the extra pulses can reach it. No continued confinement of those pulses is assumed.

## Three releases and a prediction on a fourth

In each auxiliary launch book the indicated signed turn counts at L, R, M, advance once, book the second triple, then release. Every turn returns all stock labels. One further free advance after the last booking puts the magnetic displacement at zero. The next advance redistributes the work.

| Launch | First triple | Second triple | Booked exchanges | Work |
|---|---|---|---:|---:|
| A | −3, 3, 0 | 4, −4, 0 | 224 | 3 |
| B | −18, −18, 45 | 19, 19, −56 | 3,002 | 1071/2 |
| C | −36, 0, 45 | 43, −5, −56 | 3,606 | 1287/2 |
| D | 0, −36, 45 | −5, 43, −56 | 2,718 | 1287/2 |

Let $z$ be the negative first triple and let $H$ be the three-face matrix from the [independent short transmission](../../strain/range/NOTE.md), in the order L, R, M. Its diagonal is 6, its LM and RM entries are $-1$ in both directions, and LR is zero. The choices satisfy $5z_L+5z_R+4z_M=0$. Consequently the first advance does not change S. After the second triple $2z-Hz/9$ the seam reading is $Cz$ and the magnetic reading is $Hz/3$ on the three faces. This proves the zero magnetic reading at the next count. The two free advances require no exterior completion.

For each release write $d=w_2-2w_1+w_0$ as a four-vector of **unscaled** work differences. Since $z_C=z_B+6z_A$ and $z_D=z_B-6z_A$, the quadratic prices predict
$$
 d_D=2d_B+72d_A-d_C .
$$
All four components agree on direct replay, including the shared face, for the full interval of $t$. Alternatively use **P**, the existing $(57,-57)$ ticket with both signs after the exterior delivery. It starts with $x=-38,y=-114$ on the difference mode. The [independent full replay](read.py) gives
$$
 \frac{d_P}{722}=\frac{79-13t}{27(t+2)}\frac{d_A}{3}.
$$
Thus P, B and C predict D without preparing A. These are comparisons of a fixed law on separate preparations. No direct reading of spatial momentum enters.

## A necessary inertial test without choosing the positions

Represent each of the four assigned energy cells by a fixed location $r_i$ in one common inertial frame. Consider one coordinate at a time and put S at zero. In light units, symmetry of the complete stress would equate integrated energy current to momentum. In particular the energy dipole $D_n=\sum_i r_i w_{i,n}$ of an isolated source would satisfy
$$
 D_{n+1}-D_n=\sum_{ij}(r_j-r_i)J_{ij,n}=h\overline P_n .
$$
The middle sum uses each oriented seam once. The first equality follows from the measured balance. The second tests the physical identification, including the locations of the work. $\overline P_n$ is the momentum averaged over the interval. Conservation without an external impulse would give equal momenta on the two intervals. The dipole must therefore have zero second difference. This test is unchanged by a common conversion of length or duration, or even a separate overall energy multiplier on each release.

Multiply the unknown column $(r_L,r_R,r_M)^T$ by the rows $d/W$ restricted to L, R, M for A, B, C. The resulting numbers are the three centroid second differences. The matrix has determinant
$$
 \frac{34(t+2)(2t+3)(578t+907)}{19702683}>0 .
$$
Thus all three vanish only at coincident locations. [collapse](Boost.lean) checks the elimination after clearing denominators. By bounding each absolute row sum of the adjugate by 16 times the determinant coefficient by coefficient, the replay gives a finite margin. Replacing A by P costs at most $27/22$ in the inverse norm. In any dimension let $R$ be the greatest distance of L, R or M from S. Project along a farthest offset. **For at least one of P, B, C, the magnitude of the energy centroid's second difference exceeds $R/20$ whenever $R>0$.** Momentum, support and placement corrections together must cover that discrepancy on this interpretation. A bound $e$ on each inferred centroid contributes at most $4e$ to the second difference. For example, errors below $R/100$ would still leave more than $R/100$ to explain on one release. This is a sensitivity calculation without a surveyed value of $R$. Three scalar tests are minimal for this linear elimination with three independent offsets.

On the original powered mixture, the three weighted ticket differences sum to zero on every face. The single stationary mixture therefore passes a test that its separate releases can fail. Even on just the first ticket the projected relation $3(r_L+r_R)=r_M$ is necessary with S at zero. This relation does not by itself force coincidence.

## Which measured premises would give G3?

A symmetric conserved stress has a second implication. In an unbounded flat frame with compact support let $I=\int |r|^2 T^{00}$ and $V=\int r_i T^{0i}$, summing spatial components. Integration by parts gives $\dot I=2V$ and $\dot V=\int\sum_i T^{ii}$. The second difference of $I$ divided by $2h^2$ is the triangular time average of integrated pressure. The [staggered identity](Boost.lean) gives the same result for exact interval moment balances. On the stationary mixture it vanishes for **any** fixed allocation above. Inferring physical pressure requires those balances for the complete source. The dipole test shows why simply naming the measured rest current as momentum can miss an impulse.

There is a finite way to test the missing conservation law with energy readings alone. On the **same oriented spacetime cells** record the energy and the energy crossing each side, projected on four calibrated time axes. Use rest and one independent boost in each spatial direction. The observations concern the same events, with changed energy standards. Moving observers summing on their own different simultaneity surfaces need the [separate cut transformation](../../../../../../../../tagged_mass_response/boost_weighing/README.md).

For a boost of factor $g$ with signed $s=\sinh\eta\ne0$, the measured energy and outward transfer would be $x=g a-s p$, $k=g j-s f$. Here $a,j$ are their rest counterparts and $p,f$ the desired momentum and impulse. Independently read the next energies $y,b$ in those frames. Then
$$
 s(\Delta p+f)=g(b-a+j)-(y-x+k).
$$
If the rest and boosted energy residuals are at most $e_0$ and $e_1$ in absolute value, then $|\Delta p+f|\le (g e_0+e_1)/|s|$. The [finite projection identity](Boost.lean) gives this test without measuring a dilation. Three independent boosted axes determine the three components. Additional opposite axes test the projection law. The [control](test_boost.py) changes one projected energy while keeping exact rest balance and recovers the missing impulse.

The measured rest currents and the separate [clock readings](../../strain/hands/NOTE.md) provide no such moving energy standards. Changing a timestamp or a detector axis alone would reuse the rest observations. The conclusion here concerns fixed locations of the stated **local quadratic** work in a proposed isolated system. At one confined frequency the [additive clock](../../clock/NOTE.md) rescales the total by a known factor. Other releases can excite other frequencies, so the local formula is not a demonstrated partition of that different generator. Establishing the physical supported stress, proper geometry and its gravitational coupling remains open.

Run from RER with the archive mounted for the full check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.force.boost
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -m "$m.read" --full --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Boost.lean")
~~~
