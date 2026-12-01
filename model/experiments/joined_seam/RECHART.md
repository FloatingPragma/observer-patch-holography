# Two equal address tapes with different return records

On the seven-level joined source, two supplied bookings of the same chart half-turn return all twelve address labels and swap the ordered colour and weak return with probability one. Changing the lift of the second booking gives the identical address tape and returns the original order with probability one. Two sweeps of native stock-blind seam swaps also implement the half-turn address map and give ordered return. These comparisons distinguish the internal rechart response from address routing. [Joined seam source](README.md) · [Exact replay](rechart_control.py) · [Record tape](rechart_records.json)

## Address and frame book

Identify the canonical cell with the oriented golden-coordinate icosahedron. The exact binary-icosahedral construction gives 120 lifts and 60 proper address maps, with two lifts of every map. The calculation checks the canonical seam incidence and outward face order for every map. It also checks that Galois conjugating the coordinates and rotation produces the same port permutation on the second three-dimensional frame. [Exact quaternion and carrier construction](../../../code/defect_particle_classes/exact.py)

For lift $q$ prescribe the common five-level turn $\rho(q)=R(q)\oplus S(\bar q)$. Here $R$ is the real rotation, $S$ the Pauli spin lift and the bar denotes the substitution $\sqrt5\mapsto-\sqrt5$. Both parts have determinant one and preserve the joined write, with the weak determinant double fixed. The cross-product and quadratic generators transform through $R$ under the port map. Pauli conjugation through $S$ transforms the second-frame vector through $R(\bar q)$. This gives covariance of the declared Gram-indexed port generators. A lift and its negative induce the same adjoint action on that block algebra. Their relative sign between the two blocks is accessible with a retained reference.

For the Gram-indexed Hermitian port controls, choose the two headings $v_\pm=(1,\pm\varphi,0)$ and their antipodes. The simultaneous linear combination

$$
K=\tfrac12(H_{v_+}+H_{v_-}-H_{-v_+}-H_{-v_-})
  =(-i[e_x]_\times)\oplus(-\sigma_x/2)
$$

isolates a half-turn at exposure $\pi$. The replay checks this matrix exponential exactly. The six antipodal differences span the independent colour and weak axes, with determinant $-40\sqrt5$ in the deposited ordering. For any desired pair of rotation vectors, solve the real six-by-six system with columns $(v_p,\bar v_p)$ on one representative of each antipodal pair. Exponentiating the resulting simultaneous booking gives its colour rotation and weak lift. A relative sign change may be made with a $2\pi$ weak rotation. These implementer formulas require a shared booking that can apply the signed sum at once. Isolated pulse access gives a separate compilation problem.

## Two observers read the same chart and resolve opposite returns

Put one colour stock and one weak stock into the two ordered arms and split with the joined $\pi/2$ contact. The arms have the same total charge. Apply the frame word only to its active end and keep the other end as the reference. Hold the shared clock appointment and compare the two ordered outcomes after inverse contact. The replay synthesizes the $x$-axis half-turn from the two supplied quaternion controls and records every intermediate chart. The same lift twice acts as $\operatorname{diag}(I_3,-I_2)$. Negating only the last booked primitive in the second half-turn keeps every intermediate chart and changes the terminal operation to identity. The two programs have equal length and assume equal booking durations for the two signs of that primitive.

| Intervention | Ordered return | Ordered swap |
| --- | ---: | ---: |
| Same lift twice on the active end | 0 | 1 |
| Opposite lift in the second half-turn | 1 | 0 |
| Same lift twice on both ends | 1 | 0 |
| Two native seam-swap address sweeps | 1 | 0 |
| Same active lift twice after copying which sector is at the active end | 1/2 | 1/2 |

All four intermediate-sector and terminal-order outcomes in the last arm have weight $1/4$. The two-sector comparison exposes the relative central element even though the address chart is identity. Under a terminal instrument confined to one sector, the same element would act as a scalar on the enrolled stock.

## What a stock-blind overlap history supplies

On the one-load joined source at coupling 8, an isolated blank-collar $\pi$ dwell transfers the original payload by full seam swap and supplies no internal turn. The replay builds the half-turn address map from those native seam swaps and verifies every port's destination. Any such booked word acts on location by its composition of transpositions and on the carried code by identity. This holds with the untouched reference. If an accepted return realizes only these stock-blind bookings, its internal record law cannot supply the relative phase of the lifted half-turn. Thus requiring equal clocks and identical address tapes does not identify the internal lift. [Full stock transfer](README.md#write-and-transfer)

An all-open wait poses a separate address-transport obstruction. Its location propagator is a function of the cell Laplacian, so it commutes with every proper address rotation. Common matter turns also leave this address action unchanged. If their joint effect implemented a proper address permutation on all enrolled location inputs, that permutation would commute with every proper rotation. The faithful proper rotation group is $A_5$ with trivial centre, leaving only identity. This excludes a material implementation of a nontrivial proper rechart by all-open waits and common turns alone. An accepted overlap that translates labels through a physical record needs its own composition law.

The supplied lifts and simultaneous sums are comparison controls. The endogenous overlap premise needs the actual accepted histories that induce the proper rechartings, their same-source internal action and their composition records. The half-turn control gives a finite discriminator once a proposed closed-history realization is specified. [A1 and A2 response premises](../../../paper/tex_fragments/PREMISE_BASIS.tex)

From the RER root replay the chart tape and exact outcome weights.

    PYTHONPATH=code:. python3 -B -m model.experiments.joined_seam.rechart_control
