# What is the lightest line that passes the spin comparison in one chamber?

**The minimum internal price is $5-\sqrt{10}/2$ for the charge-current spin test across every inventory of one twelve-port chamber.** At B's sharp load, charge and weak weight exactly two doublet copies attain this price in the four-dimensional angular type. Their conditional spin fringes agree. A single charge probe distinguishes them by the probability of returning. The simulated delivery bounds the double-plus-lower weight below .63% within this pair of alternatives.

[Exact calculation and counters](weak_minimum.py) · [Independent split and join calculation](test_weak_minimum.py) · [B's delivery and clock](WEAK_RETURN.md) · [Comparison with five doubles](WEAK_EMISSION.md)

## Observable and domain

Use B 1553752667 on a replica of footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The price is the internal thirty-edge $K=\sum(I-S_{ij})/2$ in matched neutral exposures. Hold the exterior fixed and park repairs, other contacts and face evolution. Keep the electric phase calibration of the [charge-current probes](WEAK_MOMENT.md). The measured sector of one price must be invariant under all proper chamber rotations. The test requires repeated-direction success on **every** direction of the selected input space and the spin order law. A singular projected probe fails. We allow all seven stock labels, arbitrary amplitudes and passive quantum references. A reference contributes no independent rotation or probe action.

## Remove the inventory restriction

Write $C=\sum_{i<j}(I-S_{ij})$ over all 66 pairs. It commutes with every permutation. The [wheel and path bounds](WEAK_ANGULAR.md#bounding-large-all-pair-prices) apply to all words because they hold on distinct labels. Thus $C\le(233/20)K$. For any price below $800/233$, it suffices to study $C<40$.

Compute in the permutation algebra before applying it to any word. A central sum has one coefficient per cycle shape. Use all 77 partitions of twelve. In the row for a permutation $\sigma$, multiplication by $C$ takes 66 times the coefficient of $\sigma$ and subtracts those of $\sigma(ij)$ for all pairs. The identity column has a single one at twelve fixed points. The code checks an annihilating product of 45 distinct linear factors on that column. Multiplication by the identity recovers the element itself. Consequently this is an operator identity in every permutation representation. The independent computation joins two cycles of lengths $a,b$ in $ab$ ways or splits one cycle of length $a$ at each cyclic distance.

For $G_2,G_4$ sum the stabilizers of each unordered pair or four-set. At shape $\lambda$ the coefficient of $G_k$ is the coefficient of $x^k$ in $\prod_{j\in\lambda}(1+x^j)$, since an invariant subset is a union of cycles. For $G_3$ sum the pointwise stabilizers of three-set choices. The coefficient is $\binom{m_1}3$ with $m_1$ fixed points. If $B_r$ is the product of $C-sI$ over the other roots, the computation gives
$$
 B_r(18G_3+5G_4)=b_r B_r,\qquad B_{22}G_2=8870400B_{22}.
$$

| $r$ | 0 | 12 | 22 | 24 | 30 | 33 | 36 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $b_r$ | 3832012800 | 609638400 | 124185600 | 78382080 | 24883200 | 8981280 | 8709120 |

These are all the roots below 40. The range of a stabilizer sum consists of invariant vectors for that stabilizer. Translating one such vector gives an equivariant image of the corresponding position sample, by sending each coset to the translate. Thus ordered triples and unordered fours cover every low sector, and unordered pairs cover price 22 of $C$. This argument includes coherent combinations of different inventories.

The [exact rotation restrictions](WEAK_ANGULAR.md#exact-angular-comparison) on those samples force type four to cost at least $5-\sqrt{10}/2$. At equality it has $C=22$. Below that price the [two signed orbit calculations](WEAK_EMISSION.md#can-any-lower-line-retain-the-spin-reading) prevent the types $1,5$ from sharing a price with $3,3'$. On each side of that split, a component transforming as either vector chart has no block between unlike types. Within each type the vector is absent or spans one copy in the alternating matrices. A projected component therefore has a kernel, since each factor is an odd-dimensional skew matrix even when multiplied by an arbitrary matrix on copies. This proves the exclusion. The [returned doublet](WEAK_RETURN.md#which-line-and-which-spin-comparison) attains the bound.

## Equal readings and their deciding test

B starts with D and gains one unit of load and one negative charge. At total load three and charge $-6$ thirds, only D,L and U,L,L with vacancies elsewhere are possible. A colour leaves too little load to carry the negative total. Both have weak component $-1/2$. Require weak doublet, the measured four-dimensional rotation type and the minimum price. Every surviving column comes from the same unordered-pair line. Write $p$ for its pair amplitudes. Their row sums are zero.

For D,L at $i,j$ every pair pattern reduces to a multiple of $p_{ij}$ by the zero sums. The two orderings have the same amplitude. For U,L,L at $i,j,k$ the only independent patterns are $p_{ij}+p_{ik}$ and $p_{jk}$. Removing the symmetric weak quartet leaves $2p_{jk}-p_{ij}-p_{ik}$. In each case the displayed lift is nonzero and preserves the exchanges. This exhausts the two copies. Within a degenerate price the apparatus must accept the entire stated sector, without selecting a copy.

On D,L the negative flag is precisely pair membership. On U,L,L the normalized current has the [factor $9/11$](WEAK_RETURN.md#which-line-and-which-spin-comparison). A coherent edge comparison never changes inventories. For one slow chart probe the two return probabilities are therefore
$$
 p_{\mathrm{DL}}=g^2/60,\qquad
 p_{\mathrm{ULL}}=(9/11)^2p_{\mathrm{DL}},\qquad
 g=(10+7\sqrt2-2\sqrt5+7\sqrt{10})/60.
$$
The angular sign squares to identity on either copy. With D,L weight $w$ the probability is $(1-w)p_{\mathrm{ULL}}+wp_{\mathrm{DL}}$, even with coherence between copies or an entangled reference. Both copies rotate alike after normalization.

| Simulated preparation | Successful probe returns | Inferred D,L weight |
|---|---:|---:|
| Three singles | 150253692 | 0 to .00653 |
| Double and lower | 224459990 | .99358 to 1 |
| Equal weights | 187355570 | .49352 to .50656 |
| B after delivery | 168386643 | 0 to .00622 |

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_minimum`. Seed 79044661258057 gives $2^{35}$ selected inputs per supplied control. For B use $2^{60}$ attempts after preparing both blanks. Of these 38505445560 reach the resolved doublet after the [unfiltered release](WEAK_RETURN.md#a-double-travels-back). The phase and charge tests are separate banks. Apply the [binary bounds](weak_flight.py) before inverting the affine probability. Halving the exchange rate during the probe halves both return probabilities at the original duration since only the swap part survives the order difference. Even the larger changed rate falls outside the original interval of allowed probabilities.

This minimum concerns the stated internal generator and the full projected spin comparison. It leaves extended excitations, exchange statistics, independent family identification and the source contribution to a free rest energy unresolved.
