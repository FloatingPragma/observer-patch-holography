# Can two neighbours weigh the exchange energy without a line assumption?

**Yes.** Two neighbours report whether the electric reading at their own mouth changed. Five settings recover the entire mean internal exchange energy for any preparation of V, U, L and D. The charged line gives **3.41860 to 3.41911 neutral exchange units above the blank**. The electrical estimate also recovers the price on a second copy, an interfering input and a preparation with charge positions copied. The apparatus does not use a spin or energy measurement as its terminal detector.

[Experiment](weak_electric.py) · [Lean identity](WeakElectric.lean) · [Full operator and counter tests](test_weak_electric.py) · [Charge coincidences with one setting](WEAK_COINCIDENCE.md)

## Two local changes

Use fresh replicas of footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Repeat the [three-service preparation](WEAK_ZERO.md) with its stops at A 1553752664. The peers Z 1553752996, B 1553752667 and H 1553752688 keep their reciprocal readings. At either of the first two contacts the successful preparation leaves A's outward flux at $-6$ electric thirds. The third contact only changes the link to H.

For this detector reserve one V and one D at each of Z and B apart from the preparation mouth. Each also holds nine colour thirds in balanced triples. The three extra thirds at Z compensate its reserve D. Give C 1553752665 one balanced triple and let it send three thirds to B through B port 3 and C port 0. Thus the initial divergences at Z, B and C are $6,3,3$. These fixed additions leave every preparation contrast unchanged. Park the faces, other services and unused links. The [opening check](weak_pair.py) fixes the contacts. Staging, calibrated exposures, coherent returns and repeated trials are supplied.

Choose one of A's thirty edges uniformly, in increasing port order $i,j$. After the pulse and mixing below, route the two slots to A ports 2 and 8 by internal transpositions. Z at port 1 and B at port 10 present their probes. Each records 1 if its flux changes and 0 otherwise. A can check both signs. The table gives the probabilities obtained by summing the [actual signed terms](../../../electric.py) for either mouth. All coins count.

| Probe | Operation | A's change on 1 | Chance of 1 |
|---|---|---:|---|
| S | Exchange with V | $+3$ | 1 on L,D |
| V | Strict comparison with D | $-3$ | 1/2 on V |
| D | Strict comparison with V | $+3$ | 1/2 on D |

All unlisted chances are zero. Different inputs to any one probe have disjoint terminal stock, flux and collar supports. This makes its effect diagonal even if only the one bit is retained.

## Interfering exchanged words

On the first slot use one of two calibrated phases.

* **Charge.** Exchange with the reserved V at Z, wait $2\pi/3$ [neutral exposures](WEAK_PAIR.md#preparation-and-clocks) on the squared link term and exchange back. The flux shifts to $-3$ on L or D. The price difference from $-6$ is $(9-36)/36=-3/4$. The relative phase is therefore $i$ on the negative labels. The return restores the link and the reserve. Keep no intermediate record.
* **Load.** Apply three negative [antipodal pulse pairs](../coherent_reference/README.md) to the first slot with no intervening record. They give $1,i,i,-1$ on V,U,L,D, including the determinant on D.

Then expose only that edge to exchange for $\pi/2$, giving $(I+iS_{ij})/\sqrt2$ up to a common phase. For each of these five banks count the stated outcome among all accepted source preparations. Multiply the frequency by the indicated signed weight and sum.

| Phase | Z probe | B probe | Outcome Z,B | Weight |
|---|---|---|---|---:|
| Charge | S | S | 01 | 1 |
| Load | V | S | 10 | 2 |
| Load | V | V | 11 | −4 |
| Load | S | D | 11 | 2 |
| Load | D | D | 11 | −4 |

Here is why this estimates the odd probability. For any two labels whose phase exponents differ by one, write $x,y$ for the amplitudes in increasing and decreasing order of exponent. At increasing order the output is proportional to $(x-y)/\sqrt2$. This identity also holds for vector amplitudes on any untouched reference.

The first bank scores precisely the increasing order for unlike charges. The next two together score V,U. The first of those two counts V with any uncharged second label and the subtraction removes V,V. The last two together score L,D by removing D,D from charged first labels paired with D. The two remaining same-charge pairs thus each have load difference one. Equal labels contribute zero. This partitions the six distinct unordered pairs and gives the effect $(I-S_{ij})/2$ on the entire sixteen-dimensional input. [Lean](WeakElectric.lean) checks its diagonal and complex off-diagonal entries with integer coefficients. The numerical test constructs every flag effect independently and verifies the sum and normalization.

Multiply by thirty for $K=\sum_{ij}(I-S_{ij})/2$. This inference makes no assumption about angular selection, internal coherence or spectator amplitudes. For the counter simulations on a fixed inventory the code traces the other ten positions. Only a word and its exchange can agree on all ten and have the same inventory. No such restriction is needed in the detector proof.

## What the two observers recover

| Preparation | Internal exchange units |
|---|---:|
| Zero origin | −.000003 to .000003 |
| Reference after two services | 1.38192 to 1.38201 |
| Charged line | 3.41861 to 3.41911 |
| Direct route without the intermediate singlet | 3.41788 to 3.41979 |
| Orthogonal copy supplied at the detector | 3.41885 to 3.41887 |
| Both lines interfering | 6.49984 to 6.50015 |
| Charge positions copied before the pulses | 9.47777 to 9.47828 |
| One service on the blank | −.000014 to .000014 |

Subtracting the second reading from the third gives **2.03660 to 2.03719** for the last addition. Both excesses agree with the independent [phase clock](WEAK_ZERO.md). The single coincidence setting gives $155/23$ on the interfering input and misses the mean $6.5$. The five settings separate the copied input from the original despite identical initial charge probabilities. The full word calculation keeps the coherences within each recorded charge pattern.

As controls, reverse both phases by using a charge dwell of $2\pi$ and positive antipodal pairs. This measures the symmetric component on distinct pairs and gives 18.29202 to 18.29253 with the same decoder. Halving the edge mixing gain at fixed mixing duration gives 5.63186 to 5.63236. Parking that mixing gives 10.90494 to 10.90545. These changed mixing controls retain the original routing, pulses, alphabet and terminal calibration. Their outputs show the dependence on the calibrated interference.

Use seed 79044661258026 with $2^{58}$ simulated starts per setting in 4,096 aggregate batches. Each bank keeps the source refusals and all four joint counts in order 00,01,10,11. Use the conditional Hoeffding radius $\sqrt{\log(8192/.01)/(2n)}+10^{-9}$ for $n$ accepted copies. The union bound covers all 55 scored frequencies at 99% simultaneous sampling coverage. Propagate by the absolute weights, the factor thirty and the two terms in each subtraction. These errors assume ideal calibration and include a numerical allowance.

The probes change stocks after sampling. Their own electrical work is separate from the inferred exchange price before probing. The meter gives zero on every fully symmetric input including a chamber filled with matter. An additive energy per unit of material load leaves these comparisons unchanged. Assigning a free electron rest mass requires a separate identification and energy reference.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_electric"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_electric.py
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/WeakElectric.lean
~~~
