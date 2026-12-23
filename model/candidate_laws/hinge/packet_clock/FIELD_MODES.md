# Exactly how many Hinge modes lie above the regular band?

[Field and clocks](FIELD.md) · [Plan](FIELD_PLAN.md) · [Reader and arithmetic](field_modes.py) · [Return records](field_modes.json) · [Independent cone check](test_field.py)

**On every midpoint refinement from Level 2 onward the literal Hinge mean field has exactly twelve positive frequencies above the regular band, counting multiplicity.** The count is zero on Level 0 and nine on Level 1. This sharpens the [numerical spectrum](../SPHERES.md) for positive votes around every corner. The flat rule has a different regular band. The final law remains open.

**2a · OPH-18.** Any nonzero combination in the exceptional mean sector must keep at least $2\varphi/35$, about 9.25 percent, of its squared profile on the sixty homes touching the original corners. Here $\varphi=(1+\sqrt5)/2$. The bound holds even if the combination changes with the appointment. A pulse entirely in this sector cannot move intact into a regular region and leave those homes silent. This does not exclude motion of other components, transfer between corners or a different particle observable. It concerns a mean profile, not the energy of a body.

## What the observers recover

Let A be the skew incoming sign matrix and $B=A^2+3I$. Write $L=-A^2$. The regular band ends at $L=6I$ in the [spatial calculation](FIELD.md). We count positive eigenvalues of $iA$ greater than $\sqrt6$ with multiplicity. Equivalently, count half the negative index of $Q=6I-L=3I+B$, since the nonzero eigenvalues of $iA$ occur in opposite pairs. A value $\lambda$ of L gives even-appointment cosine $1-2\lambda/9$. The choice of positive frequency uses the principal branch. The count does not assert twelve different frequencies or a mass scale.

For each home h, [compare two legal openings](PROPAGATION.md), the second with all three incident links reversed. The corner decisions agree. Align the changed book by negating the words received at h. Subtract the aligned sums from the baseline sums at the second and fourth arrivals. Since the contrast is proportional to a unit launch at h, the two response matrices in raw units are

$$
D=9I+2A^2=3I+2B,\qquad F=2D^2-81I .
$$

Indeed the normalized mean at even appointments follows the cosine recurrence. Each column has $D_{hh}=3$ because h has three neighbours. Multiply both contrasts by three divided by the second contrast at h itself. This cancels the unknown launch strength. No first signs or screen positions enter this reader. The controller supplies the source addresses, opening changes, common frame convention and correspondence of appointments across releases. Each unit launch is in the span of these measured contrasts.

**Finding the corners.** Compute $C=(F-12D+51I)/8=B^2-6I$. Use its nonzero entries as links and retain homes of degree twelve. This detector was chosen after exploring the signed matrix. On Levels 2 and 3 the retained graph consists of twelve complete groups of five. Each is exactly the set incident to one original corner. Changing the tree and opening on Level 2 preserves the result. The flat control gives no selected home.

| Level | Degree 6 | Degree 8 | Degree 12 | Recovered groups of five |
|---|---:|---:|---:|---:|
| 0 | 20 | 0 | 0 | 0 |
| 1 | 0 | 0 | 80 | 0 |
| 2 | 200 | 60 | 60 | 12 |
| 3 | 1160 | 60 | 60 | 12 |

These are measured finite comparisons. The proof for larger spheres uses the given refinement, without presuming the corner detector works at all sizes. As an independent check, the first signs of the baseline give exactly the recovered B.

## Why there are at most twelve positive frequencies above the band

Split Q into one real symmetric form per corner. A corner contributes one on each incident diagonal and the signed two-step product on every pair two steps apart around its ring. Each home touches three corners. Every nonreturning two-step path turns through exactly one corner. A return contributes $-1$ on the diagonal of $A^2$ per side. Thus the sum is Q.

On a sixfold ring the two-step graph consists of two triangles. Each triangle has sign product one by the vote. After local sign changes, each block is an all-ones matrix. On a fivefold ring the two-step graph is a five-cycle. Its product is the square of the vote, also one. In a positive frame the block is the identity plus the adjacency of this cycle. Its eigenvalues are $3,\varphi,\varphi,-1/\varphi,-1/\varphi$. Only the twelve original corners supply negative directions, two each. Restricting to the joint kernel of those 24 projections makes the entire form nonnegative. This proves the index bound.

## Twenty-four independent negative directions

For each five-cycle in two-step order and its positive frame take $v=(1,-1,1,-1,0)$ and the cyclic shift by one. Extend by zero. Write V for the 24 columns. At Level 3 and above put

$$
W=(4B^2-6B-9I)V .
$$

Each column reaches at most four contacts from its ring, and AW at most five. These five-contact regions are disjoint. To see this, one old side has $2^l$ unit edges at level l. Starting at an old vertex, inside its five incident old triangles the barycentric distance from that vertex changes by at most one per mesh edge. Leaving the star requires reaching the opposite boundary at distance $2^l$. Other old vertices are at least that far. The minimum vertex distance on a small triangle changes by at most one per two home contacts, since triangles two contacts apart share a vertex. Thus a home within five contacts of a ring has minimum distance at most three and all its vertices are within four. In particular any two rings are more than ten contacts apart, since ten contacts could only take the minimum from zero to five and it must reach at least seven. The five-contact calculation lies inside the same five ordinary triangular sectors at every such refinement.

Positive votes fix the signs in this disk up to home frames. The ratio of two signings has trivial product around each internal face, so extending one frame by a path is consistent. The following table gives the restriction of $B^j$ to the initial five homes, ordered around the two-step star. The three entries are the diagonal and the entries at distances one and two. The rest follow by symmetry.

| j | 0 apart | 1 apart | 2 apart |
|---|---:|---:|---:|
| 0 | 1 | 0 | 0 |
| 1 | 0 | 1 | 0 |
| 2 | 6 | −1 | 1 |
| 3 | −2 | 9 | −1 |
| 4 | 48 | −13 | 10 |
| 5 | −34 | 84 | −15 |

The [independent enumeration](test_field.py) glues five triangular grids by identifying successive rays. Orient opposite sides with opposite signs, then sweep the vertices outwards, flipping one outward link at each missed vote. Start at the five home indicators with signs making their star positive. For each column replace $x$ by $3x+A(Ax)$ five times and restrict at each order. A returning path of at most ten contacts cannot leave the five-contact region. The same table holds at grid radii six, seven and eight. The Level 3 response calculation checks the resulting blocks independently from deliveries.

Multiplying out using the table gives the following diagonal blocks of the Gram matrices. There are no cross terms, using $W^TQW=6W^TW-(AW)^T(AW)$.

$$
W^TW:\quad\begin{pmatrix}6236&-5011\\-5011&6236\end{pmatrix},\qquad
W^TQW:\quad\begin{pmatrix}-658&588\\588&-658\end{pmatrix}.
$$

The first is positive definite. In the sum and difference directions the ratios of the negative of the second form to the first are $70/1225=2/35$ and $1246/11247>2/35$. Hence Q has at least 24 eigenvalues at or below $-2/35$ by the variational principle.

**Level 2.** Supports can overlap. Use $W=(-27I+36B+12B^2-8B^3)V$ instead. For the full 24-column matrix the [exact check](field_modes.py) verifies all 24 leading principal minors of $-35W^TQW-2W^TW$ are positive. This gives the same bound. Any settled signing on this sphere gives a conjugate form by the face product argument. The finite proof is independent of the tree and opening.

**Levels 0 and 1.** The exact characteristic polynomial of Q on Level 0 is $x^8(x-5)^{12}$. At Level 1 it factors as

$$
(x-3)^2(x^3-7x^2+6x+3)^8(x^3-10x^2+24x+3)^{10}
(x^4-13x^3+54x^2-77x+31)^6 .
$$

Each cubic has exactly one negative root by substitution of $-x$ and the single sign change. The quartic has none. This gives 18 negative directions.

## How much of the profile must stay near a corner?

For Level 2 and above the two index bounds agree. For any vector x in this 24-dimensional negative subspace, let P collect its two negative components from each five-cycle. The corner decomposition and the uniform gap give

$$
-\varphi^{-1}\|Px\|^2\le x^*Qx\le -(2/35)\|x\|^2 .
$$

The sixty homes are disjoint across the twelve corners. Their squared norm is at least $\|Px\|^2$. Moreover P is injective on the sector, hence bijective onto the 24 components. Those components determine the whole exceptional profile if the signal is known to be in this sector. For arbitrary mixtures with lower modes a projection is required. The ratio applies to the exceptional part only. Assigning a separate mode to each corner or declaring the components independently evolving particles would require more evidence.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.field_modes
python -B -m pytest -q model/candidate_laws/hinge/packet_clock/test_field.py
~~~

There are 2,346 openings including controls. Each trial hashes the complete four-arrival baseline followed by the changed releases in increasing home order, using the [same encoding](PROPAGATION.md) of raw word arrays. The one-by-one and array executions agree on every word. Only the finite receipts and the stated algebra enter the bound. There is no conversion from packet frequency to physical energy.
