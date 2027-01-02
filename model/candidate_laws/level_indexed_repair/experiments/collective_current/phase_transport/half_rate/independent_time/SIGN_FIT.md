# What the six pairs determine

**2a · Finite implication for [U's sign test](SIGN_TEST.md).** A three-level quantum description works if the inputs are the six pair labels and the only output is U's two answers. In that description the sign change is forced up to a choice of basis. Giving the observer access to the separate openings changes the problem.

## A fit that can be checked with integers

Undo U's complements to label the outputs by the retained bits $i=xy$ in order $00,01,10,11$. For the pair of openings with labels $i,j$, use the unit vector $v_{ij}$ and four measurement effects $E_i$ given by

$$
s_i=((-1)^x,(-1)^y,(-1)^{x+y}),\quad
v_{ij}=(s_i-s_j)/\sqrt8,\quad E_i=s_i s_i^\dagger/4.
$$

The effects sum to the identity. The squared amplitudes give half to each endpoint and zero to the other two. In order of application use

| Commands | Action on $(a,b,c)$ | Action on labels |
|---|---|---|
| GG | $(a,b,c)$ | identity |
| TJ | $(a,-b,-c)$ | $(x,1-y)$ |
| GT | $(-c,a,-b)$ | $(1-(x\ \mathrm{XOR}\ y),x)$ |

Each action permutes the $s_i$. Thus the same test predicts every joint distribution in the [replay](sign_test.py). The 54 and 1 pair changes from $(1,1,0)/\sqrt2$ to $(1,-1,0)/\sqrt2$. The coordinate populations stay fixed in this representation. U actually measures the two marginal answers and their joint distribution. No coordinate projection or random Born draw was supplied to the simulator.

## When is the description rigid?

Assume only a qutrit passes from preparation to continuation, each continuation is a fixed trace-preserving quantum channel and the four-effect final measurement is common. No memory or shared seed can bypass this system. Require the **supports** of just GGGG, GGTJ and GGGT for all six pairs. Each designated endpoint has positive probability and the other two have zero. These are exact requirements on a finite table.

1. Pull the final effects back through GG. Each pair of effects has a common kernel because the complementary input avoids both. A rank-two effect would force every other effect into its support, contradicting completeness. All four effects are therefore rank one. The same argument applies to the final measurement. In dimension two the kernel condition would force all effects into one line.
2. Embed the three-dimensional input isometrically in four coordinates by using the four rank-one measurement rows. Its image is $n^\perp$ for a unit normal with $n_i\ge0$ after rephasing. A zero component would force every other component to vanish because every pair occurs with both endpoints present. Each input is supported on a single ray
   $u_{ij}=e_i/n_i-e_j/n_j$.
   Write $m$ and $w_{ij}$ for the final counterparts.
3. For each continuation with permutation $\pi$, every Kraus operator must take $u_{ij}$ into the line of $w_{\pi i,\pi j}$, since positive terms cannot cancel outside the prescribed support. For a given operator the scalar is the same on every edge. Indeed $u_{ij}+u_{jk}=u_{ik}$ and the two corresponding output edges are independent. Triangles connect all edges. The rays span, so all Kraus operators are proportional. Trace preservation makes this a unitary channel.
4. Hence $n_i^{-2}+n_j^{-2}$ equals a common multiple of $m_{\pi i}^{-2}+m_{\pi j}^{-2}$ for all pairs. Add two such equations and subtract the third on any triangle. Normalization then gives $n_i=m_{\pi i}$. GG identifies the normals. TJ and GT act transitively together. Thus every component is $1/2$.

In the orthonormal basis given by the three columns of the matrix with rows $s_i/2$, the result is exactly the sign and rotation above, relative to GG and up to global phases. Equal odds are **necessary in this channel model**. The experiment used equal weights by design. It supplies no proof that repairs choose these weights. Small leakage would require a new stability argument.

## How much classical memory suffices?

A fixed classical three-symbol channel with no side information misses at least one balanced pair by **1/4 in total variation**. Its six-by-four output matrix has rank at most three. Normalize a nonzero right null vector to range one, possible since no nonzero constant vector is null. The ideal averages on the two largest and the two smallest components differ by at least half. Some ideal average has absolute value at least a quarter, while its modeled value is zero. The expectation difference is bounded by total variation. Merging two labels and splitting them equally on output attains this bound. A shared coin outside the channel invalidates the bound.

Four classical labels suffice, using the permutations above. A four-level quantum fit that also respects the individual openings uses the orthonormal vectors $(1,s_i)/2$, their projectors as effects and mixtures for lotteries. It carries the same classical information.

## A direct limitation of the smaller fit

Retain the individual opening and GG returns four perfectly distinguishable answers. That requires dimension at least four. Even without that disclosure, consider the three ways of dividing the four openings into two disjoint pairs. Choose one pair fairly and one member fairly, then erase the grouping. Each procedure is the same uniform lottery. In the qutrit fit their mean density operators are $(I-|k\rangle\langle k|)/2$ for three different coordinate axes $k$. Testing one coordinate would predict zero versus one half on identical lotteries. No operation acting on the chosen opening alone can deliver that distinction.

The smaller representation therefore fits the restricted comparisons. It cannot describe every physical preparation and measurement with the usual rule for mixing states. A test of a richer quantum interpretation must respect this equivalence and identify what new observer operation is available.
