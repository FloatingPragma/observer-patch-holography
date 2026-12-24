# Can every corner carry both readings at once?

**2a · Yes at the first opening, as correlations.** A receiver can
linearly combine the two real trace reports from each corner so
that the result pairs to unit strength with one Wick input at one
corner and zero with every other input. The reconstruction has
a uniform bound across sphere sizes. A single contact lacks
this property. The same calculation gives a limit on the spatial
range of these correlations.

[Port bounds](moments.py) · [Spatial reader](spatial.py) ·
[Finite algebra](SeparateRings.lean) · [Measurements](README.md)

## 1 · What enters the calculation?

Use the first active report of unpulsed Unison Spindle on a finite
closed triangulation. Assume each corner has five or six incident
contacts, each pair of corners shares at most one contact, and
the circuit has distinct consecutive ports, including at the join.
Use the [three registered ports](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py). The
four-colour construction preserves distinct colours on each
triangle. On refinement the three new colours are the distinct
nonzero pairwise XORs of the old ones. An old corner gets zero.
Thus any two edges of one triangle have different ports.
The [reader](response.py) checks the words on the measured layout.
The same first field reports occur in the Loom control. The final
law has not been found.

Condition on admission to the first write, its layout and service
order. Use the independent Gaussian instruments in the
[field law](../../unison_loom/law.py). The first contrast on a
contact e is $z_e=(\mathrm{lo}_e-\mathrm{hi}_e)/\sqrt{12}$.
These are independent standard normals. Neither the duration nor
the loads after the first readings are conditioned on here.

Let $m_j$ be the length of circuit j. Give an edge the sign
$s_{je}$ of its traversal. At each corner the receiver forms

$$
x_j=\sum_{e\in j}s_{je}z_e/\sqrt{m_j},\qquad
U_j=\left((x_j^2-1)/\sqrt2,\,
(x_j^4-6x_j^2+3)/\sqrt{24}\right)^T.
$$

These are the two standardized Hermite polynomials. Take $Y_j$
to be the two measured real traces in block order three, two.
Stack the corners. The response matrix is $M=E[Y U^T]$.
Detector errors are independent and centred. They drop out of M.

## Why one contact loses a direction

Holding other contrasts fixed, every first trace is a linear
combination of $1,\cos z,\sin z$ in a single incident contrast.
This follows from the [two rank-one port projectors](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py).
The exponential generating function of the Hermite polynomials gives

$$
E[H_n(z)e^{i a z}]=(i a)^n e^{-a^2/2}.
$$

With $a=\pm1$ the response to the standardized fourth polynomial
is $-1/\sqrt{12}$ times that to the second. This holds for any
linear combination of first traces, including traces from both
adjacent rings. It concerns a single contact and a linear detector.
Nonlinear functions of the reports require a separate calculation.

## A whole circuit gives two independent directions

For one block write P for the corresponding complex projector at
each port. Multiply in circuit order, placing each successive
factor on the left. Define $c_k$ as the real part of coefficient
k in the polynomial

$$
\operatorname{tr}\prod (I-P+uP).
$$

For the term with k projectors the signed Gaussian phase has
variance k and covariance $\pm k/\sqrt m$ with x. The sign
is opposite on the two blocks. Thus the detector row of the
local two by two matrix $D_j$ is

$$
\sum_{k=0}^m c_k e^{-k/2}
 \left(-\frac{k^2}{m\sqrt2},\frac{k^4}{m^2\sqrt{24}}\right).
$$

This integral uses the order of the port word even though its
Gaussian weight depends only on k. The [independent integral](test_response.py)
propagates the ordinary moments of a partial sum by Gaussian
quadrature. Replacing all projectors in a block by the same
projector leaves just one nonconstant harmonic and destroys the
separation.

For each of 30 cyclically proper five-letter words and 66
six-letter words the [interval calculation](moments.py) encloses
the determinant strictly between 0.03533 and 0.0572. The smaller
singular value exceeds 0.056 since the larger is bounded by the
Frobenius norm. The calculation uses 128-bit ball arithmetic
with the exact radicals for the ports. It covers labelled words,
including ones absent on Level 2.

## What about a shared contact?

If i and j share e, every other contact at i is independent of
the reading at j. Conditioning the two polynomials at i on
$z_e$ multiplies the standardized single-contact polynomials by
$1/m_i$ and $1/m_i^2$ respectively. Let $b_{je}$ be the column
of the two responses at j to the single-contact second polynomial.
For each block replace the factor at e by $-e^{-1/2}P/\sqrt2$
and all other factors by $I+(e^{-1/2}-1)P$. Take the real trace
to get its entry. The off-diagonal block is then

$$
M_{ji}=b_{je}w_i,\qquad
w_i=(1/m_i,-1/(\sqrt{12}m_i^2)).
$$

All other off-diagonal blocks vanish. Set $D=\mathrm{diag}(D_j)$
and $K=D^{-1}(M-D)$. Use the maximum absolute row sum as matrix
norm. The same interval check gives

$$
\|D^{-1}\|_\infty < 19,\qquad
\max_j \| D_j^{-1}[b_{je}]_{e\in j}\|_\infty<2.21,\qquad
\|K\|_\infty < 2.21(1+1/(5\sqrt{12}))/5 < 0.47 .
$$

Indeed each entry in the middle matrix contributes at most
its absolute size times the sum of absolute entries of $w_i$.
No choice of the neighbouring words can increase this bound.
Consequently

$$
M^{-1}=\sum_{r=0}^{\infty}(-K)^r D^{-1},\qquad
\|M^{-1}\|_\infty < 19/(1-0.47)<36 .
$$

Each extra term requires at most one further corner step.
Starting at zero, update $v\leftarrow D^{-1}y-Kv$. The maximum
error after each step is at most 0.47 times its previous bound.
[Lean](SeparateRings.lean) checks local elimination, stability,
the kernel implication and the iteration inequality given the
stated bounds. The integral and the bound on each word are separate.
An [independent Fourier check](test_spatial.py) shifts the
Gaussian mean at a source and checks all detector entries in its
two columns on selected sites.

## 2b · What does the receiver learn?

For $V=M^{-1}(Y-EY)$ the exact statement is $E[VU^T]=I$.
This separates the two inputs in an ensemble. It supplies
neither their values on a single noisy trial nor two independent
quantum fields. The receiver can use a fixed first-report offset
or remove it by a comparison across starts.

There is also a spatial limit. Before applying the inverse, two
disjoint circuits have independent first readings. Each real
reading has variance at most $3^2+3=12$ by unitarity and the
detector law. For sites at graph distance d, terms of orders r
and s in the two inverse series have zero covariance when
$r+s<d-1$. Cauchy–Schwarz and the absolute row sums give

$$
|\operatorname{Cov}(V_{ia},V_{jb})|
\le 12\cdot19^2\sum_{k\ge\max(0,d-1)}(k+1)\,0.47^k .
$$

Thus with separation growing in corner steps, even a polynomial
rescaling in that separation gives a vanishing covariance.
This particular opening reader alone cannot give a nonzero
separated equal-time kernel at fixed physical separation under
such a refinement. No conversion of corner steps to metres is
assumed. A nonlocal filter whose range grows with refinement
or a long series of active readings falls outside this bound.
The [paper's two-channel construction](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1147-L1314)
requires its own spatial and temporal correlations.
