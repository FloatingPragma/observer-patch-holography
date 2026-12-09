# How much of a tagged echo is flight time?

On both openings of the weighed 52–40 source, observer 52 and four other observers record round trips that exclude a three-dimensional optical ruler with sectional curvature of bounded magnitude on one normal ball. The native reader accounts for the apparent extra extent. A receiving port takes one additional field advance to register a tag after it reaches its face. The result tests the proposed optical interpretation of these particular clocks and electrical signals. [Native clock and source preparation](README.md) · [Local emission and return dates](records.json) · [Exact calculation](optical_range_bound.py)

## What the comparison establishes

Take half the difference between **the sender’s** emission and return marks. This removes its unknown clock origin. All 120 ordered trials cover six senders and receivers, two source openings and two launch times. Each pair agrees in both directions and both arms. The middle-face closure suppresses the 203→55 return. A native incidence calculation predicts one mark on the same face, two on adjacent faces and three between the two outer faces. Each of the three faces has two different enrolled observers. This preparation changes electric link energy by half a model unit. Its timed replies do not distinguish the openings. [Propagation and held controls](README.md#why-the-detector-takes-these-times)

For the geometric test suppose each half-range equals the shortest optical distance between the named stationary point observers, up to the stated error on **each** pair in a common unit. Let the exponential map at 52 be a diffeomorphism on the tangent ball of radius $R$, let the four other stations lie within $R/2$, and bound the magnitude of every optical sectional curvature in that ball by $1/R^2$. The curvature may vary across the ball. These are the hypotheses of the finite hinge comparison in the CQG supplement. Native marks have no established conversion to proper light ranges at this precision. [Finite curvature theorem at the audited paper revision](https://github.com/muellerberndt/cqg-paper/blob/27e4e5480e95b38424ae771c340e14dc315f2b26/research/hostile_response/range_curvature_bound.tex#L19-L41)

| Allowed half-range error (marks) | $R$ (marks) | Curvature envelope (inverse square marks) | Upper bound in three dimensions (square marks) | From the recorded ranges (square marks) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 4 | 1/16 | 0.474484 | 0.5 |
| 1/1024 | 2049/512 | 262144/4198401 | 0.497463 | 0.5 |

The same five-station test rules out both interpretations in the table. It uses no sign assumption on curvature. The control concerns optical sectional curvature on a specified stationary patch. It establishes neither a lower bound on spacetime curvature without these identifications nor a gravitational shift between the two preparations. [Computation and input hashes](optical-range-bound.json)

### Proof with finite uncertainty

For stations 248, 43, 40 and 55, let $D_{ij}$ be the measured half-ranges and form the measured Gram matrix $G_{ij}=(D_{0i}^2+D_{0j}^2-D_{ij}^2)/2$, with station 52 as index 0. Its rows are

~~~
 4     −1/2   1/2   −1/2
−1/2    4     1/2    7/2
 1/2    1/2   1      1/2
−1/2    7/2   1/2    4
~~~

Every principal minor of $G-I/2$ is nonnegative and its determinant vanishes, checked with rational arithmetic. The smallest eigenvalue of $G$ is therefore exactly $1/2$. If four true tangent vectors at 52 describe the remote stations in a three-dimensional patch, their Gram matrix $XX^\mathsf{T}$ has a null vector.

For error $\delta$ in a half-range use $e_{ij}=\delta(2D_{ij}+\delta)$ for the squared-range error. An off-diagonal entry of $G$ differs from the true distance Gram matrix by at most $(e_{0i}+e_{0j}+e_{ij})/2$, and a diagonal entry by at most $e_{0i}$. The supplement bounds the difference of the true distance Gram matrix from $XX^\mathsf{T}$ by $\omega_{ij}$ for each off-diagonal hinge, with zero diagonal error. Evaluate its spherical and hyperbolic expressions at the upper radial readings $D_{0i}+\delta$ and $D_{0j}+\delta$. Sum both absolute error bounds on each row. The largest sum bounds the matrix norm and hence the observed fourth eigenvalue on any putative three-dimensional fit. With $\delta=1/1024$, the separate maxima are 0.022467 and 0.474996, rounded upwards. The joint maximum is below 0.497463. The code brackets every trigonometric factor using alternating rational Taylor sums and bounds the positive hyperbolic tail by a geometric series. [CQG hinge and norm bound](https://github.com/muellerberndt/cqg-paper/blob/27e4e5480e95b38424ae771c340e14dc315f2b26/research/hostile_response/range_curvature_bound.tex#L153-L198)

## An exact test of a common readout latency

Suppose a common latency $b$ marks is subtracted from every off-diagonal half-range on this instrument. In **flat** optical space there is a sharp change in the minimum dimension of an exact fit. For every $0\le b<1$ it is five. At $b=1$ the resulting three face locations lie on a line and the two observers on each face have zero separation on this ruler. Any $b>1$ gives negative within-face ranges.

Write $q=1-b$. Within each of the three face pairs the corrected separation is $q$. Between pairs it is $q+1$ for adjacent faces and $q+2$ for the outer faces. If the paired point positions are $C_i\pm u_i$, equal distances between all four members of each pair of pairs imply $u_i\perp u_j$ and $C_i-C_j\perp u_i,u_j$ by subtracting the squared distances. Subtracting differences through the third centre makes every centre difference orthogonal to every $u_i$. Each $|u_i|=q/2$. For $q>0$ these three independent vectors require three dimensions. The centres form an isosceles triangle with squared short side $S^2=(q+1)^2-q^2/2$ and squared base $L^2=(q+2)^2-q^2/2$. Its height is positive since $4S^2-L^2=3q^2/2+4q>0$. The centres require two further dimensions. Conversely draw this triangle and attach three mutually orthogonal vectors of length $q/2$ perpendicular to its plane. The resulting six points realize every corrected distance, proving that five dimensions suffice. At $q=0$ the predicted centre distances are $1,1,2$, and all three vectors vanish. The executable independently computes the minimum Euclidean dimension from all Gram minors at subtractions 0, 1/2, 65535/65536 and 1.

This sharp transition explains why the one-mark detector response matters. Subtracting the full response recovers exactly the separations of the three electrical faces. A geometric result about the six observers would require qualifying their point locations, physical light bearings and proper ranges on the same source. The two source preparations give identical clock ranges before and after the common subtraction.

Independent shifts of all six local clock origins preserve the measured ranges. Altering one return date, dropping a trial, changing a receiving face, erasing the first marked signal, or planting a return with the middle face closed each rejects the replay. Replaying the hinge calculation separately with floating-point sine and hyperbolic sine gives 0.4744836760 and 0.4974621357, below the outward rational bounds.

Replay the raw records and both bounds from the RER root.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.tagged_clock_survey.measure
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.tagged_clock_survey.optical_range_bound
~~~

The source is the radius-7,904 cut of Level 202, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The receipt binds the per-trial local clock records read by the calculation.
