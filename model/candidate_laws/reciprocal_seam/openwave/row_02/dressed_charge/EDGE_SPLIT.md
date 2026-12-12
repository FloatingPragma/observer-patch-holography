# Does the small first charge reading survive a separate field step?

**No for the tested ordering.** On the 45-site arm the joint generator gives $3.92685\times10^{-23}$ radian per comparison. Exchange followed by c4 gives **0.00015400 to 0.00015879** in the same simulated detector. An independent rational bound excludes every line below $10^{-4}$ in this second release.

[Release and bound](edge_split.py) · [Independent check](test_edge_split.py) · [Common preparation](CHARGED_EDGE.md) · [Counter](edge_clock.py)

## What changes in the readings?

Use replicas of Level 4, seed 2026120113 of `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Observer 2661 receives the aligned negative lower of the 2661–2663 service. At $m=11$ the guide ends at 1329 and the two storage owners are 2682 and 2685. Use the same stocks, supports, early and late transfer from storage and matched record counts on 2661's continuing clock. The release choices and counts are supplied experiments. The journal establishes the contacts and the source.

Let $L$ be the path Laplacian and $V$ the diagonal of changes in the sum of squared electric readings divided by three, relative to storage. The joint release uses $\exp[-i(L/6+V/36)]$ per comparison. Here the same exchange exposure runs first, followed by one [c4 step](../../../SPEC.md#declared-construction),

$$
U=DS,\qquad D=\exp(-iV/36),\qquad S=\exp(-iL/6).
$$

The exchange exponential still acts on adjacent bonds together. Reversing the two factors or dividing either one equally around the other preserves the eigenangles by unitary conjugation. Conjugation by a diagonal field factor also preserves every sharp entrance return. Conjugation by a material factor can change that return.

Take two independent uniform waits from 0 to 4,095 and an additional delay $n$. The complex signed count has expectation
$\langle 0|U^n(4096^{-1}\sum_{a=0}^{4095}U^a)^2|0\rangle$
at the entrance. Binary averaging computes each wait. Compare with the zero-delay score. At $n=8192$ the phase excursion is **1.28435** radians for the split step and below **0.000002** for the joint generator. This short comparison tests the schedule without waiting for the tiny joint frequency to turn.

With seed 26612683 and $2^{22}$ independent trials per quadrature, the common decoder's first resolved excursion occurs at 8,192. The quoted interval uses its 99% simultaneous count allowance for this simulation and its leakage bound $(73/4096)^2$ from all other modes. The [test](test_edge_split.py) rebuilds the material rotation with the path cosine transform, splits the diagonal around it and evaluates the random waits by a geometric sum on each Schur mode. All 15 complex expectations agree within $10^{-10}$. The spectral exclusion below is independent of these floating-point calculations.

## A bound for every supported length

Write $A=L/12$, $B=V/72$ and $U x=e^{-i\theta}x$. Every principal $|\theta|<1$ since $\|U-I\|\le4/6+4/36<2\sin(1/2)$. The eigenvalue equation is $e^{-2iA}x=e^{2i(B-\theta I/2)}x$. Taking the Cayley transform on their common sum with $x$ gives a nonzero null vector of
$$
T(\theta)=\tan A+\tan(B-\theta I/2).
$$
Conversely the sum determines $x$ uniquely by inversion of $I+e^{-2iA}$. There are no tangent poles on this range. The matrix decreases strictly with $\theta$. Between zero and $1/36$ its derivative lies between $-3I/5$ and $-I/2$.

For $0\le a\le1/3$, integrate $\tan^2 u$ between zero and $a$, using $u\le \tan u\le18u/17$. This gives
$a+a^3/3\le\tan a\le a+3a^3/8$.
The most negative entry of $B$ is $-1/24$, where the linear error is below $1/25000$. Thus
$$
T(0)\succeq M=(216L+L^3+36V)/2592-\mathbf1_{V<0}/25000 .
$$

For every $1\le m\le16$, exact elimination within bandwidth three gives zero negative pivots for $M-I/16000$, one for $M-I/60$ and no zero pivots. The first count and derivative bound exclude all $\theta\le 1/10000$. The second allows at most one crossing through $1/36$.

For existence take $q_0=1$, $q_{j+1}=t_j q_j/6$ with $t$ starting $(6,3,4,4)$ then repeating $(3,3,4,4)$ to length $4m$. An upper bound for $T(0)$ is
$A+B+3(A^3+B_+^3)/8$
with $B_+$ its positive diagonal part. Twice the Rayleigh quotient on $q$ is a crossing upper bound by the derivative estimate. It is below $1/36$ in every case and below $1/5000$ for $m\ge3$. Consequently the first angle is simple and the counter's rejection window applies to every other mode. This proof covers the stated products at unit gain. A different pulse sequence requires its own spectral and timing check.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.edge_split
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_edge_split.py
~~~
