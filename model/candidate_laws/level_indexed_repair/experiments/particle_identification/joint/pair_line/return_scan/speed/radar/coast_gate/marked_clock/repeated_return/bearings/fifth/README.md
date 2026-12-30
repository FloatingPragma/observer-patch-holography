# Can X place a fifth buyer using the same work ruler?

**All 56 purchases give a tetrahedron for X, J, D and R. Adding B rules out a single flat three-dimensional chart of the ten measured ranges on every cut.** Even allowing all five points to move, at least one squared range must change by more than 0.12089 in the registered work units. The largest measured finite-purchase correction is $5/2016$, less than 0.00249.

[Prediction](PLAN.md) · [Initial four buyers](../README.md) · [Fifth purchases](books.json.gz) · [Independent check](read.py)

## 2a · The additional purchase

Use [level-indexed repair v0.1](../../../../../../../../../../../../RULE.md). The final law remains open. On the original radius-two aperture around X (32676889), B (32670739) is the station paid by J (32676876) on the return job. Repeat the four existing purchases from X, J, D (32676894) and R (32676866). On another copy of each actual cut let B buy 384 grants as well. The native run reproduces every old receipt, issue, unpowered continuation and commissioning measurement. Only B's added purchases need a new archive.

The cuts are the opening, three live arrivals at X and their three settlements. Both work and coast preparations, two circulations and two widths each give $7\times2\times2\times2=56$ panels. Each buyer's column records the other stations' excess issues over the blank, divided by $3\times384$. For each pair use the squared range

$$
D_{ij}=H_{ii}+H_{jj}-H_{ij}-H_{ji}.
$$

The [original account](../../../../../../../../../../energy/recoil/equal_impulse/incoming/common_ruler/README.md) checks incomplete turns and final holdings. That correction gives the inverse $G$ of the grounded three-door Laplacian. The finite books give 13 distinct distance tables. All give the same corrected one.

## 2b · The fifth distance test

With origin X, form dot products $(D_{Xi}+D_{Xj}-D_{ij})/2$. In order J, D, R, B the corrected Gram matrix is

$$
\frac1{21}
\begin{pmatrix}
13&4&4&9\\
4&13&4&6\\
4&4&13&6\\
9&6&6&17
\end{pmatrix}.
$$

The successive squared heights are $13/21,51/91,9/17,4/9$. The first three fix a tetrahedron. B needs a fourth independent direction. Projecting it onto the first three directions subtracts $4/9$ from each of its four squared ranges and preserves the six original ones. The reader accepts this deliberately flat control. It separately checks strict positivity of all four heights on every uncorrected purchase.

### Why the sign is built into this ruler

Join the exterior receivers to one ground for the corrected response. Every interior component must reach ground. A unit purchase at $i$ and withdrawal at X gives a potential $G(e_i-e_X)$. Its value at $j$ relative to X is exactly the outward dot product above. Set the potential at X to zero, retaining the old ground as a vertex. The minimum principle gives nonnegative potential everywhere. Away from the source and withdrawal the potential is a neighbour average, and the positive source cannot be a minimum.

Within any one corrected reciprocal aperture of this type, every incoming chord to X has **nonpositive** dot product with every outgoing chord. The proof compares both chords in the same chart. This is the triangle inequality for resistance distance. [Devriendt, Linear Algebra and its Applications (2022)](https://arxiv.org/abs/2010.04521) The [recoil test](../../CONE.md) therefore needs an independent reason for these chords to give physical bearings and retain their relative orientation. The sign alone says little about a moving particle.

### A bound before seeing B's purchases

The grounded Laplacian is positive definite with largest eigenvalue at most six by its row sums of absolute values. Thus $G\succeq I/6$. For five working sites and any centred unit vector $v$ supported on them,

$$
-v^\mathsf{T}Dv/2=v^\mathsf{T}Gv\ge1/6.
$$

Any five points in Euclidean three-space have an affine dependence. Its centred unit vector makes the left side zero on their squared distance table. If every squared distance changes by at most $e$, the change in this quadratic form is at most $e(\|v\|_1^2-1)/2$. The positive and negative entries have equal absolute sum. With $k$ positive entries, Cauchy–Schwarz gives $\|v\|_1^2\le4k(5-k)/5\le24/5$. Hence $e\ge5/57$ before deducting the measured correction. The same positive-definiteness argument forces rank $n-1$ on any $n$ distinct working buyers of this corrected instrument.

### How close can any three-dimensional fit come?

For a fixed centred vector, the most damaging simultaneous changes are $+e$ between entries of the same sign and $-e$ between opposite signs. This maximizes the increase in $v^\mathsf{T}Dv$. Fixing the sign of X leaves sixteen cases. If all perturbed Gram matrices are positive definite then no change of size at most $e$ reaches dimension three. If one fails, continuity along that perturbation gives a first positive semidefinite singular matrix and thus an actual fit in at most three dimensions.

On the corrected readings only the partition X,B against J,D,R reaches singularity by $e=0.12112$. For this partition the determinant is

$$
(3e+2)(7e+6)(16-116e-133e^2)/2352.
$$

The exact smallest possible maximum change is therefore the positive root of $133e^2+116e-16=0$, between 0.12111 and 0.12112. On all thirteen finite tables the reader brackets the optimum between 0.12089 and 0.12121. This sharper calculation follows the acquisition.

This excludes treating these prices as straight-line squared distances in a single flat three-dimensional chart. The rank counts independent responses of the instrument. Neither the dimension of physical space nor the success of a curved reconstruction follows from it.

Run `python -IBS read.py` here to check the contacts, pivots, projected control and fit limits. In the native scientific environment `python -IB acquire.py` repeats the seven cuts on all eight preparations.
