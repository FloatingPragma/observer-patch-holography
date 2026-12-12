# All-contact release for a finite number of field steps

[Experiment and counts](README.md) · [Energy certificate](shell.py) · [Algebra checked by Lean](Ring.lean)

Use the material generator $H$ with a dressed swap term $(1-S_e)/2$ and the diagonal load cost $8(L_i-L_j)^2$ on each contact. Restrict to four occupied singles and vacancies. The field Hilbert space is retained. In charge sector $w$ one c2 step has eigenphases given by the [free field formula](../band_drift/LIMIT.md#one-field-step-between-exchanges), with the c4 linear term set to zero. The proof below does not require an infinite sequence of weak releases.

## The ten alternatives

For a given hole and choice of the opposite lower, inject the equal positive sum of the six colour permutations with the minimum field and c5 vacuum. Call this isometry $J$. The verified rotation and reflection act transitively on the ten charge arrangements. Write $D$ for one field step after dividing out their common phase, so $DJ=J$.

The [integer calculation](shell.py) enumerates nine contacts per word. Two change the charge within the ten words, one interchanges colours with no current and six leave the set. On each departure the change in squared minimum field lies strictly between 0.154 and 3. The Laplacian solve merely proposes a rounded potential. For a charge column $b$, grounded potential numerator $z$ and denominator $M$, compute the integer residual $r=Mb-Lz$. By reciprocity the energy error is $|(L^+b)^T r|/M$. Each dipole between neighbours gives a potential with oscillation at most one by the maximum principle and the direct edge. Each $b$ is three unit transfers, each at most three edges after one move. This gives the error $9\|r\|_1/M$ used in the receipt. The equalities come from symmetry, independent of rounding.

Six occupied-to-vacant contacts each contribute 8.5 to the diagonal. Two lower-to-colour exchanges contribute 1 altogether. The remaining colour exchange acts trivially. Set $H_0=H-52I$, $B=J^*H_0J$. The only nonzero reduced elements are
$$
 B_{L_j,R_j}=-F_4/2,\qquad B_{L_j,R_{j-1}}=-F_1/2
$$
and their adjoints. Uniform left and right amplitudes give two energies $52\mp(F_4+F_1)/2$. A left launch has right probability $\sin^2[t(F_4+F_1)/2]$. At discrete angular label $k$ the splitting is $|F_4+F_1e^{2\pi ik/5}|$. These are internal levels. No external momentum is assigned to $k$.

## Control all discarded transitions

Write $A=H_0J-JB$. The full four-stock generator is positive and bounded by 108. At most twelve contacts give a nontrivial term at each word, each load cost is at most eight and the exchange part has diagonal and absolute off-diagonal sums at most six each. Hops are unitary on the field. Thus $\|H_0\|\le56$, $\|B\|\le1$, $\|A\|\le6$. The last bound follows by projecting the hopping part orthogonally off $J$. Colour permutations commute with the dynamics. Equal-charge exchanges leave the chosen colour sum unchanged.

For each radiative output of a hop let $S=\sum m_i\theta_i$. Split at $S=6$. The [six-photon factorial moment](../../../row_27/phase_source/AGE.md#finite-bound-independent-of-the-later-detector) applies with the mean-angle bound multiplied by at most $4^2$. The two-end cut bound on resistance applies on every contact used here. Thus
$$
 \Pr(S\ge 6)\le \frac{(16/216)^6}{\prod_{k=0}^5(6-21k/20)}<(1/50000)^2 .
$$
Each hop has high-angle norm below $1/50000$. Applying Cauchy–Schwarz at every output word with at most twelve incoming and twelve outgoing hops of weight $1/2$ gives $\|A_{\rm high}\|\le6/50000$. Equivalently work in the colour-symmetric basis where each charge-changing hop carries its single displacement. The high-angle projection does not touch $JB$.

On the rest, phase is separated from one. A departure contributes more than $0.154/108$ in addition to the positive photon angles. For a retained charge sector the vacuum contribution cancels, so at least one photon is present. The dual graph has 2,562 vertices. Every vertex is within ten steps of a pentagon, and the pentagons are at most 48 steps apart. Its diameter is at most 68. For a face function of weighted mean zero, the mass norm squared is at most $2562/4$ times its squared oscillation by the range bound on variance. The edge energy is at least the squared oscillation divided by 68 along a shortest path. Consequently the smallest nonconstant mode has $2\sin(\theta/2)=\sqrt\lambda/3>0.0015$. The total phase magnitude is at most $6+3/108$, away from the next full turn. In either case $|1-D|>0.0014$ on the low-angle output of $A$.

## A finite operator estimate

Use $N$ appointments with $h=t/N$, $F=D\exp(-ihH_0)$ and $U=\exp(-ihB)$. One Duhamel integral between the two evolutions gives
$$
 FJ-JU=-ihDA+R,\qquad
 \|R\|\le h^2(56+1)6/2=171h^2.
$$
Indeed the integrand before multiplication by $-iD$ is $\exp[-i(h-s)H_0] A\exp(-isB)$. Subtract $A$, bound the two changes by $6(56(h-s)+s)$ and integrate.

Let $C=-ih(1-D)^{-1}D A_{\rm low}$ on that separated subspace only. Then $\|C\|\le4320h$. The defect for $J+C$ is
$$
 F(J+C)-(J+C)U=R-ihD A_{\rm high}+(F-D)C+C(1-U).
$$
Telescoping and removing $C$ at the ends gives
$$
 \boxed{\|F^NJ-JU^N\|\le
 t\,6/50000+(t/N)\left[4320(2+57t)+171t\right]} .
$$
[Lean](Ring.lean) checks the even and odd reductions, the correction identity and the telescoping bound. Use the direct sum of the two spaces for the operator-ring identities, with $J,C$ in an off-diagonal block. The spectral and Duhamel estimates above are mathematical arguments and the [code](shell.py) checks the scalar budget with rational arithmetic. For normalized vectors the difference of probabilities of any event is at most their pure-state trace distance, bounded by their vector distance. Add this budget to the extrema of the predicted sine squared over the measured gap interval. The calculation includes a further outward allowance of $10^{-9}$ for the numerical reporting of the trigonometric bounds. It is conditional on the stated contact gains, hand settings and calibration.
