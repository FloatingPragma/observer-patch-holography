# Can one changing gain explain the directional response?

**1 · Fixed comparison.** Use the [two L3 deliveries](../circulation/L3.md)
separately. Keep the four consecutive quarters and the first 3, 8 and 15
nonconstant graph modes of the [smooth comparison](../circulation/SMOOTH.md).
Receiver 0 uses every active label at its seal. Recompute at 1279 without
counting the same reading twice. Each origin counts $\pi/(6\log 3)$ per
active label. Quarter boundaries divide each settlement after it ends.
This comparison follows earlier tests of the same reports.

**2a · Directional change.** Remove an arbitrary isotropic contribution
on each label and any static matrix. Test whether the remaining quarter
means lie in a space of at most 0, 1 or 2 fixed anisotropic patterns with
arbitrary real coefficients. Use the trace-free coefficient matrix on
corners, retaining singular values at least 5% of the largest. Whiten
those components using the declared trace errors. For each rank $j$
sum the squared singular values remaining after the first $j$ in the
centred four-quarter table. Use the upper tail of a chi-square with
$(3-j)$ times the number of retained components as degrees of freedom.
Allow 0.01 across the 18 comparisons. Keep all results.

## What changed?

**One changing directional pattern fails in both histories, even
on the first three modes.** A second pattern still leaves significant
differences in the first 8 and first 15. The first three on 818010
remain compatible with two. The four quarters can distinguish at most
three independent changes.

[Reader](profile.py) · [All comparisons and seals](profile.json)
· [Controls](test_profile.py)

| History | Modes | Components | Static only | One pattern | Two patterns |
|---|---:|---:|---:|---:|---:|
| 717002 | 3 | 5 | 657.43 | 198.40 | 42.84 |
| 717002 | 8 | 24 | 2638.91 | 739.63 | 324.59 |
| 717002 | 15 | 48 | 3259.93 | 1089.66 | 532.59 |
| 818010 | 3 | 5 | 103.33 | 40.95 | 4.49 |
| 818010 | 8 | 24 | 862.46 | 289.20 | 123.24 |
| 818010 | 15 | 48 | 1163.51 | 461.10 | 205.45 |

Entries give residual sums of squares in detector error units.
On three modes the one-pattern tests have ten degrees of freedom for
the upper comparison. Their tail bounds are below $3.48\times10^{-37}$
and $1.16\times10^{-5}$. The two-pattern test on 818010 gives 0.4814
rounded up. All other tests reject at the stated threshold. The
reader replaces numerical tail underflow with a conservative
$10^{-300}$ ceiling only after checking the chi-square exponential bound.

## From delivered channels to the test

Let $U$ contain the retained orthonormal graph modes, with $r$ columns,
and $u_i$ denote row $i$ written as a column. At corner $i$ of degree
$m_i$ the [two real traces](../circulation/SLOPE.md) give a noisy
reading of $k_i=(2/15)\Re A_i+(3/10)\Re B_i$. The errors have
variance $\sigma^2=97/300$ and are independent across corners and
labels conditional on the preparation, opening contrasts and
nonterminal closing errors. These real readings do not steer transfers.

The model with $j$ fixed patterns allows
$Q_t=Q_*+\alpha_t I+\sum_{s=1}^j b_{ts}B_s$, where
$Q_t=U^\top\operatorname{diag}(k_t/m)U$ uses ideal means.
It is enough to impose the model on the four quarter means. Form a
matrix whose rows are all entries of

$$
\frac{u_i u_i^\top-\lVert u_i\rVert^2 I/r}{m_i}.
$$

Calling this matrix $A$, the trace-free response has entries $A^\top k$.
If $W$ contains the selected left singular vectors, $W^\top k$ is a
linear function of that response because each retained singular value
is positive. This removes isotropic additions to $Q$. It also gives
independent errors of equal variance before averaging. Using full
matrix entries keeps the comparison independent of the choice of
orthonormal basis inside the band.

For quarter $q$ with $N_q$ active labels put
$Z_q=\sqrt{N_q}\,\bar k_q^\top W/\sigma$. Drop the row-space direction
$(\sqrt{N_q})_q$ to cancel every static pattern, even when the quarters
differ in length. In orthonormal coordinates this leaves a $3\times d$
table with independent standard Gaussian errors for $d$ retained
components. Under the proposed model the noiseless table has rank at
most $j$. Its column space lies in a fixed $j$-dimensional space.
Projecting perpendicular to that space leaves pure noise with squared
norm distributed as $\chi^2_{(3-j)d}$. Minimizing the residual over
all such spaces can only decrease it. This minimum is the sum of the
squared singular values after the first $j$. The tail probabilities
are consequently conservative. The 18 tests can share data.

Receiver 1279 derives the Laplacian from triangle cooccurrence and the
retained subspace from the corner Gram matrix. Both deliveries agree
on every squared singular value and decision. Controls check arbitrary
isotropic shifts and static backgrounds, basis rotations, prescribed
rank changes and direct covariance on the triplet. No control adds
evidence to the measured histories.

## 2b · What this rules out

A common changing scale or clock factor multiplying one fixed directional
response cannot by itself explain the measurements in this fixed frame.
Even allowing a fixed background and independent isotropic changes leaves
that conclusion intact. A pattern rotating with time, local changes
of the medium or a nonlinear dependence on one parameter could produce
several independent matrix differences. This test counts directions
of change in response space. It does not count fields or spatial dimensions,
measure expansion or show how a perturbation propagates.

## Replay

From the repository root use the two archived roots in order.

~~~sh
python -B -m model.candidate_laws.unison_shuttle.propagation.profile \
  ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010
python -B -m pytest -q -o consider_namespace_packages=true \
  model/candidate_laws/unison_shuttle/propagation/test_profile.py
~~~
