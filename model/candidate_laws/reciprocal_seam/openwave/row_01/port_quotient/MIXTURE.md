# Can an average of the twelve material responses select a silent weak product?

## Plan fixed before running the certificate

Use the [paired frames](../../../../../experiments/joined_seam/current_epoch.py#L33-L48)
and [material projectors](../../../coupled/make_tables.py#L17-L32) of
Reciprocal Seam. Work at the level of exact signed response generators
in one common frame. Assume the same coefficients for the three colour
levels and the two weak levels, with the colour response proportional to
identity. Normalize the colour trace to +1. Compare a nonnegative mixture
with an unrestricted real linear combination, keeping the trace fixed.

The analytical bound and inversion were known before this check. Verify
their hypotheses on all twelve ports, enumerate all triples of active
inequalities for a sharp orientation-independent bound and compute the
bound on the fixed weak z axis separately. Check equal weak readings,
a silent upper product, a silent lower product and one primitive port.
This calculation uses no electrical assignment or flight data. It asks
what follows if a released response is identified with such a mixture.

## Result

**Every nonnegative mixture that treats colour uniformly moves both weak
levels.** Even the less responsive one has magnitude at least 0.29026
of the double's response. Signed weights allow any split. The distinction
concerns sums of response generators, as measured by the signed difference
of the two pulse settings. It does not concern a product of finite pulses.

For the [registered material service](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L300-L363)
write $H_p=P_p\oplus(-Q_p)$, with circular colour axis $n_p$ and weak
projector $Q_p=(I+m_p\cdot\sigma)/2$. Since each block projector has
trace one, weights $w_p$ summing to one give weak trace −1. This is the
phase rate of the occupied double. With uniform colour response, the sum
must have the form

$$
H(a)=I_3/3\oplus(-I_2+a\cdot\sigma)/2.
$$

Its weak readings on the two eigenvectors are $(-1\pm |a|)/2$.
A zero requires $|a|=1$. A single port has that weak spectrum, but its
colour block has rank one. Neither fixed weak label is its silent
eigenvector, since every $|m_{p,z}|<1$.

## What the observer must combine

For port pairs the trace inner product is
$G_{pq}=(1+n_p\cdot n_q)^2/4+(1+m_p\cdot m_q)/2$. The [certificate](mixture.py)
checks that $G$ is invertible, $G\mathbf1=10\mathbf1$ and
$GM^T=2M^T$ for the matrix $M$ with columns $m_p$. The twelve generators
thus span the twelve-dimensional space of trace-free block Hermitian
matrices. Taking inner products with $H(a)$ gives
$(Gw)_p=5/6-m_p\cdot a/2$. The unique solution for every real axis is

$$
w_p=1/12-m_p\cdot a/4.
$$

For nonnegative weights the antipodal pairs enforce
$|m_p\cdot a|\le1/3$. Since $MM^T=4I$, summing squares already gives
$|a|^2\le1/3$. To find the sharp bound, maximize the squared length
over the resulting bounded polytope. A convex function on a polytope
attains a maximum at a vertex. Each vertex has three independent active
constraints. With their normals in the columns of $V$, solve
$(V^TV)c=\mathbf1$. Then $3a=Vc$ and $9|a|^2=\sum c_i$.
Of the 220 triples, exactly 20 give vertices, each with three active
constraints and the same length. On the fixed z axis the bound follows
directly from $1/(3\max_p m_{p,z})$.

| Permitted orientation | Maximum squared length | Maximum length |
| --- | ---: | ---: |
| Any | $(5-2\sqrt5)/3$ | 0.419470 |
| Fixed z | $(5-\sqrt5)/18$ | 0.391857 |

Equal weights give two halves. Choosing $a=\pm e_z$ instead gives one
whole and one zero, with four negative weights in each case. The
[direct matrix check](test_mixture.py) verifies both choices and the
three independent axes, and reconstructs every extremal face normal.
The [earlier calibration](../port_phase/WEIGHTING.md) uses $+e_z$.
These alternatives explain why the material readings alone cannot select
the electrical response. Identifying a released electric signal with
one of these combinations would need an independent physical argument.

From the research repository with the project environment active, run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.port_quotient.mixture
python -B -m pytest --import-mode=importlib -q model/candidate_laws/reciprocal_seam/openwave/row_01/port_quotient/test_mixture.py
~~~
