# From shared sign records to a saturated local ceiling

## Conditioning and clocks

Let \(Z_i\) be the \(\pm1\) sharp sector jointly read at port \(i\), and \(X_e=Z_iZ_j\). The zero-load candidate has block diagonal generators and a sharp sector read. It preserves the initial sector on every allowed service. On tagged isotropic copies the SWAP negative-sign probability is 1/3 for equal sectors and 1/2 for opposite sectors. A complete three-sign offer is active precisely on categories 1, 3 and 5, using the AA, BB, AB ordering from high bit to low bit. An independent helper's active probability on identical isotropic stocks is 8/27. Thus the probability of clearing the registered veto is 73/81 when the tags agree and 69/81 when they differ. Conditional on all six clear vetoes, the six fair dimers remain independent and each has \(\rho=2/71\). Their public regional word distribution is precisely
\[
 p_0(z)=2^{-12}\prod_{e\ \mathrm{matched}}(1+\rho X_e(z)).
\]
The source acted before any price or entropy was evaluated. The six coarse veto bits define the conditioning. Commissioning branches retained for auditing would define a finer conditional ensemble if installed as part of the entropy readout. [Native operator acquisition](acquire.py) · [Original commissioned three-sign law](../proper_ball/DESIGN.md)

In either sector prepare each port's ranging triplet as \((1-t)I/3+t|a_i\rangle\langle a_i|\), with the locally missing coordinate as \(a_i\) and \(t=1/3\). The same-sector overlaps are 11/27 on matched seams and 8/27 on crossing seams. Opposite sectors are orthogonal. Let \(d\) be the same-sector overlap on the seam. With \(b=8/27\) the self-negative sign probability, the booking probability is \((1-b^2)(1-d)/2\) on an equal pair and \((1-b^2)/2\) on an opposite pair. All three signs use independent copies. The half-rate elapsed ticks have means \(L_-=1/(1-b^2)\) and \(L_+=L_-/(1-d)\). At edge mean \(m_e=E[X_e]\), the measured length is \(l_e=c_e+g_e m_e\), with \(c_e=(L_++L_-)/2\) and \(g_e=(L_+-L_-)/2>0\). Every finite wait is included. [All eight native probabilities and ticks](records.zip)

## First and second variations

Write the matched lengths as \(u\) and crossing lengths as \(v\). Set \(a=u/2\), \(b=(a+\sqrt{2v^2-3a^2})/2\). The twelve vertices are the signed native port directions with the two nonzero magnitudes replaced by \(a,b\). Their twenty triangles have area \(A=2\sqrt{3}v^2+3u\sqrt{4v^2-u^2}\) and enclosed volume \(V=4(a^3+b^3)/3+4ab^2\). The interval proof checks the strictly convex hull and full rank of the 30-edge rigidity matrix in a local Cartesian gauge. Arbitrary nearby edge variations therefore have a unique local shape up to rigid motions. The 24 coordinate sign and cyclic permutations act transitively on each native seam class, so each geometric gradient is constant within each class. [Shape calculation](../ordinary_equilibrium/surface.py) · [Port and face labels](cell.json)

For every variation \(h\) of the normalized word probabilities,
\(dS=-\sum_e J_e\,dm_e\), with \(J_e=\operatorname{atanh}(2/71)\) on a matched seam and zero elsewhere. This is the differential of ordinary shared-word Shannon entropy. The two orbit equations fix a unique \(\eta>0,\mu\) such that \(dS+\eta\,dA-\mu\,dV=0\) in **all** word directions. In particular \(\eta=6J/[g_D(A_u-A_v V_u/V_v)]\) and \(\mu=\eta A_v/V_v\).

In shape coordinates the geometric part of the Hessian is
\[
 P=\eta A''-\mu V''-\sum_e (J_e/g_e)l_e'',\qquad R_{ei}=\partial_i l_e/g_e .
\]
The last term accounts for nonlinear lengths in Cartesian coordinates. For each triangle use its cross-product normal to differentiate its area and its oriented triple product to differentiate its volume twice. The interval implementation proves \(R^\mathsf{T} R>0\) and \((3/8)R^\mathsf{T}R-P>0\) by symmetric elimination. All thirty pivots in each calculation have strictly positive lower endpoints. The smallest lower endpoints exceed 7.992 and 0.4715, respectively, in the registered gauge. Each matrix bound has integer endpoints divided by \(2^{160}\). The positive log field is enclosed by its positive atanh series and a geometric bound on the remainder. [Arithmetic and pivots](certificate.py) · [Exact receipt](certificate.json)

For completeness the word entropy contributes \(-\sum_z h_z^2/p_0(z)\). Its part required by an edge change \(dm\) is \(-dm^\mathsf{T}C^{-1}dm\), with \(C=\operatorname{Cov}(X)\), by orthogonally projecting the score \(h_z/p_0(z)\) on the centered edge products. The 30 distinct Walsh products are independent modulo constants at full support. Their covariance has largest eigenvalue at most \((1+\rho)^2\). On the independent dimers different matched products have zero covariance. A cross-edge product can correlate only with edges linking the same two dimers. Besides its diagonal variance there are at most two correlations \(\rho\) and one \(\rho^2\). This bounds every absolute row sum.

Consequently every second variation of \(\Phi=S+\eta A-\mu V\) is bounded above by
\[
 -\frac{24341}{42632}\|dm\|^2-\|h_\perp/p_0\|_{p_0}^2.
\]
The second term is strictly negative in every nonzero direction along a fiber of fixed edge means. The finite smooth full-support chart has a strictly negative definite Hessian and vanishing first derivative, so Taylor's theorem yields a strict local maximum on the entire simplex. The fixed-volume path inherits the saturated ceiling \(S+\eta A\le \Phi(p_0)+\mu V\). Gravity Theorem 2.1 gives stationarity and Theorem 2.2 gives the sign of the area response. The interval matrix proof and smooth finite Hessian argument supply the physical chart assumptions to the Lean implication. [Lean bridge](Conditioned.lean) · [Published theorem identities](../../paper-theorems.json)

## Measurement uncertainty

The complete direct-start scan retains a twelve-bit word and both native three-sign observations on each of the six seams for each of 262,144 fair starts. The independent large banks sample sufficient statistics of the native likelihoods. Each of 13 cohorts has \(2^{46}\) full words and \(2^{48}\) elapsed launches on each seam. This includes operator-prepared held perturbations with specified, normalized word populations. Geometric and binomial draws aggregate the complete comparison process at its first activation, including all failures and successes and independent clock ticks. Ranging and entropy have separately seeded acquisition streams. Finite changes keep the actual prepared volume constant by a uniform final rescaling. A mesh fit to the measured lengths provides a separate volume estimate. For its uncertainty, enclose all thirty squared lengths within their simultaneous clock bounds. Around each measured mesh, certify the residual of a rational approximate inverse of the squared-length Jacobian. Within a Cartesian coordinate box of radius r the squared-length remainder is at most 12r² with Lipschitz constant 24r. The inverse-map contraction places every nearby compatible mesh in that box. The oriented triple-product expression for volume bounds the remaining quadratic and cubic terms. The largest held per-volume uncertainty is 0.00004484 in cubed reference-tick lengths. [Interval inverse and propagated volume](volume.py)

All reported probability and material intervals share at least 99% coverage under the registered independent preparations. For bounded frequencies use Hoeffding. For a waiting-time clock with booking probability at least 1/4 use a two-sided Bernstein bound with scale 4 and variance proxy 64. The tick count is no larger than its geometric waiting time, whose raw moment of order k is at most \(k!4^k\). Centering adds at most a factor two in this bound. For full-word entropy use Hoeffding on the log score, simultaneous relative binomial bounds on every category, and \(D(\hat p\|p)\le\sum(\hat p-p)^2/p\). Area errors use the Heron gradient bounded over the measured side intervals, and the ordinary source and clock errors propagate through the complete price formula. Fewer than 100,000 separate two-sided tails use exponent 22, giving familywise error below 0.01. Finite Hessian certification uses deterministic arithmetic. [Offline replay and confidence formulas](check.py)

## Reproduction

From this directory, run the following commands. The first two use standard Python only. The remaining three use the RER scientific environment and regenerate the two prospective grids and native sign/clock banks. The exact carrier and candidate hashes are stored with the native labeling. The RER checkout and neighboring geometric-source hashes are recorded in the verification receipt. The archive contains compressed raw records of the direct starts and sufficient statistics of all larger banks. [Input fingerprints](cell.json) · [Verification](verification.json)

~~~sh
python3 -I -B certificate.py
python3 -I -B check.py
OPENBLAS_NUM_THREADS=1 ../../../../../../../.venv/bin/python -B scan.py
OPENBLAS_NUM_THREADS=1 ../../../../../../../.venv/bin/python -B polar_scan.py
OPENBLAS_NUM_THREADS=1 ../../../../../../../.venv/bin/python -B acquire.py
~~~

From the RER root the frozen Lean bridge compiles with its pinned toolchain.

~~~sh
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/conditioned_equilibrium/Conditioned.lean)
~~~
