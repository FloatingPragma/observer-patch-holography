# Three transverse surveys at one spatial event

[Decoder](planes.py) · [Independent tests](test_planes.py)

**2a · Proposed comparison.** Fix one spatial slice, one matched event $O$, one intervention and one tangent length unit. For example, on the supplied unit round hemisphere take $O=(0,0,0,1)$ and centres
$$
 C_i=(R e_i,\sqrt{1-R^2}),\qquad R=1/16,\quad i=1,2,3 .
$$
The three spheres of angular radius $\arcsin R$ meet at $O$. Their radial lines there are the three coordinate axes. These are proposed settings. The mathematical point $O$ carries no identification with the initial record of observer 0.

Let H (1600534556) compare the same marked length probes before and after the controlled source change. On each plane with orthonormal tangent frame $U_i=(u,v)$ request three log-length derivatives $a,b,c$ along $u,v,(u+v)/\sqrt2$. Keep the probe endpoints and tangent orientations registered across interventions. If $S=\dot g/2$ in a baseline orthonormal frame, these determine
$$
 U_i^\top S U_i=\begin{pmatrix}a&c-(a+b)/2\\ c-(a+b)/2&b\end{pmatrix}.
$$
The identity needs an independent length calibration and control of any motion of the probes. A trace or a single area reading does not give this matrix.

**2b · Lemma.** Three planes with pairwise nonparallel unit normals determine a symmetric spatial strain uniquely, assuming consistent restrictions. A difference invisible on the plane normal to $n$ has quadratic polynomial divisible by $n\cdot z$, by taking that factor as the last coordinate. Two distinct planes therefore leave exactly the multiples of $(n_1 n_2^\top+n_2 n_1^\top)/2$. A third distinct factor cannot divide a nonzero quadratic. The ranks are $3,5,6$, including when the three normals are coplanar. Thus three planes are minimal for unrestricted strain. In orthogonal settings six scalar readings suffice, the three axis slopes and three diagonal slopes. Repeating the axes gives consistency checks.

In particular, if every restriction is isotropic, their values agree on the common lines and $S=hI$ follows. A shear $S_{12}=S_{21}=d$ added to $hI$ preserves both transverse blocks normal to axes 1 and 2. The third diagonal reads $h+d$. This is a test of the equal radial response used in [the fixed-volume inference](SCREEN.md#2b--area-at-fixed-volume). It applies at one event. A region needs the corresponding coverage throughout it.

**Stability.** For the calibrated frames put $A(S)=(U_i^\top S U_i)_i$, $N=(n_1,n_2,n_3)$ and $\rho=\max_{i\ne j}|n_i\cdot n_j|$. In Frobenius norms
$$
 \|A(S)\|^2=3\|S\|^2-2\|SN\|^2+\sum_i(n_i^\top S n_i)^2
 \ge(1-4\rho)\|S\|^2
$$
since $N^\top N$ has largest eigenvalue at most $1+2\rho$. At orthogonality the best lower singular value is one. Suppose the combined block error is at most $\epsilon$ and each calibrated frame differs from the true frame by at most $\delta$ in operator norm, including in-plane registration. Then the map changes by at most $\beta=2\sqrt3\,\delta$. For the least-squares estimate and a positive denominator,
$$
 \|\widehat S-S\|\le
 \frac{\epsilon+\beta\|\widehat S\|}{\sqrt{1-4\rho}-\beta}.
$$
Apply the left inverse to observation error plus frame error on $S$, then use the triangle inequality. If each scalar slope has error at most $e$, $\epsilon=\sqrt{30}\,e$ suffices.

**Evidence boundary.** The [v5 angular detector](LOCAL.md) measures a controlled angular response. The [chord test](../scopes/CHORD.md) calibrates tangent lengths on a launch family. [Different aperture centres](SCREEN.md) share labels when both masks disclose. None of these records identifies three physical tangent restrictions on the same later event of one slice. The [fork chart](CHART.md) matches initial histories and still admits different positions. Matching those probes and their units is the remaining experiment. The tests here use deterministic examples only.

From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor
.venv/bin/python -B -W error -m "$m.planes"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_planes"
~~~
