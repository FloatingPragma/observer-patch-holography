# How much does the rim lose when the centre gains information?

**A spatial rim can lose shared information even when its own readings stay unchanged.** On ten interior faces the entropy of the electric reports rises by 0.25889 nats per unit change in pulse probability. The first separated ring loses 0.00033 nats of mutual information with them. Even giving the outside readers all unchanged reports of this kind cannot balance the increase. Allowing conjugate measurements gives a larger effect and a different answer.

There is also a positive calibration. An observer who extends the time available for reading the pulse can recover its energy and second moment. The two-sided gain has precisely the paired energy coefficient of the interior reading once both clocks are calibrated. That identity alone does not turn the extra time into proper area.

[Spatial readout](spatial.py) · [Simulated means](spatial.json) · [Extending the clock](gain.py) · [Interval results](readings.json) · [Finite identities in Lean](Rim.lean) · [Spatial checks](test_spatial.py) · [Clock checks](test_gain.py)

## Ten faces and two outside readers

Use the [two-face magnetic pulse](../../source/diamond/line/pulse.py) with $f(t)=(1-t^2)_+^4$ and two field comparisons per unit of scaled time. With probability $1-p$ prepare the c5 blank and with probabilities $p/2$ each give opposite Weyl displacements. Discard the choice. The following slopes are right derivatives at $p=0$. This changes the **mixture** of preparations. A coherent change of a field drive, as in the [earlier quantum bound](../QUANTUM.md), has a different tangent.

Write $L=C^\top C$ for the triangular face Laplacian, $h=1/3$, $\kappa=18$, $\Omega=\sqrt{L(1-L/36)}$. The regular chart's commuting electric quadratures and their magnetic partners are
$$
 P=(C^\top E-hL\Phi/2)/\kappa,\qquad X=\Phi/\kappa.
$$
Their commutator divided by $i$ is $L/18$ in order $P,X$. The c5 symmetrized covariances are $L\Omega/36$, $L/(36\Omega)$ and zero across the two arms, with the constant mode omitted. Each $P$ measurement uses a centred electric curl, with the local field-step correction included. The conjugate measurements require fresh copies.

Let $v$ give unit weights on two adjacent faces. The even pulse at steps $-1,0,1$ is exactly the displacement generated at the midpoint by $d^\top X$, where
$$
 d=(209/128-9L/256)v/\sqrt2.
$$
Indeed the sum of the two neighbouring times is $(2-L/9)X$ by the field recurrence. The shift is $\pm Ld/18$ in $P$ and zero in $X$. It is divergence free. Its isolated work in the [scaled field convention](../../source/diamond/line/pulse.py) is $2d^\top Ld/108=0.18397494$.

A pools the ten faces within one step of either starting face. B takes the ring at distance 3, or both rings at 3 and 4. The one-step gap makes their algebras commute. The intervention is inside A, so all B statistics remain unchanged. This still leaves a discriminating test of the **joint** reading. Write $S'$ for an entropy slope. The loss of mutual information is $S'_{AB}-S'_A$. The sign follows independently from the random unitary on A.

| Record, period 256 | Interior increase | Loss with one ring | Loss with two rings |
|---|---:|---:|---:|
| Commuting $P$ | 0.258887 | 0.000330 | 0.000636 |
| Canonical pairs | 1.518589 | 0.258904 | 0.587971 |

For a Gaussian blank with restricted covariance $V$ and shift $z$, the classical reading gives $z^\top V^{-1}z/2$. The conditional variance for predicting A given B independently gives the joint answer. In the canonical calculation restrict the commutator and covariances **before** inversion. Bring each pair to a thermal normal form with common variance $\nu>1/2$. A shift $w$ in its two coordinates contributes $|w|^2\log[(\nu+1/2)/(\nu-1/2)]/2$. Each pure displacement leaves its arm entropy unchanged. The mixture derivative is the mean relative entropy of those arms against the blank. Indeed the information about the three-valued preparation label is bounded above by $p$ times that mean by the relative entropy chain rule. Restricting the information sum to the two displaced arms and using lower semicontinuity against the converging mixture gives the same lower limit after division by $p$. The inference uses calibrated means on separate copies for the two conjugates.

### A bound for any unchanged exterior curl reports

Write $D_0=d^\top d=8731/4096$, $D_1=d^\top Ld=651077/65536$. The four products $v^\top L^jv$ for $j=0,1,2,3$ are $2,10,64,450$. Let $A_*$ denote the relative entropy of either sign against the blank using **every** $P$, and $A_0$ the value using only $d^\top P$ at the centre. The spectrum $0\le L\le9$ gives
$$
 A_* =d^\top L\Omega^+d/18\le 2\sqrt{D_0 D_1}/(18\sqrt3),
 \qquad A_0=\frac{D_1^2}{18 d^\top L\Omega d}
 \ge\frac{D_1}{18(3\sqrt3/2)}.
$$
The plus denotes the inverse off the constant mode. The first inequality uses Cauchy–Schwarz. Therefore $A_*/A_0\le3\sqrt{D_0/D_1}<1.39$. This uses local products and a spectral bound, independent of the numerical period on the regular lattice without wrap on these products.

The joint information about the pulse label cannot exceed that in every curl report, even after a fixed randomized processing. For any exterior formed from individually unchanged $P$ reports the pulse label is independent of that exterior. Given the label the centre reports are only translated, leaving the mutual information unchanged. Thus the shared loss is the added information about the label. It is at most $A_*-S'_A <0.39 S'_A$ per unit probability. This excludes a one-for-one trade with this spatial reading. No such bound is asserted for arbitrary canonical detectors. The two period checks are numerical diagnostics, without a certified infinite-chart or shot-noise error.

## What extending the recording time buys

Use the same magnetic line in its scaling limit. The independent test uses the smoother power 7 pulse supported in $[-1,1]$ for numerical integration. Let $R$ denote an interval **half-duration**, in scaled comparison times. The central reader uses $[-R,R]$. Two other readers on matched copies extend it either to the left or to the right by $2uR$, $u>0$. All have access to the same preparation. This is an inclusion of record algebras. Two disjoint temporal segments do not define a spatial split. In fact the line commutator away from coincidence is $4i\alpha/(t-t')^3$ with $\alpha=\sqrt3/(8\pi)$.

Let $S$ denote the central distinguishability slope and $L_-,L_+$ the two gains above $S$. The [magnetic interval calculation](../../source/diamond/NOTE.md) sets the blank clock. For an interval of half-duration $r$ centred on $z$, use $s=2\operatorname{atanh}[(t-z)/r]$, $\xi=dt/ds$, $g(s)=f(t(s))/\sqrt\xi$. The numerical comparison integrates
$$
 2\pi\alpha\int_0^\infty \nu(\nu^2+1/4)\tanh(\pi\nu)|\widehat g(\nu)|^2d\nu .
$$
Use the line modular law $\pi[rE-(I-2zM+z^2E)/r]$ with energy $E$, first and second moments $M,I$ in these time units. Substitution of the three intervals gives
$$
 S=\pi(RE-I/R),\quad
 L_-+L_+=\frac{2u}{1+u}\pi(RE+I/R),\qquad
 L_+-L_-=\frac{4u}{1+u}\pi M .
$$
No radius dependence of the pulse is used. For $u=1$ the sum is already $R\partial_R S$. Taking $u=1/2$ or 2 changes its paired coefficient to $2/3$ or $4/3$ of the central coefficient.

On blank copies the clock at $t=0$ reads $\xi_0=R/2$ and either extended clock reads $\xi_1=(1+2u)R/[2(1+u)]$. Express the combined gain in central clock units by multiplying by $\xi_0/[2(\xi_1-\xi_0)]$. Call the result $G$. Then
$$
 E=(S+G)/(2\pi R),\qquad I=R(G-S)/(2\pi).
$$
The nine combinations $R=2,4,6$ and $u=1/2,1,2$ recover $E=3.40297054$ and $I=0.48613865$. An ordinary time Fourier integral and the independent field formula agree. Moving the pulse to $t=3/8$ changes the recovered first moment to $3E/8$ and adds $9E/64$ to the second. These are continuum quadratures, with code tests at two orders and cutoffs.

The paired quotient of $S-G$ is zero, since $R(S-G)=-2\pi I$ at **every** width. Its individual values need not be zero. [Lean](Rim.lean) checks this finite implication and the spatial ratio bound. Neither the measurement nor the algebra supplies a fixed proper volume or a spatial area cost. The energy is independently normalized on the field clock. Identifying that clock and this stress with the physical regions of the Einstein theorem remains open.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.rim
d=${m//.//}
python3 -B -W error -m "$m.gain" --verify
python3 -B -W error -m "$m.spatial" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "$d"
f="$PWD/$d/Rim.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
