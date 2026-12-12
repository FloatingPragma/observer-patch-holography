# Which currents can the signed pulses distinguish?

An observer compares a port pulse with idle on the five single levels, the weak double and a vacancy. Even exact agreement on **every word** of the signed material pulses and vertex turns leaves an ambiguity in the charge inferred from those pulses. For example, two generators give identical pulse matrices and predict colour responses of $e/3$ and $37e/147$ under the same weak calibration. A transfer into a vacancy distinguishes them.

The [Reciprocal Seam specification](../../../../SPEC.md#material-repair-and-booked-measurements) fixes the generator for all settings and fixes the electric shifts. Only the first response is its prediction. The alternatives below change the law to test which observations force its choice. This is a finite algebra calculation with no simulation inputs.

## Identical material measurements

Write $H_p=P_p\oplus(-Q_p)$ at port $p$, with the two rank-one projectors of the [gauge construction](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L302). Let $C,W$ project onto the three colour and two weak levels. For integers $n\ge0$, $m\ge1$ put

$$
r=12m(2n+1),\quad s=12m(3n+2),\quad
H'_p=H_p+rC-sW,\quad
a=1+3r,\quad b=1+2s .
$$

The block shifts commute with every port. At either sign of $t=\pi/6$ they exponentiate to identity. The vacant response is unchanged and the double uses the determinant of the same weak matrix. The opposite shifts cancel in every paired vertex turn $U_{\bar p}(-2\pi/5)U_p(2\pi/5)$, where $U_p(t)=\exp(itH_p)$. For individually selectable fifth turns, agreement requires $5\mid m$, since $3(2n+1)-2(3n+2)=-1$. Choosing $n=0,m=5$ gives $q/e=181/723$ below. Equality of the matrices implies agreement under composition, coherent controls, reference comparisons and adaptive material measurements using these gates. It says nothing about the accompanying electric writes.

The rank also agrees. The twelve original generators have Gram entries $2$ on the diagonal, zero at the antipode and $4/5$ elsewhere. For different axes the two projector overlaps sum to $(1+u)^2/4+(1-u)/2=4/5$ with $u=\pm1/\sqrt5$. Every entry gains the same $2(r+s)+3r^2+2s^2$. Thus the eleven independent differences span the same traceless simple blocks, and all commutators and proper rotation conjugations agree. The mean

$$
\overline H'= (a/3)C-(b/2)W
$$

adds a twelfth direction. This checks the local rank and covariance conditions of [A1 and A2](../../../../../../../paper/tex_fragments/PREMISE_BASIS.tex#L32). It makes no claim about an entire federation.

## Weak calibration and the centre

Grant that the electric generator belongs to this span, is scalar on colour and diagonal on weak, and reads $0,-1$ in weak units. The weak difference fixes $T_3=\operatorname{diag}(0,0,0,1/2,-1/2)$ and the weak mean fixes the coefficient of $\overline H'$. Hence

$$
E'=T_3+\overline H'/b,\qquad
q/e=a/(3b)=1/3-4m/b .
$$

The ratio approaches a third for fixed $m$ and increasing $n$. No positive resolution gap follows from these material tests. Since $b-a=12m$ and $a\equiv1\pmod{12m}$, the integers $a,b$ are coprime. The central circle has primitive weights $(2a,-3b)$, because $a$ is prime to three and $b$ is odd. In the cover by the two special unitary groups and this circle, a phase $z$ can be cancelled by the two special blocks precisely when $z^{6a}=z^{6b}=1$. The kernel therefore has order six.

Even adding the [filtered four-step return](../README.md#what-forces-the-relation) gives a connected twelve-dimensional closure in each case. The lower reference gives the determinant pair $(v^{-a},v^b)$ with $v=\exp(i3024/b)$, whose powers are dense on that circle. All filtered returns lie on it. A signed material determinant pair $(w,w^{-1})$ belongs to the circle exactly when $w^{b-a}=1$, by coprimality. This covers the twelfth roots and, when $5\mid m$, the sixtieth roots. The [finite material menus](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L404) supply both special unitary blocks. The embedded circles differ despite matching dimension and kernel order. An unfiltered quadratic self phase belongs to a different test.

## What the charge observers can resolve

Use the three receiving groups and the exterior probe at 7 or 9. Take equal samples of the two [uniform preparations](../../../row_13/uniform_source/README.md). In weak units the three groups and their probe give

$$
X=(2q/e-L_1,2q/e-L_2,2q/e-L_3,-L_4),
$$

where the lower-weak indicators $L$ are uniform on the six words of weight two. The centred **group totals** have covariance $(4I-J)/12$, with $J$ the all-ones matrix. Each lower probability is $1/2$ and each pair probability $1/6$. Changing $q$ only translates these four totals by a constant vector. The individual station products used in the release experiment are a different measurement.

The uncentred comparison $\mathbb E[X_4\sum_i X_i]=1-3q/e$ distinguishes every lift. On the [six-colour, two-double preparation](../../production_current/README.md#what-fixes-the-third-on-this-source) the enclosed charge in weak units is $6q/e-2=-24m/b$. The sum of the local vacancy readings has the opposite sign. Each lifted response fails the complete vacancy comparison even though $2q/e>0$, $2q/e-1<0$ and the core with two upper stocks reads positive. The [five-setting fringe test](../README.md#a-test-with-no-pulse-calibration) also distinguishes the exact ratios since $3q/e=a/b$ is rational and lies strictly between zero and one. Finite counts require the error analysis of that test. Both comparisons use the electric response under examination.

## What would select a unique generator?

A sufficient independent calibration is a bound $\lVert H_p\rVert<6$ on the absolute phase rate per unit setting, for a one-parameter unitary group with the vacuum as a coherent reference. With that bound each eigenphase at $\pi/6$ lies strictly between $-\pi$ and $\pi$. The principal logarithm then determines the entire Hermitian generator, including degenerate eigenspaces. For the specified pulses it gives $H_p$. Alternatively, exact matrices at two nonzero settings of irrational ratio fix every real setting by composition and continuity. Finite precision on two settings alone supplies no such guarantee.

These arguments require absolute phases against the same reference. A material singlet ray permits a common phase. The bound would need a separate measurement or a theorem about the measured service. Inferring it from the declared $P_p-Q_p$ would assume the choice under test. Translating a selected material generator into an electric prediction also requires the same-current premise above. Neither a determination of that premise nor an integrality theorem for freely separated constituents follows from the pulse comparison.

Run `python3 -B check.py` here. The [exact checks](check.py) cover the registered response and 25 lifts, both pulse menus, two failing controls, Gram ranks, central weights, the weak calibration and all six grouped readings.
