# Which part of a tide survives a changing ruler?

**2a and 2b · Conditional instrument for the [three observers](COMMON.md).**
O, B and C can compare unequal stretching in three directions even if
their rulers change between every pair of readings. To compare the
**sum** of the three accelerations they need one further number per
observer. It compares the shapes of two intervals on that observer's
own clock. No absolute period or agreement about simultaneity enters.

This is a deduction and a set of synthetic controls. The repair records
have yet to supply free relative motion and a phase pilot on these same
preparations. Payment counts alone do not meet the hypotheses.

## Six probes, two local readings

Each observer releases two triads about its freely falling reference.
In the proposed 3+1D description let $T$ denote elapsed proper time on
that observer's clock. Use a parallel frame and the linear relative
motion equation $Y''=-E(T)Y$. One triad starts at independent separations
$A$ with zero relative velocity. The other starts at the reference
with independent relative velocities $B$. The matrices of their
separations are $C(T)A$ and $S(T)B$ where

$$
 C(0)=I,\quad C'(0)=0,\qquad S(0)=0,\quad S'(0)=I .
$$

At two advances $h,2h$ of an unwrapped pilot phase in radians, measure
both triads together. The phase starts at release, with positive initial
rate $\omega$. Use any nonsingular linear readout $L$ common to both
triads at each reading. It may drift, shear, rotate or differ between
preparations. Keep the probe labels fixed. Before a singularity form

$$
 X(\phi)=(LCA)^{-1}(LSB)=A^{-1}C^{-1}SB,\qquad
 F=X(2h)X(h)^{-1}.
$$

The entire readout $L$ cancels at each event. The velocities $B$ cancel
between readings. The initial separation basis $A$ acts by similarity.
This costs a second set of freely moving probes and assumes joint,
linear measurements on the two sets.

## Shape without a duration calibration

For smooth readings near release,
$C=I-ET^2/2+O(T^3)$ and $S=TI-ET^3/6+O(T^4)$ with $E=E(0)$.
Thus $C^{-1}S=T(I+ET^2/3+O(T^3))$. Write $t_j=T(jh)$.
The factor $t_2/t_1$ in $F$ drops out on normalizing by its mean
eigenvalue, while $t_2^2-t_1^2=3h^2/\omega^2+O(h^3)$. Consequently

$$
 H(h)=\frac{3F}{\operatorname{tr}F},\qquad
 \lim_{h\to0}\frac{H(h)-I}{h^2}
 = A^{-1}\frac{E-\operatorname{tr}(E)I/3}{\omega^2}A .
$$

The eigenvalues need no knowledge of $A$. Comparing a specified direction
still needs the direction identified in the launch basis. With a bound
$N$ on the norm of the third derivative of the smoothly extended $H$
on $[0,h]$, the matrix error in that basis is at most $Nh/6$ plus
the readout error in $H$ divided by $h^2$. Conditioning of the inverses
belongs in that error. A finite sample alone supplies no derivative bound.

For example, a spherical vacuum account predicting $E$ with eigenvalues
$(-2a,a,a)$ predicts this same pattern divided by $\omega^2$. In the
[static spherical comparison](../clock/SHELLS.md) at release from rest,
$a=M/r^3$ in length units. This tests differential stretching. Inferring
an inverse-square acceleration or its strength also needs the spherical
account, a mass and calibrated radii.

## A single extra comparison for the trace

Use the [quiet and illuminated preparations](COMMON.md#one-matched-event-and-two-preparations)
with indices $-,+$. Put $V=|\det X|$. Read

$$
 R=\frac{V_+(2h)/V_+(h)}{V_-(2h)/V_-(h)},\qquad
 \chi=\frac{t_{2,+}/t_{1,+}}{t_{2,-}/t_{1,-}},\qquad
 \widehat Z=\frac{\log R-3\log\chi}{h^2}.
$$

Each elapsed ratio can use a different constant clock unit. The only
clock input here is the **double ratio** $\chi$, or a bound on it.
It equals one if the two local elapsed-time functions of phase are
proportional. That requires a check. Doubling phase alone is insufficient.

Indeed $\log(V/T^3)$ equals a constant plus
$\operatorname{tr}(E)T^2/3+O(T^3)$. Let $g$ be the illuminated value
minus the quiet value of this function of phase. Then $g'(0)=0$,
$g''(0)=2Z/3$, where $Z=\Delta(\operatorname{tr}E/\omega^2)$.
The corrected numerator is $g(2h)-g(h)$. If $|g'''|\le M_3$ on
$[0,2h]$, integrate the derivative remainder $M_3\phi^2/2$ from $h$
to $2h$. For errors at most $\epsilon_R,\epsilon_\chi$ in the two
logs this gives

$$
 |\widehat Z-Z|\le \frac76 M_3 h+
 \frac{\epsilon_R+3\epsilon_\chi}{h^2}.
$$

Include sampling, phase, finite launch and detector errors in these
bounds. A cubic attains the derivative coefficient. Under the independent
null stress and Einstein hypotheses of the [common test](COMMON.md),
$Z=\kappa\rho$. Intersect O's and B's intervals and reserve C. An
independent field interval is necessary to test the absolute coupling.

**Why keep the clock comparison?** Take a flat account with $T=\phi$,
$A=B=L=I$. Compare $E=I$, $T=\arctan\phi$ and
$L=\sqrt{1+\phi^2}\,I$. Then $C=\cos(T)I$ and $S=\sin(T)I$.
Both accounts give the complete measured matrices $I,\phi I$ at every
phase and the same initial frequency. Their normalized traces are 0
and 3. Their elapsed ratios differ. This example diagnoses the ambiguity
of the instrument without a clock comparison. It does not impose the
beam's stress relation on the rival.

## A held reading with changing rulers

Run **python3 -IBS triads.py** for [exact rational controls](triads.py).
Use $h=1/10$, frequencies $1,2,3$ and
$T=\phi(1+d\phi)/\omega$. Choose $d=-1/2$ in the quiet run,
$d=\omega/2$ in the illuminated run. In a principal frame use
$C^{-1}S=T\,\mathrm{diag}(1+b\phi^2,1,1)$, with $b=0$ and $2/3$.
These ratios describe genuine local Jacobi equations. For a diagonal
entry $f(T)$ take $C_i=1/\sqrt{f'}$, $S_i=f C_i$. Then
$C_i S_i'-S_i C_i'=1$, so both obey the same equation with
$E_i=-C_i''/C_i$. Here $f'(0)=1$ and $f''(0)=0$.
Only the transverse entry contributes at release, giving $Z=3b$.

Here $g$ is a constant plus $\log(1+b\phi^2)$, hence
$M_3\le24 b^2 h$ on the stated interval. Allow log errors of
$1/50000$ and $1/100000$ respectively. O and B predict a common
value in **[1.8377, 2.0969]**. C passes despite having different raw
volume and clock ratios. A competing response with the same initial
**unnormalized** tide as O uses $b=2/(3\omega^2)$ at C and allows
only **[0.0923, 0.3513]**.

**Predict C's raw reading.** With only C's clock comparison
$\chi_C=247/207$, widen the O and B interval by C's error bound
on both sides. Multiply by $h^2$ to get $[l,u]$ for
$\log(R_C/\chi_C^3)$. Here $0<l<u<1$, so
$\chi_C^3[1+l,1/(1-u)]$ encloses C's measured ratio.
The prediction is **[1.7279, 1.7377]**. Unmasking gives **1.7327**.
The rival gives **1.7027** with exactly the same clock comparison.
Intervals are rounded outwards. The controls exercise the instrument,
without establishing a common field solution or a microscopic law of
free motion.
