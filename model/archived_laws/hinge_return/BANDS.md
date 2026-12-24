# Does the extra oscillation supply a rest frequency?

**2a · OPH-11.** On the [Level 5 Hinge Return measurements](RATES.md) one repair per home produces an oscillation with cosine $-3/4$. The frequency can be read from four local comparisons in the prepared region. Its continuation in the regular field splits linearly. A different band does have a smooth minimum. Its curvature disagrees with using the same speed as the low-frequency signal in a specific common dispersion law. The final law remains open.

The question here is limited to the measured mean channel near the carrier $K$. Use a common spatial scale and the principal frequency measured per incoming triple. Suppose observers describe one gapless signal and one candidate massive signal by

$$
\omega_{\rm signal}^2=v^2 p^2+o(p^2),\qquad
\omega_{\rm candidate}^2=\omega_*^2+v^2 p^2+o(p^2),\quad\omega_*>0 .
$$

This is a test of that comparison. OPH need not choose these variables. A nonzero frequency by itself does not establish a particle. Propagation, repeated preparations, identity between observers, stability, charge, spin, statistics and a physical calibration are separate questions.

## A constraint on whole families of local rules

Keep the signed three-lane delivery and the same regular patch. Allow any uniform, linear, time-independent local response with finitely many internal coordinates. Suppose its external response commutes with **all** lane permutations. At a temporal factor $\lambda=e^{i\omega}$ away from isolated internal resonances, eliminating the retained coordinates gives a rational matrix on the incoming triple. Permutation symmetry forces constant diagonal and constant off-diagonal entries. Thus the outgoing entries before the signs have the form

$$
y_i=\alpha(\lambda)x_i+P(\lambda)S,\qquad S=\sum_i x_i .
$$

This argument also allows internal coordinates permuted with the lanes. For an incoming word from $g$ to $h$, $\lambda x_{hg}=A_{hg} y_{gh}$. Use $A_{hg}A_{gh}=-1$ to eliminate the reverse word and sum over neighbours. Then

$$
(\lambda^2+\alpha^2+3\alpha P)S=\lambda P A S.
$$

On a propagating branch with a visible sum and $A$ eigenvalue $\pm i a$, the rational function

$$
R(\lambda)=\frac{\lambda^2+\alpha^2+3\alpha P}{\lambda P}
$$

must equal $\pm ia$. If $P$ vanishes identically, each paired link evolves on its own and there is no such propagating sum. A flat local resonance at an isolated frequency would also be a different claim.

At the zero of the regular field $a^2=3-\sqrt{6-s(k)}$ grows quadratically with distance from $K$. The Hessian is positive definite. Suppose a visible dispersing branch there approached a rest frequency with $\omega-\omega_*=o(a)$. The rational function must have finite limit zero there. Cancel any removable factors. Analyticity gives $R(e^{i\omega})=O(|\omega-\omega_*|)=o(a)$, contradicting $|R|=a$. Thus **increasing the amount of symmetric local memory alone cannot produce such a smooth rest branch at this zero**. This exclusion leaves other carriers, other observables, nonuniform cells, nonlinear dynamics and local comparisons sensitive to cyclic order available. No assumption of continuous rotational symmetry went into the lane argument.

For Hinge Return $\alpha=-1$ and $P=2(1+z)/(q+(6-q)z)$ at $z=\lambda^{-1}$. This recovers the [observed transfer](RATES.md) by a second elimination. For $q=4$ the two continuations of the new oscillation have opposite first derivatives of magnitude $1/7$ in $a$. The measured signed moment gives the squared value $1/49$.

## Check the other spatial branch on the same records

The other branch at $K$ has $x=6-a^2$. The preceding argument leaves it open. Use $p^2=a^2$ for both branches. A common linear change of spatial units multiplies both quadratic coefficients by the same factor. From the transfer denominator, for $c=\cos\omega$,

$$
x=\Phi_q(c)=\frac{(1-c)(3+qc)^2}{1+c}.
$$

At $x=6$ the root in $-3/q<c<0$ gives a **smooth nonzero minimum**. On this interval $\Phi_q$ increases from zero to nine for $q=3,4$, since its derivative has the sign of $q-3-qc-qc^2$. The positive root and, for $q=4$, the root below $-3/q$ give maxima of the principal frequency. In the first interval the positive-root crossing of six is on the decreasing side since $\Phi_q(0)=9$ and the derivative changes sign at most once there. Below $-3/q$ both positive factors decrease. For $q=3$ cancel $1+c$ before testing the endpoint.

These roots appear in the sum response. In the [generating function](RATES.md) simultaneous cancellation of $3D+12z^2(1+z)$ and $D^2+24z^2(1+z)^2$ away from $z=-1$ would require $z^2=-3/2$, impossible at unit modulus. The factor $L$ has no unit zero except the already cancelled case $q=3,z=-1$. The complementary tensor in the [follow-up replay](rate_trial.py) checks the first derivative at six on the same records as the original test.

Writing $c_*$ for this middle root, the coefficient of $p^2$ in the squared principal frequency is

$$
V^2=\frac{2\arccos(c_*)}{\sqrt{1-c_*^2}\,\Phi_q'(c_*)}.
$$

For $q=3$, $c_*=-1/\sqrt3$ and $\Phi'_3(c_*)<18$. Hence $V^2>\pi/18>1/9$. For $q=4$ the root lies between $-1/3$ and $-3/10$ by direct substitution. At this root

$$
0<\Phi'_4(c_*)=12\left(\frac4{3+4c_*}-\frac1{1-c_*^2}\right)<144/5 .
$$

Thus $V^2>5\pi/144>4/49$. In each case it exceeds the measured squared slope at zero. This comparison uses analytic continuation of the finite regular-patch calculation. The sphere data test the finite coefficients, including the two tensors. They cannot establish infinite persistence or a limiting continuum on their own.

Neither branch in this test supplies the proposed common-speed rest relation. Calling one of these frequencies an electron mass would require additional evidence even if it passed. A change of local symmetry is worth testing only if it preserves the measured gapless signal and gives an independent prediction for the new branch.
