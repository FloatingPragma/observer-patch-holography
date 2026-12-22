# What changes when the clocks slow?

Duet Rate gives an exact relation between three readings in a finite experiment. **The same coefficient controls the spatial response and the resting term when written in local clock units. An exact common rescaling of the phase clocks still fails.** This is a calculation on the [experimental law](README.md). The final law remains open.

## 1 · Substrate

Each home has $a_i$ spare reserve halves after debit and incident work $w_i=\sum_{e\sim i} e^2$. The new offer uses the mean of those two amounts as its extra price. On the hand level with score $g$ the ready probability is

$$
p_i(g)=\exp[(2g-6)/32]r_i,\qquad
r_i=\exp[-(a_i+w_i)/64].
$$

For the **same hand level**, the blank comparison therefore removes the calibration. The two upper levels have equal scores. The preparation and subsequent face and reserve comparisons preserve this sector, so the rate conversion needs no access to the ray. A mixture outside this sector would require a separate calibration. The change fixes the [price mismatch](../duet_paid/METER.md#2b--observer-comparison) by design.

Let $P$ average the three neighbours on the published contact book, $L=I-P$ and $R=\operatorname{diag}(r_i)$. Use $S$ for the exchange of slots and $V$ for the local positive directions. One operation is $U=S(2VV^*-I)$. Write $C=\sin\alpha(14)$ with $\alpha(q)=\arcsin\exp[(3+\sqrt5-q)/64]$. This is a supplied contact calibration. For split $s$ the contact probability $h_i$ and odd idle probability $b_i$ on the first operation satisfy

$$
h_i=(C r_i/16)^2,\quad b_i=h_i\mu_s^2/4,\quad
\mu_s=\frac{2}{C}\sin\left(\frac{\alpha(14-s)-\alpha(14+s)}2\right).
$$

All three settings have the same $h_i$. These relations follow by taking the norm of the difference of the two readiness vectors in [the local reflection](../duet_paid/release.py). The split is supplied. Showing how to measure its coefficient does not derive a spectrum of species.

## 2a · Observer measurements and effective fields

### A reading at one home

The launch $V e_i$ is unchanged by the first reflection. The exchange moves exactly the three outgoing slots to the neighbours. The odd idle slot stays home with reversed sign. Therefore among all odd idle readings and crossings, the probability of an odd reading is

$$
p=\frac{b_i}{h_i+b_i}=\frac{\mu_s^2}{4+\mu_s^2}.
$$

Condition on the total of these two counts. At fixed setting their split is binomial even when $r_i$ varies between homes, since every selected reading has the same conditional probability. The sample size is fixed before inspecting any answers. The even idle readings determine how much information remains. An empty selection says nothing. The inverse $2\sqrt{p/(1-p)}$ uses no clock, source address, switch price or assumed energy unit.

### What follows for a later reading?

Let $x_j=V^*U^jVf$ for any prepared address amplitudes $f$. No detector interrupts the flight. Put $D=V^*SV$. Then $x_0=f$, $x_1=Df$, and $x_{j+1}=2Dx_j-x_{j-1}$ by the two involutions. The diagonal of $D$ is $1-h_i-2b_i$ and the neighbour entry is $\sqrt{h_i h_k}/3$. Direct substitution gives

$$
x_{j+1}-2x_j+x_{j-1}=-A_s x_j,\qquad
A_s=2(I-D)=(C/16)^2 R(2L+\mu_s^2 I)R .
$$

In $y_j=R x_j$ the left hand second difference divided at home $i$ by $r_i^2$ equals $-(C/16)^2[(2L+\mu_s^2 I)y_j]_i$. The division uses a fixed local rate during a flight. It supplies no duration for transport of a clock between homes. The index $j$ counts operations in the supplied apparatus. The prediction observable is the address at capture. Both [solvers](measure.py) include the amplitudes outside the positive subspace before forming those address probabilities.

For uniform $r$ and an eigenvalue $\lambda$ of $P$, put $k^2=2(1-\lambda)$. An angle $\omega$ per operation has finite difference frequency $\epsilon=32\sin(\omega/2)$. The relation becomes

$$
\epsilon^2=r^2 C^2(k^2+\mu_s^2).
$$

Thus $\mu_s$ is the ratio of the rest term to the spatial coefficient in these units. The finite change $\epsilon(k)-\epsilon(0)=r^2 C^2 k^2/(\epsilon(k)+\epsilon(0))$ for $k\ne0$ fixes the response without any low-momentum extrapolation. Here $k$ labels a graph band. There is no independent momentum impulse or measurement of inertial recoil.

## 2b · Observer comparison

### The local source response

Change one rate $r_i$ by a factor $e^u$ at fixed split. Let $E_i$ project onto address $i$. Then $A_s'(0)=E_iA_s+A_sE_i$. For a simple positive eigenvalue $\eta$ with unit eigenvector $f$, differentiating $A_sf=\eta f$ and multiplying by $f^*$ gives $\eta'=2\eta|f_i|^2$. Since $\epsilon=16\sqrt\eta$,

$$
\frac{\partial\log\epsilon}{\partial\log r_i}=|f_i|^2 .
$$

The weights sum to one. This formula applies to the calculated eigenvector of the projected operator. Its entries are not the probabilities of observing a particular receiver in a general launch.

There is also a finite statement without a simplicity assumption. Up to the constant $(C/16)^2$, the ordered eigenvalues have the min-max quotients

$$
\frac{z^*(2L+\mu_s^2 I)z}{\sum_i |z_i|^2/r_i^2}.
$$

This follows by the invertible substitution $z=Rf$. Adding local work decreases the affected $r_i$, so no ordered eigenvalue can increase. If the largest added post anywhere is $d$ and no post decreases, every positive ordered frequency remains between $e^{-d/64}$ times its former value and that former value. At split zero $R^{-1}{\bf 1}$ is an exact null vector for every profile. These are comparisons of static profiles. Moving a half between homes has changes of both signs.

The same contact law describes a medium with position-dependent response. It predicts all of these readings with no additional geometry. The clocks and flights therefore do not distinguish this alternative from interpreting $r$ as a gravitational lapse. Moreover, changing the split at fixed debit leaves every clock price during the flight unchanged. Even a signal with a larger measured rest term sources no additional price at launch. A different capture can change subsequent prices. Distinguishing attraction from that transfer would require an independent motion or return comparison.

### Why exact proper time is still open

Suppose one additive conversion of operation count gave the same frequency ratio for both phase clocks under a uniform change from 1 to $r$, with $0<r<1$. At rest the angular ratio would have to be

$$
F_r(x)=\frac{\arcsin(rx)}{\arcsin(x)},\qquad x=C\mu_s/32 .
$$

For $0<x<1$ the logarithmic derivative of $\arcsin(x)$ with respect to $x$ on logarithmic axes is $\tan(t)/t$ with $t=\arcsin(x)$. This increases strictly because $t-\sin(t)\cos(t)>0$. The logarithmic derivative of $F_r$ is therefore negative. Distinct positive splits cannot share the same ratio. For a uniform extra post of sixteen, the two ratios are about 0.77879816 and 0.77878667. The ready ratio is 0.77880078.

This is an exact obstruction for these phase instruments and a common linear scaling. The difference is below the resolution of the present clock survey. A nonlinear frequency calibration is possible. Its success on stationary readings would still leave open what a moving clock accumulates between independently matched events.
