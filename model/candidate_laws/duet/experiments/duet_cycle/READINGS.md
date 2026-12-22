# What the return probabilities determine

[Duet Cycle](README.md) is a change to Duet Rate. The final law remains open. The proofs below concern the level 0 apparatus, including its supplied stops. They apply to settled upper hands with fixed prices during each release.

## 1 · Substrate

Each home has three contact slots, an even idle slot and an odd idle slot. Let $p_i$ be the chance of a personal ready answer at home $i$. With $a_i$ spare halves and incident sum of squared writings $j_i$, the Rate question gives

$$
p_i=\exp\left((\sqrt5-3)/32-(a_i+j_i)/64\right).
$$

A packet of $w$ halves costs its sender exactly $w$ and credits its receiver exactly $w$. At any possible receiver the log drop of the ready probability upon collection is $\Delta=w/64$. Use the price **after debit and before credit** throughout the release. A zero payment still occupies the memory. The rule has no energy cost for operating the controller itself.

Write $\theta_i=p_i\Delta$, $b_i=\sin^2(\theta_i/2)$ and $h_i=p_i^2\,\mathrm{sinc}(\theta_i)$, where $\mathrm{sinc}(x)=\sin(x)/x$ and $\mathrm{sinc}(0)=1$. Let $v_i$ have positive square roots of the weights

$$
(h_i/3,h_i/3,h_i/3,1-h_i-b_i,b_i).
$$

These weights are nonnegative for $0\le w\le32$. Indeed $p_i^2<0.954$, $0\le\theta_i\le1/2$ and
$h_i+b_i\le0.954(1-\theta_i^2/6+\theta_i^4/120)+\theta_i^2/4<0.978$.
This specifies the apparatus. It does not derive a transition from the OPH axioms alone.

Let $V$ put the amplitude at each home into its own $v_i$. One exchange is $U=S(2VV^*-I)$, where $S$ reverses the contact slots with opposite phases on each pair, keeps the even slot and negates the odd slot. Both factors are unitary involutions. The signed contact average $P$ has entries $e^{it_{ij}}/3$ at neighbours, zero elsewhere, with $t_{ij}=-t_{ji}$. Put $H=\mathrm{diag}(h_i)$. Then

$$
D=V^*SV=\mathrm{diag}(\cos\theta_i)+\sqrt H(P-I)\sqrt H,
\qquad V^*U^n V=T_n(D).
$$

Here $T_n(\cos x)=\cos(nx)$. Indeed $UV=SV$ and $U SV=2SV D-V$. Multiplying the second equality by $U^{n-1}$ and projecting gives the recurrence with initial terms $I,D$. This gives the positive return probabilities. The full detector in the [execution](memory.py) keeps both signs, including the part outside the range of $V$.

## 2a · Observer measurements and effective fields

### What forced the crossing weight?

In the [uniform preparation](PLAN.md) every home has one positive turn, one negative turn and a third contact without a turn. Thus the equal vector is an eigenvector of $I-P$ with eigenvalue $\lambda=2(1-\cos t)/3$. This supplied launch gives

$$
\cos\omega=\cos\theta-h\lambda,\qquad
\Pr(\text{negative at count } n)=\sin^2(n\omega).
$$

The stated twists keep $\cos\omega>0$. Reversing all turns conjugates the experiment. No measured probability here fixes the sense of the phase. The chosen frequency branch is $[0,\pi/2]$. It uses the two-reflection description and the allowed weights.

Use the mean number $p$ of approvals **per independent question** as the local rate per comparison. Assign one such comparison to each exchange in this apparatus. Define $\kappa^2=2\lambda$ and $E=\omega/p$. Require $E(0)=\Delta$ and the same slope of $E^2$ against $\kappa^2$ at zero as the uncharged signal. Set that slope to one. The first requirement fixes $2b=1-\cos(p\Delta)$. For $\Delta>0$ differentiation gives

$$
E''(0)=\frac{h}{p\sin\theta},\qquad
\frac{1}{E''(0)}=\Delta\ \Longleftrightarrow\
h=p^2\frac{\sin\theta}{\theta}.
$$

At zero debit the one-sided slope of $E$ itself is $\sqrt h/p$. The uncharged signal therefore requires $h=p^2$. Within this reflection and choice of units the conditions fix both weights. Equating the log price to a rest frequency and matching the slope are design choices. No extra split labels enter. The independent experimental question is whether the observer can resolve all three readings and reject other weights.

### Where a common conversion fails

Write $s=\kappa^2$. The tangent to $\cos\sqrt{x}$ at $x=\theta^2$ evaluated at $\theta^2+p^2s$ is precisely $\cos\omega$. On $0<x<\pi^2$ the function is strictly convex, since $\sin y-y\cos y>0$ for $y=\sqrt{x}$ in $(0,\pi)$. Hence $E^2>\Delta^2+s$ at every nonzero tested twist. There is also an obstruction to fixing this by relabelling motion once for all prices. Expansion at zero gives

$$
E^2=\Delta^2+s+
\frac{p^2}{4}\frac{1-\theta\cot\theta}{\theta^2}s^2+O(s^3).
$$

At zero debit the last ratio is $1/3$. For $\theta>0$ it exceeds $1/3$, since the derivative of $(1-\theta^2/3)\sin\theta-\theta\cos\theta$ is $\theta(\sin\theta-\theta\cos\theta)/3>0$. Thus even at fixed background a common function of the twist cannot make $E^2-\Delta^2$ identical for the paid and unpaid signals on an interval. This exclusion concerns angular frequencies and this definition of the local clock. A finite difference frequency gives a different reading.

### Can more slots give one exact change of clock rate?

Consider two uniform preparations. At each preparation use any fixed finite memory and a fixed finite sequence of operations per exchange. Allow arbitrary constant local turns and products of the common circuit phase $z=e^{it}$ and its inverse. Let $\omega_1(t)$ and $\omega_2(t)$ be continuous branches of observable beat angles, each coming from an eigenphase or a difference of eigenphases. Suppose one is nonconstant on an interval. If

$$
\omega_2(t)=c+\rho\,\omega_1(t)
$$

throughout that interval, with the first branch nonconstant, **$\rho$ must be rational**. An offset allows the two resting beats to be subtracted first.

To see this, put $u=e^{i\omega_1}$ and $v=e^{i\omega_2}$. The finite matrix entries are Laurent polynomials in $z$. Its characteristic equation shows that each eigenvalue is algebraic over the rational functions of $z$. Phase differences use ratios of nonzero eigenvalues and have the same property. Equivalently they are eigenphases of the unitary acting on density matrices. Work on a subinterval away from branch crossings where the first beat varies. Such a piece exists because after repeated factors are removed, the polynomial for each branch has only finitely many exceptional points on the circle.

There must be a nonzero polynomial relation $F(u,v)=0$ with constant coefficients. Indeed clearing denominators in the first equation makes $z$ algebraic over the rational functions of $u$, since nonconstant $u$ cannot solve a nonzero constant-coefficient polynomial. Adjoining $z$ and then $v$ gives two finite extensions. Hence $v$ is algebraic over the rational functions of $u$. Clear denominators again.

If $\rho$ were irrational, the monomials $u^m v^n$ would give exponentials in $\omega_1$ with distinct frequencies $m+n\rho$ and constant nonzero phase factors. The image of $\omega_1$ contains an interval. Differentiating a vanishing sum of those exponentials from order zero through one less than the number of terms at an interior point gives an invertible Vandermonde system. All coefficients would vanish, a contradiction.

For the two supplied backgrounds the **law** gives $\rho=e^{-16/64}$. This is irrational, since otherwise $e$ would be rational. For completeness, if $e$ had denominator $q\ge2$, multiplying its series by $q!$ would leave a positive integer tail strictly below $\sum_{j\ge1}(q+1)^{-j}=1/q$. No finite sample establishes irrationality. The exact rule therefore excludes a single such rescaling of a varying beat at the **same turns** across these backgrounds, even after changing the finite memory. The direct calculation above gives a separate check on Cycle.

This leaves an exact resting clock possible. It also leaves finite precision agreement, changing the comparison of turns between backgrounds, other dependencies on the control, and scaling limits open. In particular a gravitational clock comparison would have to establish what two experimenters mean by the same physical motion. Identical circuit settings alone cannot do that.

### How strongly does a local change act?

For a simple eigenvalue $\cos\omega$ of $D$ strictly between $-1$ and $1$, let $f$ be a normalized eigenvector. Consider varying just one ready rate while keeping the paid amount fixed. This is a calculation on the law. Differentiating $Df=\cos\omega\, f$ and multiplying by $f^*$ gives

$$
\frac{\partial\log\omega}{\partial\log p_i}=
|f_i|^2
\frac{\theta_i\sin\theta_i+(1+\theta_i\cot\theta_i)(\cos\theta_i-\cos\omega)}
{\omega\sin\omega}.
$$

Use $\theta\cot\theta=1$ at zero. The numerator in the fraction is the tangent of $g(x)=\arccos x\sqrt{1-x^2}$ at $\cos\theta_i$ evaluated at $\cos\omega$. For $x=\cos y$ in the interior, $g''(x)=(\sin y\cos y-y)/\sin^3 y<0$. The fraction is at least one, strictly greater when $\omega\ne\theta_i$. At a uniform positive rest frequency the derivatives sum to one. Away from rest even a common rescaling of the rates generally changes different angular clocks by different factors. An increased local deposit lowers the rate. This sign does not establish attractive motion. The spectral weights are calculated quantities, distinct from the detector frequencies on a particular launch.

## 2b · Observer comparison

### Recovering one deposit without a list of allowed prices

Use the [second preparation](DISTANCE.md). Assume a single stationary deposit, the specified blank contacts, one known extra half at 0 and no other work. Let $p=\exp((\sqrt5-3)/32)$ and $u=p e^{-1/64}$. On an uncharged release from 0, write $B_n=(T_n(D_0))_{00}$ for the baseline amplitude without a deposit. The measurable probability of a positive return to 0 is its square. An added deposit multiplies the local rate at one unknown home by $z=e^{-w/64}$. The following inversion works for a continuous attenuation $0<z<1$ in the response formula. Execution only transfers whole halves.

If the probability at count one changes, the deposit is local and the new amplitude is $1-u^2z^2\ge0$. Otherwise let its contact distance be $r>0$. In a closed walk from 0, a changed contact can first contribute at length $2r$. A changed diagonal at the deposit takes at least $2r+1$ steps. At length $2r$ only a shortest path there and a shortest path back contribute to the difference. Since the leading coefficient of $T_{2r}$ is $2^{2r-1}$, the new amplitude at that count is

$$
B_{2r}+C_r(z^2-1),\qquad
C_r=2^{2r-1}u^2p^{4r-2}(N_r/3^r)^2,
$$

where $N_r$ is the number of shortest paths to that home. The graph gives the following values.

| $r$ | $N_r$ | $B_{2r}$ | $C_r$ |
| --- | --- | --- | --- |
| 1 | 1 | −0.40115 | 0.19577 |
| 2 | 1 | −0.16835 | 0.07908 |
| 3 | 1 | 0.19625 | 0.03195 |
| 4 | 2 | 0.24359 | 0.05162 |
| 5 | 6 | −0.09544 | 0.18769 |

The signs are insensitive to rounding. For example, start at the unit vector at 0, iterate $b_1=D_0 b_0$, $b_{n+1}=2D_0 b_n-b_{n-1}$ with $p=0.9764098273$, $u=0.9612719960$. The rate errors are below $3\cdot10^{-11}$. Since $\|I-P\|\le2$, the operator error is below $1.3\cdot10^{-10}$. Both operators are contractions. The error recursion has sources of norm at most twice this bound, propagated by the second-kind Chebyshev polynomial of degree $k$ with norm at most $k+1$. The error at count $n$ is at most $n^2$ times the operator bound. The displayed values suffice to separate zero from each interval between $B_{2r}$ and $B_{2r}-C_r$.

Consequently the first probability change fixes $r$ and the sign of its amplitude is known. If that probability is $Q$, then

$$
z^2=1+\frac{\mathrm{sign}(B_{2r})\sqrt Q-B_{2r}}{C_r}.
$$

No change through ten counts gives the zero case. This is an exact statement about probabilities. The finite survey uses longer delays to distinguish small changes. With $z$ known, the price response predicts a log cost $-\log z$, the rest beat $-p\log z$ on a uniform background and the return probabilities at 13 after moving the spare. The graph symmetries fixing 0 permute the homes in any one distance shell transitively and fix its unique antipode 13. Thus neither return experiment distinguishes those homes. The [checks](test_echoes.py) run through every possible deposit address.

A preloaded balance gives the very same $p_i$ and hence the same operator, transfers and detector probabilities throughout both surveys. Even exact data cannot separate these two preparations by returns alone. The transfer from 5 is established by its own report. The deposit changes the transmission rule only at the receiving home. The inference supplies no independent field at a distant site, physical distance, free fall or three-dimensional geometric source.
