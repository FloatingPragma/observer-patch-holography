# One rim can be fitted. A second rim or a later reading tests the fit.

**2a · Source.** C can use the [diagonal tap agreements](sky_tensor.md) to recover pulse power. Grant even exact derivatives of that power up to any finite order. Can a single set of angular gains make the [whole-ball volume prediction](sky_volume.md) agree with entropy for every smooth, compact, zero-integral pulse strictly enclosed by a rim?

**2b · Geometry.** At one rim, yes, with two derivatives. But every exact fit at Inner (\(R=1/4\)) misses Outer (\(R=1/2\)) by \(-m_0 L/12\) in \(\delta V|_R/(4\pi)\) for the unit target, where \(L=\pi\int h^2 ds\). Even Inner alone can reject the fit if its two radial light expansion readings give unchanged spherical mass at two distinct epochs. The fitted mass must change by \(-5L\,\Delta m/8\). These are conditional, first-order predictions. The geometric readings and exact derivatives have not been obtained on the finite guide.

## The response class

Use the reference section \(r=\tanh\chi,\ x=\cosh\chi,\ m=m_0 x,\ Y=\cosh\chi_R\). For \(j=0,\ldots,n\) take the angular moments \(P_j,V_j,Q_j\) of
\(2\pi m^{2+j}\partial_s^j(h^2)\) with weights \(1,\nu,\nu\otimes\nu\) as in [the exterior calculation](sky_tensor.md). Sum coframe metric variations
\[
 (2a_jP_j,\ c_j V_j,\ 2b_jP_j I+2d_j Q_j)
\]
for time, mixed and spatial components. All gains are constant across pulses, events and rims. We test a common nonzero normalization, divided out to give unit target. With \(z=s/m_0,\ \ell=(z+1/z)/2\), the required equality is
\[
 \frac{\delta V|_R}{4\pi^2m_0}=\int K(Y,z)h^2(s)\,ds,\qquad
 K(Y,z)=T(Y,z)=Yz-(z^2+1)/2 .
\]
The scalar boundary term vanishes for the stated pulses. Equality of integrals for all these pulses forces pointwise equality inside the interval. Derivatives of smooth bumps supported wherever the difference has strict sign already give zero-integral test pulses.

The radial unit tangent is \(x(r,1)\). For one direction of cosine \(\mu\), \(r\mu=1-z/x\). The radial half trace is \(x^2(ar^2+b+cr\mu+d\mu^2)\) and each transverse contribution after azimuthal averaging is \(b+d(1-\mu^2)/2\). Integrating the uniform cosine first gives \(x^{j-1}dx\) times their sum in the chosen units. Subtract the rim motion at fixed area and integrate by parts in \(z\). With the index on the four gains suppressed,
\[
\begin{aligned}
 K&=\sum_j(-\partial_z)^j B_j,\\
 B_j&=\int_\ell^Y x^{j-1}
 [(a+b+c+d)x^2-(c+2d)xz-a+2b+d+dz^2]\,dx\\
 &\quad-Y^j[b(Y^2-1)+d(-1+2Yz-z^2)/2].
\end{aligned}
\]

## Why higher derivatives cannot repair the fit

Only \(j=0\) contributes a logarithm, with coefficient \(-a_0+2b_0+d_0+d_0 z^2\) multiplying \(\log(Y/\ell)\). Even at one fixed Y it must vanish. Otherwise this logarithm agrees locally with a rational function. Its derivative has a simple pole at zero, impossible for the derivative of a rational function. Thus \(d_0=0,\ a_0=2b_0\).

The upper limit and moving rim now contribute only
\[
 K=A Y^2+B Yz+F(z),\quad
 2A=b_0+c_0+c_1+4d_1+4d_2,\quad B=-c_0-3d_1 .
\]
Absent coefficients are zero. For \(j>2\) all upper terms vanish after differentiation. The remaining \(F\) is an even Laurent polynomial. For any Laurent polynomial define
\[
 \mathcal L\big(\sum u_i z^i\big)=\sum_k(-1)^k u_{2k}/(2k+1).
\]
Then \(\mathcal L(P')\) is the coefficient of \(z\) in the remainder of \(P\) modulo \(z^2+1\), with \(z^{-1}=-z\). Each lower-limit term for \(j>0\) contains \(\ell^j\) before differentiation. After \(j-1\) derivatives it still has a factor \(z^2+1\), so its final derivative contributes zero. For \(j=0\) the remaining term
\([3(c_0-b_0)z^2+2(b_0+c_0)-(3b_0+c_0)z^{-2}]/8\)
also gives zero.

Thus \(K=T\) at \(Y_0\) requires \(A Y_0^2=-1/3,\ B=1\), by \(\mathcal L\) and the coefficient of \(z\). At every other enclosing rim the same gains give exactly
\[
 K-T=(1-Y^2/Y_0^2)/3 .
\]
This holds for a universal fit at one rim. Two observations of one pulse alone do not establish such a fit.

## A later reading at the same rim

Use the independently defined \(M=-r\,\delta|\nabla r|^2/2\) at fixed areal radius from both null expansions. In the enclosing exterior let \((L,E,H)=\pi\int(1,s,s^2)h^2 ds\). For derivatives of power these three moments become \((0,-L,-2E)\), then \((0,0,2L)\), then zero. Multiply each row by \(m^j\) before calculating the physical radius change \(\rho_j=r[b_jP_j+d_j(P_j-Q_{j,rr})/2]\). In the radial coframe \(dr=(-r,1)\), \(d\rho=(m\rho_m-r\rho_r,\rho_r)\). The variation at fixed radius is
\[
 M_j=r[(a_jr^2+b_j)P_j+c_j r V_{j,r}+d_jQ_{j,rr}
       -rm\partial_m\rho_j-(1-r^2)\partial_r\rho_j-r\rho_j].
\]
Differentiating \(m^j\) matters. The [direct inverse-metric check](test_sky_derivatives.py) gives \(M=2A mL+B E\). Thus equal M at distinct enclosing epochs forces \(A=0\) for a nonzero pulse, incompatible with the fitted volume.

## Sharp control

Set \(t=Y_0^{-2}\). In order \(a,b,c,d\), use
\[
 (2,1,-1,0),\quad(2/3,0,2t/3,0),\quad
 (-2(1-t)/9,-(1-t)/9,1/3,-t/3).
\]
Substitution gives the stated residual. Two derivatives are minimal even at a single physical rim. For orders through one after log removal, writing \(K=\sum u_i z^i\), direct expansion gives
\(3Yu_1+(4Y^2-1)(u_{-4}+u_2)+3(u_{-2}+u_0)=0\).
The same expression on T is \(Y^2-1>0\).

The endpoint power \(C\) in [the whole-ball construction](sky_volume.md) escapes this result. It selects two radial directions with radius-dependent weights. Equivalently it uses a derivative along the specified radial section with explicit radius factors. It supplies exactly the missing kernel \(\ell^2-1\) of the zeroth-order rule. Coherent cross-direction readings, nonlocal filters and fitted radius-dependent gains also fall outside the class. The argument concerns exact smooth responses and gives no finite-count exclusion for noisy estimates of high derivatives.
