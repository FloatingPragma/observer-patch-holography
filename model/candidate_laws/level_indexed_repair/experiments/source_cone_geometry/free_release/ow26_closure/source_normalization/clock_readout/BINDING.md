# Does the second source add as much attraction as the first?

**2b · OW-26 and OW-27 · conditional.** W [identifies three separately funded sites](SOURCE.md) and their joint work prices on 15 preparations. Each addition saves one grant. Under the physical hypotheses below, adding the same site must produce a **smaller increase in inward acceleration when another site is occupied**. This predicts six strict inequalities, one for each pair with the third site empty or full. Timing and light bearings must give the same ordering after a specified conversion.

The comparison needs no numerical energy per grant, common gain across sites, thin layer, specified density profile or value of the cosmological term. It tests binding. It cannot determine G.

## What must be measured independently

Use matched copies **before** 2’s pulse. The work test consumes its copy. Fix one way of funding the sites for the eight arms. Use the other seven as controls for any energy carried by the changed guide or donor.

* Establish a static spherical description over the source and through two exterior observers I and O. Compare spheres by area. In light-speed units let r be areal radius, s proper radial distance and $F=dr/ds>0$. Use the same spherical energy constraint and coupling on every arm. Require a common interior up to the first source and an empty gap from the sources through I and O.
* Each addition contributes a nonnegative, nonzero **local proper energy** profile at matched radii. Include the cost of the supports. The increment for i must be the same with or without j. The work prices establish this arithmetic in grants only. Transferring it to the whole energy profile is an open premise. A cost of supporting both loads together can change the prediction.
* Use [the exterior measurements](../../../../../tidal_shape/WEAK.md) on the same arms. Identify a release from rest with no later push and an outward light signal with its two bearings and pulse intervals. Transfer the clock rates, directions and radius labels independently. All times below belong to the named observers or the probe.

## Why the effect has a fixed sign

Put $\lambda=\Lambda/3$. The spherical time-symmetric constraint gives
$$
 F^2=1-2m/r-\lambda r^2,\qquad dm=F\,d\mu,\qquad
 d\mu=(\kappa/2)\rho r^2\,ds .
$$
Here $\rho$ is local energy density and $\kappa$ the gravitational coupling in these units. For example the spatial scalar curvature is $2(1-F^2)/r^2-4(dF/ds)/r$. Equating it to $2\kappa\rho+2\Lambda$ gives the stated constraint. Use piecewise smooth profiles at positive radii. The same proof allows [thin deposits](../../../../../../openRSI/clock/NESTED.md) where $rF$ jumps down by the deposit’s proper energy in these units.

Write $Y=rF$ and $\beta=r(1-3\lambda r^2)/2$. Substitution gives
$$
 dY=\left(\frac{Y}{2r}+\frac{\beta}{Y}\right)dr-d\mu .
$$
Require $\beta>0$ up to I, checked below. Define $a(x,y)=1/(2r)-\beta/(xy)$. Label the four arms $0,i,j,ij$, with the third site fixed. For a single addition,
$$
 d(Y_0-Y_i)=a(Y_0,Y_i)(Y_0-Y_i)\,dr+d(\mu_i-\mu_0).
$$
The difference starts at zero and is strictly positive after a positive addition by the integrating factor. The same holds with j present.

Set $D=Y_0+Y_{ij}-Y_i-Y_j$. The source increments cancel, including any jumps, leaving
$$
 D'=a(Y_0,Y_i)D+
 \bigl(a(Y_0,Y_i)-a(Y_j,Y_{ij})\bigr)\,(Y_j-Y_{ij}).
$$
The last product is nonnegative and strictly positive in the empty gap after both additions. Hence $D>0$ at I. Squaring also gives $F_0^2+F_{ij}^2>F_i^2+F_j^2$ since $F_0-F_i>F_j-F_{ij}>0$ and $F_0+F_i>F_j+F_{ij}$. Thus
$$
 0<m_{ij}-m_j<m_i-m_0 .
$$
For unmatched support energy subtract $d(\mu_0+\mu_{ij}-\mu_i-\mu_j)$ from the equation for D. Its weighted integral can erase the sign. The [exact control](binding.py) exhibits a reversal with a joint cost of 1/50 at unit radius.

## Reserve the fourth reading

Let $R=r_I$, $\chi=R/r_O$ with $0<\chi<1$. In the empty static exterior the lapse is proportional to F. Measure n, the gap at O divided by the emission gap at I. For release at radius r define $A_r=-d^2r/d\tau^2$ initially, on the probe’s proper time. Then
$$
 A_r=m/r^2-\lambda r,\qquad
 n^2=\chi+C/F_I^2,\qquad C=1-\chi-\lambda R^2(\chi^{-2}-\chi).
$$
The measured condition $n^2>\chi$ suffices. It gives $C>0$ and $\lambda R^2<\chi^2/(1+\chi+\chi^2)<1/3$, hence the required sign of $\beta$. Define $X=1/\sqrt{n^2-\chi}=F_I/\sqrt C$.

1. **Fourth clock.** The three measured arms predict
   $$\max(0,X_i+X_j-X_0)<X_{ij}<\min(X_i,X_j).$$
   Invert via $n=\sqrt{\chi+1/X^2}$. A nonpositive lower expression supplies no finite upper limit on n. Propagate the allowed measurement intervals before testing the prediction.
2. **Motion.** At either observer $0<A_{ij}-A_j<A_i-A_0$. For any change of arm, $\Delta A_O=\chi^2\Delta A_I$ and $R\Delta A_I=-C\Delta(X^2)/2$. This checks a common inverse-square response even if the background acceleration has either sign.
3. **Angles and clock transfer.** For an identified direct ray, $\sin\theta_O/\sin\theta_I=\chi n$ by angular momentum and frequency conservation. Thus one calibrated n and a pair of bearings can fix $\chi$ on the blank. Reserve the other bearings. Where a release at O reaches I, a speed v measured locally at I by [opposed pilot signals](../../../../../tidal_shape/OPTICS.md) gives $n=1/\sqrt{1-v^2}$ by conservation of energy. This version needs no clock comparison between I and O to predict their pulse ratio.

**Actual bending.** Compare the same nonzero outward launch angle $\theta_I<\pi/2$ on a direct branch reaching O. With $e=m/R$, $h=\lambda R^2$ and $z=R/r$, the change from a straight ray in the static polar frames is
$$
 \int_\chi^1\frac{dz}{\sqrt{(1-2e-h)/\sin^2\theta_I-z^2+2ez^3+h}}
 +\theta_O-\theta_I .
$$
The radicand decreases strictly in e, and the acute arrival angle increases. Thus each addition increases the bend. The strict difference inequality applies to X and the acceleration after the stated conversions. It need not hold for raw angles.

Run **python3 -IBS binding.py** for arithmetic controls. The [native reader](returns.py) checks the source assay separately. Neither it nor the controls establish spherical geometry, total proper energies, gravitational strength, a free trajectory or the two optical readings.
