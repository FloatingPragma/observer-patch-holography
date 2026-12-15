# Fourteen calibrated launches predict the nearby terminal counts

**C calibrates a family of launches. Nine observers compare their arrival frequencies on new copies.** Four additional settings test the prediction without using their counts in the reconstruction. The preparation uses the five-site focus method from the observer-motion work. The calculation here rebuilds it from the registered ports and equal-charge exchange.

[Settings and calculation](spot_counts.py) · [Frequencies at cut 16](spot_counts.json) · [Cut 12](source_metric.json) · [Pilot and checks](test_spot_counts.py) · [Release and geometry](spot_metric.md)

## 2a · Calibrate the three launch coordinates

In the reference chart put B at zero. The directed ports 0,2,8 have unit displacement vectors \(e_A,e_C,e_F\) with mutual dot product \(−1/\sqrt5\). The reverse ports are 3,1,10. Use the rows of the Cholesky factor of this Gram matrix for Cartesian components. The [registered steps](seven_registration.json) give A,C,F at these vectors and D at \(e_C-e_A\). This is a supplied launch calibration. Terminal detection uses no spatial masks.

On separate pilot copies set all backgrounds, including G and H, to one blank colour. Use the other two equal-charge colours as polarization alternatives with the reference launched from A. For this pilot the exchange acts as \((I+i\,\mathrm{Swap})/(1+i)\) after dropping the common price. Let U(b,a) send a marker from cut a to b. At C on cut 11 compare the two polarizations by their real and imaginary interference, counting every attempt. On separate copies at t=1 or 6 reverse the sign of the signal alternative at i. Half the difference of the complex interference readings, in overlap units, isolates

\[
 \overline{U(11,1)_{CA}}\ U(11,t)_{Ci}\,[U(t,1)a]_i .
\]

For example an equal-arm launch gives the real overlap as the plus count minus the minus count at C per attempt. A quarter turn measures the other quadrature. For an unnormalized signal a multiply by its calibrated norm. The operation and phase reference are supplied.

Set \(v(x)=(1,x_1,x_2,x_3,|x|^2)\). Solve for the five **signed** real weights on ABCDF by requiring \(\sum_i w_i v(X_i)=v(x)\). The last equation makes the two-copy offset \(\sum_{ij}w_iw_j|X_i-X_j|^2\) vanish. The mixed comparison for two different settings gives their squared chart separation. Require these same real responses at cuts 1 and 6 and zero imaginary total. The two real sums agree by propagation. At 6 only ABCDF can feed C by 11. Drop A at 6. The [ten real pilot rows multiplied by 64](spot_metric.json) have determinant \(2^{15}13^6\). Thus the unnormalized amplitudes are \(a=v(x)L\) for one fixed matrix L. A stationary focus in the pilot refers to the two signed readings. The weights include negative values. The released electric marker is a separate experiment.

## From counts to a neighbourhood

Use \(x=x_0+.018\,y\), \(x_0=5(4e_A+2e_C-e_F)/(21-4/\sqrt5)\). The marker launch has amplitudes \(a/\sqrt Q\), \(Q=\|a\|^2\). For each terminal i, \(Q P_i\) is a quadratic form in v. It is affine in the matched unmarked rate s because the GH lottery is affine. Translation and uniform rescaling preserve the polynomial span

\[
 1,\qquad y_a,\qquad y_a y_b\ (a\le b),\qquad y_a|y|^2,\qquad |y|^4 .
\]

Its dimension is 14. Use zero, ± each axis, twice each positive axis, twice the first negative axis and each sum of two distinct positive axes. The design determinant is 41,472. Thus fourteen launches suffice and are minimal for an unrestricted scalar in this span. Multiply the reports at \(s=1/4,5/12\) by their squared launch norms and invert at each endpoint. Divide by Q to recover the full family. The four unused settings have entries ±1 with product +1. The maximum absolute prediction discrepancy across both tables is below \(3\times10^{-15}\) in the generated receipts. This checks the inversion against direct propagation using the same dynamics. [Separate propagation](test_spot_paths.py) checks that dynamics.

**What precision means.** These are model probabilities. [Finite input intervals](spot_bounds.md) show how accurately a calibrated apparatus would need to reproduce selected readings by one sufficient test. The [three-direction rank test](first_rank.md) allows larger errors. Neither interval is an empirical confidence interval. Finite counts, the launch family, clock alignment and GH calibration need their own controls in an implementation.
