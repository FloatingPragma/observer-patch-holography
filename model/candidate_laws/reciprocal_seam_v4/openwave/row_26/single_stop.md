# One team can weigh and date the pulse

**At a single appointment the E team can predict all three clock moments of a signed pulse.** It needs counts and two choices of sign axes. No product spans more than four neighbouring links. The [D team](../action_probe/difference.md) can recover the same numbers separately, at a much higher precision cost.

[Measurements](single_stop.json) · [Readout](single_stop.py) · [Checks](test_single_stop.py) · [Two-team action](../action_probe/README.md) · [Which kinetic weight is fixed?](arm_action.md) · [Same separate readings](silent_pair.md) · [Area test](arm_budget.md) · [Five-holder position measurement](motion_reader.md) · [Prediction from the same E](four_taps.md)

## 2a · Three settings at one stop

Use the [signed E,D release](mark_limit.md) with real compact launch coefficients, equal charges and the same alternating turns. Both paths evolve. Leave D unobserved. This is a simulation of the registered exchange on prepared paths. The clock origin, two continuing writes per sweep, tap phase convention, support window and matched copies are supplied. At \(N=960\) sweeps per label unit, holders 1342 through 1745 on E alone record at sweep 360, just before A. Repeat at 408 as a check. Each copy contributes one of these terminal settings.

1. Count colour 2. The chance of no mark is p. Give a hit at i the diagonal entry of the desired matrix. Give a blank zero.
2. Measure all signs along X. Keep pair products through separation four.
3. Repeat with local axes \(\cos\phi_i X+\sin\phi_i Y,\ \phi_i=i\pi/6\). Only phase differences matter.

For a Hermitian entry \(h_{ij}\), \(i<j\), multiply the third product by \(b=\Im h_{ij}/\sin(\phi_i-\phi_j)\) and the second by \(\Re h_{ij}-b\cos(\phi_i-\phi_j)\). Sum and add the first mean. On the one-mark sector the rotating signs exchange the two sites with matrix entry \(e^{i(\phi_i-\phi_j)}\). On blank the product has zero expectation. Neither setting mixes a single mark with blank. All trials count.

Use the [matching matrices](mark_dates.md) on E, \(F=BA,\ R=\Re F,\ S=\Im F\) with Hermitian parts. X below denotes signed **cell position**, zero at the first tap cell. Write \(L=(XQ+QX)/2\) for the local comparison in that calculation, \(D_0=X(S-I)X+X(\sigma_z-\sigma_y)/2\) with the Pauli matrices within each cell, and \(\{a,b\}=ab+ba\). Score
\[
 K=4SR,\qquad T=\{L,R\},\qquad V=2\{D_0,R\}-K+S.
\]
Call their measured means divided by p \(k,t,v\). At stamp \(a=1/8+n/N\) report
\[
 M=-Nk,\qquad E=aM+t,\qquad P=(a^2+N^{-2})M+2at-v/N .
\]
Neither the launch time nor the shape enters these weights.

| Launch | M | E | P | Scalar entropy slope at Inner |
|---|---:|---:|---:|---:|
| Earlier | 27.62439 | 12.94893 | 6.070931 | 9.65043 |
| Centred | 27.62439 | 13.81219 | 6.907216 | 10.99585 |
| Later | 27.62439 | 14.67546 | 7.797455 | 11.02832 |
| Early and late, equal amplitudes | 27.62439 | 13.81219 | 6.934193 | 10.33937 |

Seven preparations agree at both appointments with an independent scan on two guide pairs to within \(10^{-8}\) in the three moments. The two overlapping controls have energies 23.39014 and 19.96720 after reversing one amplitude. An imaginary coefficient on the neighbouring tap takes the test outside the real preparation. It returns −240 on this price instrument while the positive sign sum stays positive. Even within the domain, the raw errors matter. Uniform error ε per count or sign-product mean costs less than \(924\epsilon,\ 61300\epsilon,\ 8.2\,10^6\epsilon\) respectively before division by p. Include blank and clock errors separately. These are calculated expectations.

## Proof

Use the bulk identity first and keep a blank collar during the finite test. With \(\Delta H=F^\dagger H F-H\), the [exact cell calculation](test_single_stop.py) gives
\(\Delta K=0,\ \Delta L=2S,\ \Delta D_0=L+S,\ \Delta T=K,\ \Delta V=2T+K\), and \(V e_0=0\) for the even tap \(e_0\). Between the translated tap columns \(F^{-j}e_0,F^{-l}e_0\), reversal fixes K and negates T, as in the [date calculation](mark_dates.md). Translating both indices by \(-(j+l)\) therefore gives \(T_{jl}=-(j+l)K_{jl}/2\). Iterating the second drift until one index is zero gives \(V_{jl}=jlK_{jl}\).

Let \(A_d,B_d\) be the [measured returns](../row_28/guide_current.md) on E and D at lag \(d=j-l\). The contribution of the unobserved partner is its overlap \(B_d\). For real launches the relevant kernel of K becomes
\[
 \Re[(A_{d+2}-A_{d-2})B_d/i]=
 \begin{cases}-1/2 &d=0,\\1/4 &|d|=2,\\0 &\text{otherwise}.\end{cases}
\]
For \(d\ge3\) the E returns have phase \(-\pi/4\) and the D return is real times \(1+i\). Their product is real before division by i. Conjugation handles negative lags. Direct substitution gives the three remaining cases. This is the negative of the centred-difference Gram matrix. Polarizing it with the two index factors above gives precisely \((\pi/N)\sum_i(1,s_i,s_i^2)h_i^2\) for \(s_i=1/8+i/N,\ h_i=N(g_{i+1}-g_{i-1})/2\). For the second moment, the two diagonal neighbours contribute the average \(s_i^2+N^{-2}\). At separation two the intermediate label squared is \(s_i s_{i+2}+N^{-2}\).

## 2b · What is shared

These comparisons identify the **source side** of each [enclosing aperture](shell_readout.md). They supply a check on the [directional survey](../row_19/sky_dipole.md). The last table column uses the stipulated scalar limit and blank. Establishing that the same observers measure the corresponding proper area, elapsed travel time and free motion remains necessary for the gravitational inference.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.single_stop` at the repository root.
