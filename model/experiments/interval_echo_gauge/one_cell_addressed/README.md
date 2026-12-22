# Complete current of the addressed one-load cell

On the blank one-load Interval Echo cell, independently timed seam contacts and complete address reads give **143 independent reversible responses**. The same menu excludes an invariant five-level code on this source. The tests use the registered \(\kappa=8\) contact, a controller that parks the other contacts and references, a calibrated dwell and sharp address preparation and readout. Every launch ends in one of the twelve address outcomes. [Registered contact and addressed services](../../../candidate_laws/interval_echo/SPEC.md#elementary-repair) · [Exact certificate](certificate.py) · [Replay receipt](receipt.json)

## What the receiver distinguishes

Prepare a single load at port 0 and use the physical triangle on ports \(a=0,b=1,c=5\). Apply a half-exchange dwell \(\pi/2\) on \(ab\), a held dwell \(t\) on \(ac\), then the inverse half-exchange dwell \(3\pi/2\) on \(ab\). Keep all twelve outcomes. With \(p_x\) the probability of a click at address \(x\), the two arms of the first exchange interfere on return:

\[
p_a-p_b=\frac{\cos(8t)+\cos(9t)}2,\qquad
p_c=\frac{1-\cos t}4.
\]

For the middle dwell, the coefficient for staying at \(a\) is \(d=e^{-8it}(1+e^{-it})/2\). The final amplitudes on \(a,b\) are \((1+d)/2\) and \(i(1-d)/2\). The probability at \(c\) is half the probability of moving under the middle pulse. At \(t=\pi/16\) the signed difference is \(-\sin(\pi/16)/2\). The exchange-only control changes the middle contact to \(\kappa=0\). Its leakage at \(c\) is identical, while its difference is \((1+\cos(\pi/16))/2\). The parked control gives a certain return.

| Middle contact | \(p_a\) | \(p_b\) | \(p_c\) | Each of the other nine addresses |
| --- | ---: | ---: | ---: | ---: |
| Registered \(\kappa=8\), \(t=\pi/16\) | 0.448826 | 0.546371 | 0.004804 | 0 |
| Parked | 1 | 0 | 0 | 0 |
| Exchange only, \(t=\pi/16\) | 0.992794 | 0.002402 | 0.004804 | 0 |

The displayed numbers are calculated Born probabilities. The equal leakage control distinguishes an interference phase from changes in detector admission. The two independently reduced return amplitudes and the full address table fix this comparison without conditioning on successful return. [Probability replay](certificate.py)

## Exact dimension on the stated menu

The one-load generator of contact \(ab\) is \(H_{ab}=(17(P_a+P_b)-E_{ab}-E_{ba})/2\), where \(P_x\) is the projector onto address \(x\) and \(E_{xy}\) maps address \(y\) to \(x\). The two active eigenvalues are 8 and 9. A dwell of \(\pi\) swaps the addresses exactly, and \(2\pi\) implements identity. Native transpositions on the connected carrier realize every port permutation. Conjugation by these transpositions transports the triangle operations to every triple of addresses with all routed contacts drawn from the same menu.

Let \(A=-2iH_{ab}\), \(B=-2iH_{ac}\), \(C=-2iH_{bc}\). The three generators, their three pair commutators and the three double commutators \([A,[B,A]], [B,[B,A]], [A,[C,A]]\) span all nine skew-Hermitian dimensions on the triangle. For readout, pull the nine address effects below through their respective control words. Times are in units of \(\pi/16\) and the leftmost contact is performed first.

| Contacts and times | Terminal addresses used in the certificate |
| --- | --- |
| Idle | \(a,b,c\) |
| \(ab(8)\), \(ac(8)\), \(bc(8)\) in separate settings | \(a,a,b\), respectively |
| \(ab(8)\) then \(ac(8)\) | \(a\) |
| \(ab(1)\) then \(ac(8)\) | \(a\) |
| \(ac(8)\) then \(ab(8)\) | \(a\) |

The Lie and effect matrices have entries in \(\mathbb Z[1/2,\zeta]\) with \(\zeta=e^{i\pi/16}\). Send \(\zeta\) to 19 in \(\mathbb F_{97}\), where \(19^{16}=-1\). Both nine-row determinants survive this reduction, with residues 89 and 66. Each is therefore nonzero in the original ring. The Hermitian and skew-Hermitian dimensions on the triangle give matching upper bounds. Moving the triangle by native swaps gives all matrix units on the full cell, since each diagonal and each pair is contained in some triple. The control algebra is \(\mathfrak u(12)\) and the real span of terminal effects has dimension 144. Reversing each word gives the same span on the preparation side.

For a skew-Hermitian direction \(X\), the first variation of a recorded probability for preparation \(\rho\) and effect \(M\) is \(\operatorname{tr}(M[X,\rho])\). It vanishes for all prepared and measured pairs exactly when \(X\) commutes with the full Hermitian span. This leaves only an overall phase. The 143-dimensional observer response is complete for this fixed-load reversible menu. The completeness premise for a twelve-port gauge action fails here because the same observers can distinguish additional directions. The restricted rotation-selected and supplied five-level instruments have their own operations and source domains. Always-open free evolution, written memories, intercell recharting and readouts comparing distinct load inventories require separate tests. [Restricted and extended response menus](../../../candidate_laws/interval_echo/CURRENTS.md) · [Configured five-level control](../port_phases/README.md)

## Five-level preservation

If a rank-five code projector were preserved by every addressed dwell on this source, it would commute with the generators and their brackets. The algebra is full, so the projector would have to be scalar. This excludes a five-level subspace preserved under the whole addressed menu. A guarded code, a distinct source or a scheduled set of compiled logical operations has a different preservation premise. [Constructed five-level instrument](../port_phases/README.md#how-the-gauge-papers-code-is-implemented)

From the RER root, replay the frozen certificate:

```sh
python -B -m model.experiments.interval_echo_gauge.one_cell_addressed.certificate --check
```
