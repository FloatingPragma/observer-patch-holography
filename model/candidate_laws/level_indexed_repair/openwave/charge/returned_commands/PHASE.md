# A three-mode test from one repeatable preparation

Ada prepares the same product. Compare a candidate unitary command $A$ with a coherent bypass, then compare three applications with their matched bypass. Write $m_k=\operatorname{tr}(\rho A^k)$ for the normalized complex visibility. These two settings require the same enrolled state and repeated operation. Control loss, acceptance, spectator dynamics and any record revealing which path was taken. The first test needs only the magnitudes of the visibilities.

## A tight limit on two occupied eigenphases

Let $r=|m_1|$. If at most two eigenphases of $A$ occur with positive weight, then for $r\le1/2$,

$$|m_3|\le 3r-4r^3.$$

For example, a calibrated upper bound $r\le1/5$ predicts $|m_3|\le71/125=0.568$ on any such two-mode account. A lower limit above 0.568 forces at least three occupied eigenphases in that detector. It does not require a uniform preparation or full-support tomography. The upper curve increases on this interval.

For weights $p,1-p$ and eigenphase difference $\Delta$, set $u=4p(1-p)$ and $v=\sin^2(\Delta/2)$. Then $r^2=1-uv$ and $|m_3|^2=1-uv(3-4v)^2$. The square of the proposed upper bound minus $|m_3|^2$ equals $8uv^2(1-u)(2uv+2v-3)$. When $r\le1/2$, $v\ge uv\ge3/4$. The difference is nonnegative. Equal weights attain the bound at every $0\le r\le1/2$. At $r=1/2$ two opposite nontrivial cube roots can give a perfect third return. A mixture of different commands or uncontrolled gain changes must be included in the detector model. [Lean inequality and equality case](Returned.lean)

## How to qualify the responding sector

On a repeatable pure preparation $v$, suppose the three-command return has unit visibility with phase $a$ and $m_1=0$. Then $A^3v=av$. The vectors $v,Av,A^2v$ are orthonormal: unitarity gives the second adjacent overlap from the first, and cyclic return gives the third. They span a closed, three-dimensional sector for $A$. For mixed inputs the visibility inequality still counts distinct occupied eigenphases; a coherent pure orbit needs the stronger preparation.

Let $B$ be a second qualified physical command and $\omega=e^{2\pi i/3}$. On $A^jv$, measure the driven/bypass phase of $B$. Exact aligned unit visibilities $b,b\omega,b\omega^2$ for $j=0,1,2$ make these states eigenvectors by equality in Cauchy–Schwarz. Thus $BA=\omega AB$ on their span. If $B$ independently preserves this span and its determinant there is $b^3$, the first two measured eigenvalues **predict** the third, $b\omega^2$. Without those qualifications the third phase and leakage are held tests. On any enrolled superposition in the qualified span, reversing $B$ past $A^2$ gives $\omega^2$ and reversing it past $A^3$ gives unity. Three aligned real visibilities strictly above ½ at the three proposed phases already require three distinct eigenvalues of $B$: the three open arcs of radius $\pi/3$ are disjoint. This weaker test does not establish the exact crossed-phase law.

One order comparison on one state can mislead. On two modes let $A$ swap the modes and $B=\operatorname{diag}(1,\omega)$. Starting on the first mode, $BA$ and $AB$ do differ by precisely $\omega$. The squared-order comparison gives unity and the three-use return of $A$ is dark on the initial mode. If instead a primitive $k$th-root crossed phase is established on a **whole** $d$-dimensional invariant band, taking determinants gives $k\mid d$. A uniform colour third and a uniform weak minus on the same band would require $6\mid d$. [Finite determinant proof](Returned.lean) · [Exact three-mode and two-mode controls](controls.py)

## Which inference reaches electric charge?

This tests for a discrete three-mode response on the *same* product. To call its crossed phase colour triality, qualify the commands independently as common colour operations on that matter sector. To infer electric charge modulo one from it, identify the homologous, electron-normalized full electric turn on that product and its relation to the colour-centre operation. A measured phase $\omega$ under that electric turn implies $q=1/3\bmod1$ in the convention $e^{2\pi iq}$; the integer part needs another reading. Combining three qualified unit-triality factors gives phase one. OW-12 further needs independently identified confined constituents and their common far-field charge. A qutrit alone can implement the same two finite matrices. [Colour standard](../../../experiments/particle_identification/families/chiral_count/flavour/colour_turn/README.md) · [Physical electric standard and sweep](../determinant_sweep/README.md)
