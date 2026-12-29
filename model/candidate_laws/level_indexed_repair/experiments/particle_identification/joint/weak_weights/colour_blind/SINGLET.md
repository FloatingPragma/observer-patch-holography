# A finite test for colour singlet population beyond the exterior roster

A colour octet and a singlet give opposite results on the [nine-path test](README.md). A decuplet can pass it. Four other settings give an exact singlet implication for **any** continuous finite-dimensional unitary representation of $SU(3)$, including mixtures of representations.

On independent copies of the same enrolled preparation, interfere a bypass with one physical colour transport $U$. Provide a reference at the same base, match path phases and efficiencies, and include both output ports and losses. The calibrated dark probability is
$$
 d_U=\tfrac14\mathrm{tr}\big[\rho(I-R(U))^\dagger(I-R(U))\big].
$$
For each colour pair $ij=12,23$, use two rotations, $\exp[i\theta(E_{ij}+E_{ji})]$ and $\exp[\theta(E_{ij}-E_{ji})]$. They leave the third colour fixed. Choose $\cos\theta=3/5$, $\sin\theta=4/5$. All transports must share one calibrated colour frame.

**Four exact zeros force the entire preparation into the colour singlet sector.** Positivity gives $(I-R(U))\sqrt\rho=0$ at every setting. Each prepared vector is therefore fixed by every integer power of each rotation. The angle is an irrational multiple of $2\pi$: otherwise $2\cos\theta$ would be a sum of roots of unity and thus an algebraic integer, whereas $6/5$ is rational and nonintegral. The powers are dense in each circle. Continuity makes every prepared vector invariant under all four infinitesimal generators. Their complex span for each pair contains $E_{ij}$ and $E_{ji}$. Commutators yield $E_{13},E_{31}$ and both independent traceless diagonals. Hence the four circles generate the connected colour group, and invariance under all of it is precisely a singlet. Conversely every singlet gives zero at all four ports. [Exact bracket check](check.py)

This is a statement about calibrated dark **probabilities**, not an inference of exact zero from a finite silent notebook. For finite-error population claims let $A$ be the sum of the four dark effects. Given an independently certified positive lower bound $\gamma$ on $A$ on every admitted nonsinglet sector, an upper bound $\epsilon$ on the sum of dark probabilities limits the nonsinglet population to $\epsilon/\gamma$. The exact argument establishes the kernel. Applying this quantitative bound requires the gap, coverage, and physical interference on the tracked matter.

On the installed octet the four-setting mean has a sharp floor of $4/25$. On triplets or conjugate triplets it is $1/10$. [Finite-error calculation and paid optical calibration](FLOOR.md)
