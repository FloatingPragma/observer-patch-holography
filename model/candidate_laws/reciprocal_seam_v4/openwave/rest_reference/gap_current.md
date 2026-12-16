# A rest gap or a crossing?

**The nearest pair at the selected pitch is stopped for the two- and six-site periods. The four-site pair travels in opposite directions.** Here speed is group velocity in periods per two local writes in the repeating continuation. The [records](gap_current.json) test a direct transfer prediction on the finite segment.

## 2a · A reserved local check

Use the [spatial guide](spatial_gap.md) and the same coherent position and electric preparations on the last eight sites numbered 0 through 7. This [simulation](gap_current.py) takes only that guide's dynamics for each of 108 settings. It reads the shortest even period n of the diagonal of the first generator to check the continuation independently. This is a law-side check, not an inference of a unique infinite guide from eight sites.

For cell vector x on sites 1 through n, repeat with multiplier σ exp(iK), σ=(−1)^(n/2). Let M(K)x be the interior outputs 1 through n after one sweep. For eigenphase exp(−iΩ), the slopes Ω′ at K=0 are the eigenvalues of iM†M′ **restricted to each equal-phase space separately**, by differentiating the eigenvalue equation. Use the two closest phases on the circle.

Test a predicted unit mode x on fresh launches. Prepare just entries (xₙ,σx₁) on n,n+1 normalized by the square root of their total weight w. Record the probability on sites strictly beyond n at launch and after two writes. For example on entry 1235 the n=6 comparison asks holder 1370899727. The slope is w times the increase. Only the first layer crosses this cut. In the cell matrix the crossing gate has the form exp(−iKP) A exp(iKP) with P projecting on the right entry in cut order, where A includes the fixed boundary sign. Thus the derivative gives A†PA−P. The second layer cancels. This checks a prediction on a different launch using all attempts.

| Pattern | n | Gap in radians | Signed velocities |
|---|---:|---:|---:|
| uniform | 2 | .050017 or .150043 | 0, 0 |
| balanced | 4 | 0 | ±.353365 or ±.351875 |
| insert | 6 | .016648 or .049354 | 0, 0 |

The [tests](test_gap_current.py) independently split the pitches by ±10⁻⁶. At insert, field −1, one mode gives .853560 before and after. A coherent superposition chosen for positive current gives .146075 then .853155. Diagonalizing current across unequal phases would mistake that superposition for a travelling branch. Absolute error ε per rate costs at most 2wε at fixed launch. Finite near-zero readings alone cannot establish exact rest.

## Why the distinction holds

Each real symmetric local generator gives layer matrices A(K), B(K) whose transposes replace K by −K. Transpose and cyclic interchange therefore preserve the spectrum of BA under K reversal. Every simple phase is even locally.

The [simplicity certificate](test_gap_simplicity.py) checks periods from integer squared flux sums. For all 72 settings with n=2,6 it builds the two cell exponentials at K=0 with 128-bit ball arithmetic, diagonal electric sum divided by 108 plus π/4, hopping −π/4 and the wrap sign σ. For each numerical eigenpair (z,v) it encloses ‖Mv−zv‖/‖v‖ below 10⁻¹¹. Since M is unitary, expanding v in an orthonormal eigenbasis puts at least one eigenvalue within that radius of z. The n disks are disjoint, so each line is simple. Every chord exceeds .016 after both radii are charged. The nearest chord remains shortest under these allowances and its circular gap agrees with the receipt within 10⁻¹⁰ radians. This proves zero group velocity on the specified continuation independently of detector resolution.

At n=4 order the period as sites 0 through 3 and remove a common phase per layer. The diagonal generator becomes (0,d,0,−d) with d nonzero. At K=0 the swap P of 0 and 2 gives B=PAP. Write the two first-layer blocks with diagonal entries (a,b) and (ā,b̄), by opposite detuning and equal real hopping. Then PA has real trace t=b+b̄, determinant −1 and second elementary coefficient |b|²−|a|²=0 by two-site unitarity. Its characteristic polynomial is (z²−1)(z²−tz+1) by unitarity. Both ±1 square to the same eigenvalue of BA. The registered nonzero small detuning and hopping give 0<t<2.

The double eigenspace maps invertibly to the two cut entries. If both vanish they remain zero after A, and applying B inverse to the eigenvector forces the two remaining entries to vanish by nonzero hopping. On the cut A†PA−P (here P again denotes the right-entry projector) has negative determinant equal to minus the hop probability. Its restriction by this invertible map has opposite signs, and spectral reversal makes the two speeds equal in magnitude. A standing mixture can hide this crossing.

Run from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference.gap_current`. These transfers do not establish a physical time conversion, a rest-energy zero or a three-dimensional mass.
