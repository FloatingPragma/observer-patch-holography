# Can another storage convention avoid the actuator test?

**2a · Observer measurements.** The [motion proof](BRIDGE.md) uses the eight directional contrasts as memory. Restrict attention to real, linear, lossless encodings of these contrasts in the twelve angular slots, respecting the same proper rotations. Require that small actuator pulses take each pair of real unit polarizers to another such pair under the same decoder. No complex dynamics or detector likelihood is assumed. Within this class, even without the [earlier cost argument](../return_probe/SELECTION.md), the intensity ratio of the two gains must be **five**. The final law remains open.

## Why these are the only two gains

Let $P$ denote the orthogonal projection from twelve entries onto the space $V$ of linear and centered quadratic functions of the port directions $x_i$. It commutes with the proper turns because $V$ is invariant. Extend any allowed encoder $M$ by composing with $P$. The resulting matrix is invariant under simultaneous permutation of its row and column by every proper turn.

There are only four ordered-pair classes. With the first direction fixed, the fivefold turn is transitive on its neighbours and on the opposite ring. It fixes the two poles. The full turn group moves the first direction to any port. Thus each matrix entry depends only on $x_i\cdot x_j$, with four possible values. The identity, the antipode permutation, the constant matrix and the Gram matrix are independent and span all four choices. On the odd linear part the Gram matrix is four times the identity. It vanishes on the even part. The constant matrix vanishes on both. Hence the encoding is necessarily proportional to $O+gE$, where $O,E$ are the odd and centered even readings. Both gains are nonzero by injectivity. In particular the image must be exactly $V$. This excludes hiding the original actuator's lost components by remapping the twelve slots while preserving these symmetries.

## The necessary weight from one reachable preparation

For $t=u\cdot v$, the [two-filter distribution](BRIDGE.md) and the moments of the twelve directions give
$$
 |O|^2=\frac{1+t}{2(3+t)^2},\qquad
 |E|^2=\frac{3+t^2}{60(3+t)^2}.
$$
Thus $|O|^2+5|E|^2=1/12$ for **every** pair. The Euclidean norm of the stored column is conserved by the skew actuator and is proportional to $|O|^2+g^2|E|^2$. If $g^2\ne5$, both $|O|$ and $|E|$ would have to remain constant along every motion.

Drive with port 0 and use $u=x_1,v=x_4$. This preparation is allowed with positive probability since the direct connection from 4 to 0 is possible and both two-step connections give strictly positive weights. Put $D=D_0(1-\phi)$ on the first twelve slots. Skew symmetry gives
$$
 \frac{d}{d\tau}|O|^2\bigg|_{\tau=0}
 = 2g\,O^TD E.
$$
The [integer-array calculation](exact.py) verifies
$$
 [4(3+t)]^2 O^T D E = 8/5 .
$$
Thus the odd norm actually varies at the initial instant. A different positive weight sends this preparation off the two-filter surface immediately. The obstruction uses the continuous response requirement. A single isolated hold time would require another test.

## What remains free

For $g=\sqrt5$ the [inverse and motion](BRIDGE.md) give sufficiency for every pair and pulse. The negative choice works as well. Up to overall sign, use the positive encoder on $-u,-v$ and reverse both output polarizers. This reverses the signed directions in the readout, keeping the driving command fixed. The sign of the even gain relative to the odd gain is a distinct apparatus convention. The experiment uses the positive sign. No uniqueness is claimed for a nonlinear code, extra registers, loss, uncalibrated chart actions or a different actuator family.
