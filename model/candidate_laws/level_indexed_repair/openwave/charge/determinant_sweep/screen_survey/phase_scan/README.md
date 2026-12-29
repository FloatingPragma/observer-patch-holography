# How a real detector could read the winding from one working register

The [whole-screen survey](../README.md) suggested six tests if five-valent corners carry signed sixths of a turn and all other corners are flat. **Those local phase assignments can be dropped.** A detector at register 0 can, in principle, recover the winding up to overall sign using closed returns to its own register, a coherent bypass and a repeatable reference operation. The test below allows nonflat hexagons and continuously varying phases. It requires a bound on how far the true phase can turn between successive laboratory settings. [Numerical controls on the paid routes](check.py)

### Turn every observation into a return to the same detector

Denote the unknown scalar carried around contour $j$ by $z_j$, of modulus one in a common phase comparison. On an even contour register 0 receives the signal after one lap. On an odd contour the first lap ends in the other register. Continuing around the same path in the **same direction** brings it back to 0. Ordinary repair made these second laps on the prepared odd contours. Vacating just the second-lap relay preserves the first return and stops the second. [Single-grant flights and controls](../double_pass/README.md)

For this version of the proof, independently establish that each lane transports the same one-dimensional phase, up to a fixed choice of endpoint frames. Then the closed detector sees $p_j=z_j$ on even contours and $p_j=z_j^2$ on odd ones. Independent unknown phases on the two lanes would instead give their product after an odd double lap. A reversed second path would measure a different product again.

### Two real readings and a held prediction

Calibrate a normalized real visibility for a closed return on the same retained preparation. A real visibility is the in-phase component of the driven signal relative to its bypass. It requires calibrated background, gain and loss. With an unknown fixed detector offset, averaging matched forward and reverse phase readings can remove the sine contribution. [Detector calibration](../PAIRS.md)

Measure $c_j=\operatorname{Re}(p_j)$. Choose a repeatable, nonreal return $a$ as reference, for example one of the surveyed returns. Measure its real part $A$ and then $d_j=\operatorname{Re}(a p_j)$ on every setting. The composed operation must act on the same mode with the same relative gain and endpoint frame. Put $S=\sqrt{1-A^2}$. The two readings fix

$$\widehat p_j=c_j+i\frac{A c_j-d_j}{S}.$$

The possibilities are the actual phases or their simultaneous complex conjugates, depending on the sign of the reference's imaginary part. Independent choices of sign on each setting would invalidate the inference. The unit-circle check is $(d_j-Ac_j)^2=(1-A^2)(1-c_j^2)$. Applying the reference twice gives a **held third reading** $\operatorname{Re}(a^2p_j)=2A d_j-c_j$. In this proof real fringes need a common reference with resolved contrast; its angle and absolute handedness need not be known in advance.

Now construct $q_j=\widehat p_j^2$ for even contours and $q_j=\widehat p_j$ for odd ones. These are all $z_j^2$ in the same orientation. Start and end at the same calibrated empty contour. If each true single-lap unwrapped change is strictly below **one quarter of a turn** in magnitude, the principal change of $q_{j+1}/q_j$ is twice that change, up to the common sign. Sum the principal changes in turns. **The result must be an even integer. Half its magnitude is the magnitude of the original winding**, and hence determines parity. A bound on total phase travel per interval suffices. A bound solely on wrapped endpoint readings cannot exclude a hidden turn. If all sampled $p_j$ are real, the doubled phases are real too and cannot jump from +1 to −1 under that strict bound. The winding is then zero, provided the calibration actually resolves those real phases.

**The strict bound matters.** With four quarter-turn increments, the paths $0,1/4,1/2,3/4,1$ and $0,1/4,1/2,1/4,0$ have different windings. Mark the odd-index settings as odd-lane loops. Every available $p_j$ is identical on these paths, even with exact complex readings. Without a common nonreal reference, a path can be reflected on its return leg and reproduce every direct real reading even with eighth-turn increments.

### Finite precision on the survey

Suppose the errors on all normalized real readings, including $A$, are bounded by $\epsilon$, with both the true and reported $|A|\le3/5$. Clip reported real readings to $[-1,1]$. Both reference sine magnitudes are at least $4/5$. Their difference is at most $3\epsilon/4$ by the difference-of-squares identity. The imaginary-part error in the reconstruction above is at most $67\epsilon/16$; the error of the full complex value is less than $4.5\epsilon$. For $4.5\epsilon<1$ its angular error is at most $\arcsin(4.5\epsilon)$. Squaring at an even setting can double that angular error.

If the unwrapped change in $z$ per interval is at most $b$ **in radians**, the conservative bound

$$2b+4\arcsin(4.5\epsilon)<\pi$$

preserves every unwrapping choice for the doubled phase and hence the winding of the closed sweep. Use one common reading for the repeated endpoint, or qualify its identification separately. The test needs simultaneous calibration bounds for all the measured comparisons. The held reading has propagated prediction error at most $4.2\epsilon$ before adding its own detector error.

The [checker](check.py) first extracts the paid directions and source returns from the two complete spheres. It then generates **synthetic fringe targets**, using the two chart models and a third model with an extra 1/48 turn on one link between two previously flat hexagons. The three winding magnitudes recovered are 2, 1 and 1 on both screens. The test also perturbs the two real detectors by 0.02. The three constructed paths have step sizes at most 3/16 turn and satisfy the sufficient error bound. These are feasibility and alias controls. The native archives have measured transfer books, clock dates and source marks. The coherent visibilities, common physical gauge closure and identification of the measured phase with the charge theorem still need independent evidence.

If the two lanes have unequal phases, an [odd double return can supply one common reference on both lanes](DETERMINANT.md). This gives a separate test of the two-mode determinant and a lower bound on the change of the full operation at every measured lane switch.

Run `python3 -IBS check.py` here.
