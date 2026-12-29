# A mass ratio from stopping work alone

Release the two tracked bodies with equal and opposite momenta in one laboratory frame. A preparation with zero total momentum and only two outgoing free bodies gives this condition if the source, mounts and any radiation leave no unmeasured net momentum. It does not require the bodies to have been at rest individually before the release. Separately stop both bodies and record **all their translational kinetic work**, \(X,Y>0\), on a common calibrated energy scale. Account for internal excitation, binding and interactions with the stopping apparatus. A subsequent reading of the same body must refer to the same rest mass.

Let \(M_+,M_-\) denote their rest energies. The two mass shells share the same \(p^2c^2\), even when the launch impulse is unknown:

\[
 X(X+2M_+)=Y(Y+2M_-),\qquad X M_+-Y M_-=(Y^2-X^2)/2 .
\]

* One measurement with \(X=Y>0\) forces equal masses, without fixing their common value. For \(X>Y>0\) and positive masses one already has \(M_+/M_-<Y/X\). Larger stopping work then means the lighter body.
* Repeat on the same two species at another recoil strength. Put \(D_i=(Y_i^2-X_i^2)/2\) and \(\Delta=X_2Y_1-X_1Y_2\). If \(\Delta\ne0\), the two readings determine both rest energies in the calorimeters' units:

\[
 M_+=\frac{Y_1 D_2-Y_2 D_1}{\Delta},\qquad
 M_-=\frac{X_1 D_2-X_2 D_1}{\Delta}.
\]

A common rescaling of all four readings cancels in their ratio. Reject a negative inferred rest energy. Proportional measurements at different nonzero strengths are compatible exactly when \(X/Y=1\), which gives equality alone; a repeated identical measurement supplies one equation. At small recoil speeds each work is approximately \(p^2c^2/(2M)\), so the rows approach proportionality and resolving two separate rest energies becomes ill-conditioned. Propagate the work uncertainties and check that the determinant stays away from zero before inverting.

For example, stopping works \((5/4,7/4)\) fit both \((M_+,M_-)=(2,1)\) and \((17/5,2)\). A second observation \((8/3,10/3)\) selects \((2,1)\). With independent errors at most 0.0001 on all four works, interval arithmetic encloses the ratio between 1.9880 and 2.0120. These are prospective calibration examples. The [exact reader](recoil.py) checks them.

On the actual [paired return](README.md) the positive-group threshold averages \((2/3,1/3)\) of a task across its three equally enrolled aims. If those numbers were the separate stopping energies of a momentum-balanced pair, the equation would require \(M_-=2M_+ + 1/2\) in that task-energy unit. If they were gains at matched changes in coasting speed, they would instead imply \(M_+=2M_-\). The inclusive threshold gives equal gains on these same arms. The observer records distinguish these work channels. Mechanical closure and an independent kinetic-energy calibration would select which mass inference, if any, they support. This comparison uses no photon scattering angle or energy-frequency assumption. [Two-angle scattering comparison](../../../pair_line/KINEMATICS.md)

A subsequent experiment supplies one common emitter. Observer 33363969 paid two branches of opposite sign and each could immediately buy one task at its first recipient. Funding the second branch only after the first reached its catcher reproduced all combined science words and terminal prices. The initial double admission distinguishes the preparations. Establishing the emitter’s inertial rest frame and accounting for any opposing momentum carried by the guide remain open. [Common emitter, first prices and delayed control](../two_products/README.md) · [Three measured outlet pairs and the recoil that cannot be ignored](../two_products/triangle/README.md)

### A held reading for the muon–electron comparison

Suppose the measured ⅔ and ⅓ on the first trial have independently been established as the stopping works of a momentum-balanced pair. The true masses are still free. In units of the common task-energy standard, a proposed heavy-to-light mass ratio r requires light rest energy m = 1/[2(r−2)] and heavy rest energy 2m+½. This permits any r greater than two. Make a second trial with the same species and the light stopping work equal to 4/3. The heavy stopping work is now a prediction. The empirical ratios below are rounded hypotheses for this test. [CODATA lepton mass ratios](https://physics.nist.gov/cuu/pdf/all.pdf#page=3)

| Heavy-to-light mass ratio tested | Predicted second heavy stopping work |
|---|---:|
| 3 | 0.81540733–0.81540734 |
| 206.7683 (muon/electron) | 0.92312085–0.92312086 |
| 3477.23 (tau/electron) | 0.92394863–0.92394864 |

The last two predictions differ by about 0.000828 of the common unit. If the first measurements and second light work were exact, an absolute error below half that separation in the heavy reading would separate the two central predictions. Errors in all the work measurements and in the ratios must be propagated in a physical test. No elapsed time appears.

Simply increasing the second recoil has limited leverage after that first 2-to-1 split. At light stopping work x greater than ⅔, the predicted heavy work y solves y(y+4m+1)=x(x+2m). Substituting y=x/2 on the left gives too little, and y=x gives too much. Thus x/2 < y < x. At fixed x the derivative (2x−4y)/(2y+4m+1) lies strictly between −1 and zero. For any higher recoil the two large-ratio predictions above consequently differ by less than the difference in their fitted light rest energies, under 0.0023 in these units. This bound applies to this first work pair and detector calibration. A lower-momentum initial comparison can probe a different part of the mass shell. Repeating several separately funded unit launches also requires measuring how many particles were stopped. [Calculation with exact bounds](held_ratio.py)
