# One polarization pair measures the change of angular curvature

**On the [calibrated pilot](angular_form.md), C and D infer .08200840 per unit initial GH odd frequency. The other seven holders recover the same slope.** One fixed setting, used at two source values on fresh copies, suffices after calibration. The result is a change in the curvature of distinguishability between launches.

[Command vectors and readings](angular_meter.json) · [Calculation](angular_meter.py) · [Phase controls](test_angular_meter.py) · [Lean identities](AngularMeter.lean) · [Independent phase calibration](phase_lock.md)

## 2a · The smallest linear readout after calibration

Use the [nine-holder preparation](exchange_form.md), initial p=1/6 or 1/2 and first-return CD at 12. Put \(H=K'(p)\), and let P project onto the three modes seen at the reference. On this support D represents the derivative of the pilot scalar at the reference, \(R'=\mathrm{tr}(DH)\). Compute D from the reference alone by differentiating \(R-6=N/d^2\) in the [exact calculation](angular_sign.py). Write \(l<m<u\) for its eigenvalues and \(v_l,v_u\) for the extreme unit eigenvectors.

Set \(x=\sqrt{(m-l)/(u-l)},\ y=\sqrt{(u-m)/(u-l)}\). Use arms \(a=yv_u+xv_l\), \(b=yv_u-xv_l\) in the same phase convention. The real signed mean measures the Hermitian part of \(ab^\dagger\), exactly \((D-mP)/(u-l)\). The [trace of H](exchange_form.json) is −33/256 even with unknown reference-compatible unitary phases. Thus the two endpoint means give

\[
 R'=3(u-l)(J_{1/2}-J_{1/6})-33m/256 .
\]

[Lean](AngularMeter.lean) checks the cancellation of the off-diagonal term and recovery from the two means. The trace and weights are prior results. The [separate C reading](phase_lock.md) fixes the launch and predicts the result before changing the source. Without this final calibration, zero further readings fail to distinguish .08201 from .09836.

| Receiver sum | p=1/6 | p=1/3 check | p=1/2 |
|---|---:|---:|---:|
| CD | .00226517 | .00806755 | .01386992 |
| ABEFGHI | −.54864941 | −.55445179 | −.56025416 |

The second row uses the opposite endpoint difference. Errors at most ε in each pooled endpoint mean contribute at most 13.751ε to the slope with all inputs exact. No independence of the two groups is assumed. A relative arm reversal flips the raw change and fails the reference sign check. The [four earlier contact comparisons](colour_action.md) predict the raw slope independently. An exchange price alone cannot distinguish the reversal.

**Why use two different arms?** If only the calibrated phases remain unknown, representing the same linear functional for every allowed phase by one equal-arm sign plus a constant would require D to agree off diagonal with a scaled rank-one form in the eigenbasis of K. Indeed all three off-diagonal entries of H are nonzero and their phase differences have distinct Fourier characters. The computation checks nonzero traces of cubes of the commutators of K with H and D on the active space. A missing off-diagonal pair would make the first trace zero. A rank-one form plus a commuting correction would give a commutator of rank at most two and trace zero, hence zero second cube trace. This exclusion concerns affine recovery under the stated phase uncertainty. It does not restrict the fully calibrated pilot.

## 2b · Why a single entropy bit cannot cover every radius

At fixed angular volume \(4\pi r^3/3\) the leading boundary slope is \(-q=-(2\pi/15)r^4R'\). For twice that radius the leading slope is −16q. If the difference of the two remainders is less than 15q, no constant entropy derivative can cancel both with one positive area coefficient. [Lean](AngularMeter.lean) checks this contradiction. In particular using the same GH parity derivative ln(2)/2 at both radii fails this proposed identification for all sufficiently small radii. The [regional field theory](thermal_stress.md) instead weights stress on each region separately. Identifying the proper regions is still necessary.
