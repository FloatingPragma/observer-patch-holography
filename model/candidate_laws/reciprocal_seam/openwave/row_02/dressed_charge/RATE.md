# Can the position of a charge tell us how fast its clock runs?

**Observers 5017 and 5019 recover 1/24 from the charged arm alone.** That is half the difference in electric work between neighbouring positions. If their position contrast also timed the moving charge, one push would predict a separate current reading. The current falls short by **0.103%** at the smallest electrode push and **0.0755%** on a second, prepared wave. Both discrepancies follow from the exchange dynamics.

[Calculated probabilities](rate.json) · [Detector](rate_reading.py) · [Independent propagation and controls](test_rate_reading.py)

## What the neighbours compare

Use the [vacancy guide](NATIVE_ARM.md) on Level 4 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Both ends of the 2661–2663 entrance recorded a strict service. The archive supplies the enrollment and that comparison. On replicas route the lower weak single onto the 66 positions and park the neutral partner at 2682. Each rightward transfer of the lower changes the receiving seam by −3 thirds of the charge unit. The experiment supplies the shutters, supporting charges, coherent launch and simultaneous exchange gain $J=1$. Each continuing comparison gives $1/3$ exposure in this apparatus.

Take the [electrode](RECOIL_CLOCK.md) for one hold. Its compensating return gives phase $q=1/18$ per pitch above the carrier $i^j$ at position $j$. A separate launch sets $q=\pi/66$ directly, the first paired phase of the [finite spectrum](BAND_EDGE.md). Neither setting assumes a momentum calibration.

1. **Choose the travelling mode.** Launch on even positions. At nine comparisons restrict to the pair 5017 and 5019 at indices 32 and 33. Read the odd fraction $P$ and, on separate copies after removing the carrier, the plus fraction minus one half $Q$. Launch fresh copies with even and odd amplitudes $\cos a,\sin a$ for $a=\operatorname{atan2}(P,Q)/2$ [as in the two-mode calibration](MOVING_CLOCK.md). No clock rate or gap enters this choice.
2. **Read the position contrast.** After nine comparisons on the travelling mode read $r=2\Pr(5017\mid5017\text{ or }5019)-1$. This signed frequency is the proposed moving rate relative to the even-only zero-push reading.
3. **Check it against work and motion.** On separate copies compare the projected return with the zero-push return in two quadratures. The negative phase divided by three gives the energy increment $K$ on the principal branch. On further copies the change in the fraction to the right of the cut over twelve comparisons, times $66/4$, gives the velocity $v$. The [return and bank readers](RECOIL_CLOCK.md#measuring-gains-on-one-branch) use no value of $r$. The receipt includes all three retention probabilities.

## One push tests the interpretation

Suppose the same free charge has rest energy $R$, total energy $E=R+K$, and a [proper clock](../../../../../../Lean/Time/ProperTimeCalibration.lean) with $r=1/\gamma$. The [four-momentum relation](../../../../../../Lean/Geometry/MassShellKinematics.lean#L56) gives $E=\gamma R$, hence $R=Kr/(1-r)$. If $q$ also measures mechanical momentum in reciprocal pitches with unit action, then $qv=c^2q^2/E=(E^2-R^2)/E$. Thus **$qv=K(1+r)$** independently of the rest energy and signal speed.

| Launch | $K$ | $v$ | $r$ | $Kr/(1-r)$ | $K(1+r)-qv$ |
|---|---:|---:|---:|---:|---:|
| One hold | 0.02775492 | 0.79861778 | 0.60019755 | 0.04166667 | 0.0000457022 |
| First paired phase | 0.02158007 | 0.75146993 | 0.65879551 | 0.04166667 | 0.0000270397 |

These are calculated means. A planted free particle passes. Erasing return interference prevents decoding. Adding five units to every energy of the occupied guide leaves the complete detector record unchanged.

The measured cuts give $M=(238-235)/72=1/24$. The [interior two-entry matrix](MOVING_CLOCK.md#two-signals-on-the-same-path) has diagonal $M,-M$ and coupling $J\sin q$ after removing its common part. Its positive line $F=\sqrt{M^2+J^2\sin^2 q}$ gives $r=M/F$ by the squared eigenvector entries, $K=F-M$ and $v=J^2\sin q\cos q/F$. This explains both the recovered $M$ and the failure of the current prediction, even at half gain. In fact

$$
\frac{qv}{K(1+r)}=q\cot q,\qquad
\frac{q^2}{3}\le 1-q\cot q\le\frac{q^2}{3(1-q^2/6)} .
$$

For $0<q\le1/18$ integrate $t\sin t$ from zero to $q$ and divide by $\sin q$. Concavity gives $t\sin q/q\le\sin t\le t$ and $\sin q\ge q-q^3/6$. The discrepancy vanishes in the long wavelength limit. The [neutral speed comparison](NEUTRAL_CLOCK.md#does-the-light-of-the-same-guide-give-this-speed) finds no light propagation along the tree. Neither a change of units nor the small discrepancy identifies a proper clock. The extended travelling wave and the prepared electric scale supply no identification or rest energy of a localized Level 202 electron.

## Resolution

The [finite-path estimate](MOVING_CLOCK.md#finite-aperture-and-counts) bounds the rescaled central amplitude error by $1.6\times10^{-12}$ through four exposures. Use the [two-entry error allowance](VELOCITY.md) of $10^{-10}$. For a prospective count test at the two exact commands, take $N=2^{41}$ accepted trials per binary setting and $d=1.35\times10^{-6}$. Across fourteen settings, conditioning on the preceding launch calibration, the failure probability is at most $28\exp(-2Nd^2)<0.01$. The two calibration lengths exceed 0.025. The angle error is at most $b=\arcsin(\sqrt2(d+10^{-10})/0.025)/2$. Rotation changes a signed population by at most $2b$, so the error in $r$ is below $2b+2d+10^{-10}<0.0000791$.

The [return and velocity bounds](RECOIL_CLOCK.md#counting-and-end-effects) give errors below $0.000001276$ and $0.000121$. Thus the absolute discrepancy error is below $1.66\,\delta K+(0.028+\delta K)\delta r+\delta v/18<0.0000111$, less than half either discrepancy. This is a power calculation. No counts were drawn. It excludes uncertainty in the applied phase and systematic errors in the physical interpretation.

Run from the repository root. The optional `--archive` takes the release observations directory for the manifest check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python3 -B -W error -m "$m.rate_reading" --verify
python3 -B -m pytest -q -W error --pyargs "$m.test_rate_reading"
~~~
