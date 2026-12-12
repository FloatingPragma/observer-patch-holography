# Can the other member of the pair calibrate recoil?

Two receivers can infer **$1/24$** using energy gains of the charged lower and its neutral partner. They need no band centre and no absolute energy zero. A second and a third impulse agree. A separate velocity comparison passes. Yet the neutral energy fails an additive impulse test by more than **0.117**. The calibrated quantity is a guide response. Identifying a physical momentum takes another premise.

[Impulse and partner transfer](impulse.py) · [Clock and inverse](recoil_clock.py) · [Controls](test_recoil_clock.py)

[Independent speed check](VELOCITY.md). The lower gains energy and slows between the nine- and eighteen-hold comparisons. The two lower readings alone exclude a common positive relativistic shell if they give kinetic energy and full speed in the same frame.

## One source and three pushes

On the [zero-field vacancy preparation](NATIVE_ARM.md) of 2661 and 2663 keep the lower at 2661 and its upper at 2682. This is a replica on Level 4 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Add the enrolled link from 333 to a parked upper at 335. Close its other contacts. Use the same c4 electric meter and one free step per continuing comparison at observer 5017, matched across the active owners. Keep the 65 mobile contacts on release. The intervening gates, coherent controls, compensation, matched clocks and simultaneous release are supplied.

For a lower at mobile position $j$, the measured squared field totals alternate between 238 on even sites and 235 on odd sites. Move colour 1 at 2669 to 335 by interchanging the endpoints through all 66 sites. Retrace all except the final link. This restores every mobile label and reduces each forward cut by one. The new totals exceed the original ones by exactly $261-6j$. Hold the tilted field for $n$ comparisons, then reverse the exchange schedule. Use $18-n$ ordinary waits before the tilt. Suspend mobile exchange throughout. The voltage difference changes the work per pitch by $-1/6$ in the neutral energy unit.

For the neutral trial, after the push exchange the mobile lower with the stored upper through the intervening vacancies. Use a coherent position control and clear it by the final occupied site. Pad to 131 comparisons with waits. Match the duration on the charged trial. The mobile upper now has a fixed total of 247 at every position. The transfer and the path to the electrode each have position-dependent phases. Subtract the measured zero-push phase at each site, using the same correction at every strength for a given stock. Remove the common phase at site zero, including any phase between the two alternatives of the kinetic comparison. These controls supply a calibrated phase reference. Timing or recording the individual routes during the test would spoil it.

The remaining pulse multiplies each position by $\exp(iqj)$, $q=n/18$, from the change in field action over $h=1/3$ per comparison. Use $n=1,9,18$. Two corrected nine-hold operations compose to the eighteen-hold operation. This identity concerns the relative phase gradient and can be tested on a superposition of adjacent sites. It provides no mechanical momentum calibration by itself.

## Measuring gains on one branch

Begin with carrier $i^j$ and real even and odd entries of squared norm one, divided by $\sqrt{33}$. Apply the pulse above. For the lower, obtain the moving entries from the [two local calibration measurements](MOVING_CLOCK.md#two-signals-on-the-same-path) on 5017 and 5019 after nine comparisons, on fresh copies at each strength. Use the even entry alone at zero push. For the upper use equal positive entries at every strength. It travels to the right already at zero gradient. It supplies a timing signal.

Compare the accelerated and zero-push preparation of the **same member** in a controlled superposition. After nine comparisons select the two-site cell at indices 32 and 33. Project on the respective normalized launch vector on that cell, undoing the two carrier phases and the two entry rotations coherently. Use dressed swaps on the two field words. For the two projected amplitudes $a,b$ read $2ab^*/(|a|^2+|b|^2)$ in two quadratures. Minus its angle divided by three gives the energy gain. The branch is fixed by the pulse range and spectrum below. Position and projection failures stay in the reported totals. Measure velocities on separate copies by the change of right-bank occupancy over twelve comparisons, multiplied by $66/4$.

Write $K,v$ for the lower readings and $P,V$ for the upper readings. With $J$ the lower exchange gain, unit upper gain, and $M=1/24$ from the alternating electric comparisons, the interior predictions are
$$
K=\sqrt{M^2+J^2\sin^2 q}-M,\quad P=\sin q,\qquad
v=J^2\sin q\cos q/(M+K),\quad V=\cos q .
$$
They follow by diagonalizing the [two-entry propagator](MOVING_CLOCK.md) on the positive branch. The carrier label and all energy offsets cancel out of the time difference. The numerical test uses both actual end terms on all 66 positions, including the unequal baselines of the two trials.

## A successful prediction and a failed calibration

If $P$ gave mechanical momentum times one common speed, the [mass-shell increment](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) would give $R=(P^2-K^2)/(2K)$. At unit gain this expression equals $M$ for every tested pulse. The independently acquired velocities obey $(R+K)v=PV$. These identities predict the last two charged gains and currents using the first inferred $R$ and the corresponding neutral readings. They use a speed $V$ that depends on the selected signal.

| Holds | Lower gain $K$ | Upper gain $P$ | Lower velocity $v$ | Upper velocity $V$ | Inferred $R$ with counts |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.027755 | 0.055527 | 0.798618 | 0.998457 | 0.041581 to 0.041780 |
| 9 | 0.439566 | 0.479426 | 0.874287 | 0.877583 | 0.041624 to 0.041721 |
| 18 | 0.800835 | 0.841471 | 0.539641 | 0.540302 | 0.041624 to 0.041718 |

The first four numerical columns are calculated means. With half gain on the charged release, retaining the same impulse, neutral reference, signs and routes, the three inferred values are about 0.17927, 0.46913 and 0.73836. There is no common value in the simulated intervals.

A second test asks whether the number assigned to a push adds under composition of these same phase operations. The two nine-hold readings sum to $2\sin(1/2)$ and the combined push gives $\sin(1)$. The difference persists with all three count errors included. Assigning the additive gradient $q$ instead, with unit speed from the zero-gradient neutral signal, gives about 0.04172, 0.06459 and 0.22393 at unit gain. Decreasing the push makes the calibrations approach one another since $\sin q/q$ tends to one. The experiment excludes interpreting the measured neutral increment as an additive transfer for this apparatus. It leaves the low-gradient inertia and other physical recoil mechanisms open.

## Counting and end effects

The [finite-path bound](MOVING_CLOCK.md#finite-aperture-and-counts) applies also to the upper with $M=0$. The control uses 48 binary frequencies, $2^{34}$ accepted inputs each and seed 2669335. The negative binomial simulation records failure totals. These large counts specify an ideal precision example. By Hoeffding, all frequencies are within $0.00002$ with probability above 99% including conditional trials. The norm of the two calibration readings exceeds 0.0124, so half the angle error is bounded by $\tfrac12\arcsin(\sqrt2(0.00002+10^{-10})/0.012)<0.00118$. The resulting error in velocity is below $2(0.00118)+33(0.00002)<0.0031$.

For an angular error $\delta$ in the launch, the projected return has weights $\cos^2\delta,\sin^2\delta$ on the two frequencies. Its complex error relative to a pure return is at most $2\delta^2$ before conditioning. Conditioning changes the real normalization and preserves the angle. Visibility exceeds 0.999. The phase error including counts is at most $\arcsin(2\delta^2+10^{-10})+\arcsin(2\sqrt2(0.00002)/0.999)$. Division by three gives an energy radius below 0.000022. All expected phase differences are between 0.025 and 2.53 radians. The inverse increases with $P$ and decreases with $K$, giving the reported intervals from opposite endpoints. [Reproduction](README.md#reproduction)
