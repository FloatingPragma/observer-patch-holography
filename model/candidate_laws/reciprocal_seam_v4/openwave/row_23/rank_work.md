# One receiver for two moving charges

**At zero bias the receiver can use the local squared cut alone to choose the correct orientation.** A detector using the lower's position instead gives a spurious negative coefficient that changes with the launch. On the next unassisted visit the guide gives **1/108** in both cases. The squared-cut choice increases the size of that independent test by factors of 21 to 169.

[Measurements](rank_work.json) · [Calculation](rank_work.py) · [Checks](test_rank_work.py) · [Two moving lowers](pair_kick.md) · [Signed receiver work](../row_13/receiver_scale.md)

## 2a · A comparison at 3031–3030

Repeat the three [two-charge launches](pair_kick.md#predict-both-the-shifts-and-the-encounter) at bias zero. Use exactly that exterior and those 12 holders on Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Let each holder count three continuing records ABA including waits. Immediately before B compare positions 5 and 6 on that path. Their reports on fresh copies give mean squared cut C and odd exchange frequency U including electric writes. All attempts count. These are simulated follow-ups with supplied launches, exterior, coherent detector, pulse, replica and matching of clocks.

Use an isolated lower and vacancy as receiver R. Its two orientations have cuts 0 and 3. Starting at 0, one isolated visit gives transfer b=.499698076 and odd frequency u=.473490194. In [exchange units](turn_scale.md) g=π/4 on the short branch, the receiver's signed initial minus reversed price is gλ with λ=(2u−1)/b. After the pulse measure the receiver's reversed and odd rates p,w. Its loss in angular units, positive into the guide, is W=g(λp+1−2w).

Act only for one lower on this link. If it is the left member of the moving pair the two possible cuts are 0 and 3. If it is the right member they are −3 and 0. **Swap the binary value C/9 on each sharp alternative with R's orientation**, keeping each lower on its own guide and updating the cut. This uses the local cut coherently without recording the companion's location. The control swaps the position bit with R instead.

On both eligible blocks the active generator in the cut ordering is a scalar plus diag(0,9χ)−gX where X interchanges the two orientations. Other active contacts preserve eligibility and commute with this swap. The pulse therefore conserves the sum of matching B and receiver prices for a common coefficient χ. The full 132-coordinate check gives a largest matrix entry of the change below 10⁻¹², versus 1/6 for the control.

## Test the price again after disconnecting R

With Δ denoting the change across the pulse, the work estimate is

    χ = (W − 2g ΔU) / ΔC.

For the matched swap this transfers a calibration. In fact ΔC=−9p and ΔU=1/2−w identically. Agreement here alone cannot test the guide's dynamics. The next B visit can. With changes taken across that free visit alone its independent estimate is −2g ΔU/ΔC by local conservation. No receiver price enters.

| Launch pitches | Matched W | Blind pulse estimate of χ | Matched free ΔC | Blind free ΔC |
|---|---:|---:|---:|---:|
| 1/6, −1/2 | −.078705 | −.020326 | 2.581880 | .122557 |
| 1/2, −1/6 | −.085176 | −.018937 | 2.589254 | .015358 |
| 1/2, −1/2 | −.113493 | −.018219 | 2.685294 | .032602 |

After the matched swap every eligible pair starts the free visit at cut 0. Its probability of eligibility is twice the post-pulse U since the two ineligible cases are even. Thus before taking the final reading one predicts ΔC=18bU and final odd frequency 2uU. All three predictions agree within 10⁻¹². Increasing only this link's electric coefficient by 25% on the last visit leaves the receiver readings fixed, misses the odd prediction by more than .0037 and returns 1.25/108 from the free visit. The position control changes the work needed to operate the pulse. Ignoring that extra work causes the apparent variation with launch.

Each receipt lists C,U,p,w before the pulse, then three stops for each orientation choice (matched first). The stops are immediately after the pulse, after B, and after the altered B on another copy. Allow absolute error 10⁻⁶ in each reported mean including preparation. The ratio error in λ is below .0000043. In χ/g the matched work error is below .000009 and the matched free-visit error below .0000016 by direct ratio bounds. These are required sensitivities. Converting to χ also requires the common angular scale.

## Where one receiver ceases to suffice

The three blank rows give b,u and two-visit transfer v for initial cuts 0,1,−2. The latter two correspond to the two ranks at bias one. Their isolated price gaps on the short branch are acos(v/(2b)−1), since each equals √(4g²+D²) for signed increment D=g(1−2u)/b. The common zero-bias gap 1.573005 splits into 1.576925 and 1.571042. With just a local pair and one two-level receiver, fixed external readings and no other energy supply, an exactly conserving unitary can transfer energy only at equal gaps. Otherwise all four sums of eigenprices are distinct. A supplied third level suffices algebraically with energies 0 and the two gaps, by swapping the resonant pair of product levels in each rank sector. No such apparatus is inferred from the guide.

Here both charges are lowers. The pitches specify distinct preparations, with a common scale from the isolated visit. This test supplies neither a varying electric strength nor the independently predicted onset from the lightest charged excitation. The immediate work excludes preparation, switching and future changes of matching.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.rank_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_rank_work"
~~~
