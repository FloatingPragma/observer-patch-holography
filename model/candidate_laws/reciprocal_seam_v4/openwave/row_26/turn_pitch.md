# Can the local wave supply both turning settings?

**Yes on the measured envelope branch.** At each setting two opposite phase gradients give the same positive current. Their predicted bearing slopes, averaged, remove a common frequency offset even if it varies with radius. The local run measures no angular deflection.

[Records](turn_pitch.json) · [Launch and inversion](turn_pitch.py) · [Independent two-link checks](test_turn_pitch.py)

## 2a · A frequency difference, a pitch and a current

Use the [Level 4 wave experiment](../row_30/README.md#the-comparison), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Keep the charged lower, matching electric alternatives, fixed exterior per f and held colours at observers 1, 2 and 3. The five cells are (1207,1204), (1192,1236), (1239,1238), (1244,1247), (1245,1237). One sweep takes two continuing counts on each holder's clock.

From the sharp transfer p and zero-pitch half splitting δ alone, choose the positive envelope pitch k satisfying

    cos ω = cos δ − p(1−cos k),    v = p sin k / sin ω,
    α = ω/(k v) = (1−r²)/r².

The radius r in de Sitter units **labels a target**, without assigning a radius to the guide. For either charged setting α diverges at zero and is below 2.14 at k=.1. Each target has just one crossing for 0<k<π/2. At a crossing,

    d log α / d log k = (1+ω cot ω)/α − (1+k cot k) < 0

since ω cot ω ≤ 1 and α ≥ 3. The neutral ruler has no such small-pitch crossing. There p=1/2 and δ=0, hence ω≤k and α≤2k/sin k<2.01 on 0<k≤.1.

For each sign σ supply cell ratio −exp(iσk) and equal cell weights. Remove the common determinant phase of the central two-count map with positive trace, and use the internal eigenray with eigenvalue exp(−iσω). This coherent preparation uses the same calibration as the [single-branch test](timelike_probe.md). On fresh copies compare the following unconditional rates.

* At 1239 multiply the count-two minus count-one lower rate by five. This is v on **both** launches. Reversing k alone reverses the current. Holders 1236, 1238 and 1244 give the two adjacent contact checks.
* Launch the first internal site. The two [spatial projections](../row_30/README.md#the-comparison) at count two give (1+cos k)/5 and (1+σ sin k)/5.
* Launch the three internal rays Z,X,Y separately. Their central return probabilities at 2n counts sum to (1+2 cos²(nω))/5. Use n=2 on the short branch, checking n=1 independently.

| f | r | k | ω per sweep | v in cells per sweep | α | Using π+k instead |
|---:|---:|---:|---:|---:|---:|---:|
| −1 | 1/4 | .00945222 | .02588636 | .18257690 | 15 | .04500 |
| −1 | 1/2 | .02500895 | .03062935 | .40824523 | 3 | .02369 |
| 0 | 1/4 | .02835163 | .07765451 | .18259858 | 15 | .13416 |
| 0 | 1/2 | .07503076 | .09188734 | .40822076 | 3 | .06998 |

With absolute error 10⁻⁹ per probability, widen sin k by 5 times that, v by 10 times and cos²(2ω) by 7.5 times. Inverting independently places both α readings within .000030 of 15 or .0000037 of 3. These are sensitivity bounds around the calculated probabilities at the specified settings. They assume accurate launches and supply no sampling budget. Common multiplicative changes of time and length units cancel in α.

## 2b · What the opposite phases buy

Suppose both modes propagate isotropically with local canonical momentum magnitude k and Hamiltonians Hσ = U(r) + σ N(r) ω(k) in the same static metric with radial coefficient 1/F. This requires the same position-independent splitting in local units and a common phase offset U independent of momentum. At tangency orient the velocity along increasing Φ. Then pΦ=σrk, Φ̇=Nv/r and ṗᵣ=−U′−σN′ω+σNvk/r. Since cos θ=σ√F pᵣ/k, the local bearing relative to the outward radial direction obeys

    dθσ/dΦ = −√F + √F r (N′ω + σU′)/(N k v).

The mean cancels U′. This uses both actual velocities and opposite signed momenta. It removes no branch-dependent force, whole-turn ambiguity in the splitting, or variation of the local medium. In particular the local spatial fringe also admits momenta ±(π+k) with dispersion shifted by π. The last column then replaces α with the same measured hits.

An independent de Sitter blank with q²=1−r² and N=√F=q would give mean slope −q−α r²/q. Thus an angular apparatus could tune to **−2q on the blank** and freeze the setting before varying the source. The carrier interpretation in the table misses this by more than .84. This control would require independent geometry and observed bearings. At fixed r a drift δα alone changes the blank slope by −r² δα/q. The ten-holder comparison supplies neither this stability across a source change nor a long freely moving packet, curved trajectory or shared metric. No gravitational strength follows from the tuning.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.turn_pitch"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_turn_pitch"
~~~
