# Does the measured pressure equal work under a change of length?

**The pressure at the ends agrees with the measured score times the squared propagation speed on three standing waves.** Two proposed work laws fail. The ordinary sweep phases predict cancelling length responses on an equally occupied pair. Using the conserved score as the energy instead gives the wrong dependence on wavelength. Both tests assume the mode and ruler conventions below.

[Recorded probabilities](standing_strain.json) · [Native replay](standing_strain.py) · [Exact finite checks](test_standing_strain.py) · [Two-count source readings](short_echo.md) · [Moving groups](stress_motion.md)

## 2a · Measure the two frequencies from one end

Use the six holders 288–291–290–481–483–480, numbered from zero. Also release just the first four with the other two as spectators and the same exterior field. These are calculated Level 4 follow-ups on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. On both guides A serves odd-indexed links and B even-indexed ones, starting the link numbering at 0. One sweep takes two continuing records including waits. The archive supplies priorities and geometry of the enrolled links. Changing the release boundary supplies a different standing frequency. Neither the proper distance moved nor any switching work is assigned.

Start with all colours 1. At 288 replace the colour by (|1⟩+|2⟩)/√2. On fresh copies at counts 0,2,4,6,8 choose one receiver and measure the [X or Y sign](../row_27/local_wave.md). Give it zero weight unless the other enrolled holders all report 1. Sum every trial. The mean X plus i times mean Y gives the receiver amplitude relative to the all-1 word. The common electric phase cancels. The receipt indexes these hits by sweep, X or Y, positive or negative sign, then receiver.

For N=4 order the holders by the list 0,1,3,2. For N=6 use 0,1,3,5,4,2. These lists label the harmonics. There is no additional contact. Write ℓ for a holder's position on the list. Multiply each amplitude by cos(qℓ) and sum to get m at each sweep. Use q=π−k at the pitches below. Solve m₂=T m₁−D m₀ and m₃=T m₂−D m₁ for trace T and determinant D. Predict the held m₄ before reading it. The arguments of the two roots of z²−Tz+D, with sign reversed, give the phases.

## Three independent comparisons on the same turns

On fresh trials supply an equal mixture of the two normalized marker waves with amplitudes proportional to cos(qℓ) and sin(qℓ). Both use colour 2 among 1s. Their mixture is stationary through each layer. It gives equal weights to the two frequency branches. This preparation is distinct from the localized launch used to resolve the frequencies.

* **Pressure.** Use the [short echo](short_echo.md) from 290 through 291 to 288. With the twelve-ray match probability a after AB, the integrated sweep-mean pressure is S=N(4a−5/3) by the [longitudinal balance](stress_balance.md). On six holders the other three comparisons check the inferred odds.
* **Score.** On independent trials read the pair match frequencies in a common random basis. Each odd probability p is one minus twice the match rate. The stationary balance gives Q=Np₀₁+2Σp over all active links in a sweep. The tests check this against the original local triple operators.
* **Propagation.** Use [three fixed spinors](../row_27/cell_current.md) and measured currents at both boundaries of the central cell of the original six. Use the same interior calibration for the four-holder control. The measured v is the magnitude of the signed current per unit occupation. The two branches have opposite currents. No velocity is inferred from Q or S.

| N | k | Phase pair in radians per sweep | a | Q | S | v² | Qv² |
|---:|---:|---|---:|---:|---:|---:|---:|
| 6 | π/3 | .848062, 2.293531 | 23/48 | 7/2 | 3/2 | 3/7 | 3/2 |
| 4 | π/2 | .523599, 2.617994 | 23/48 | 3 | 1 | 1/3 | 1 |
| 6 | 2π/3 | .252680, 2.888912 | 7/16 | 5/2 | 1/2 | 1/5 | 1/2 |

## 1 · Why the transport prediction works

Each layer acts as (I+iR)/(1+i) on one marker, where R reflects the list. The two reflections compose to a one-place rotation. On the sine and cosine plane each reflection has trace zero and determinant −1. The product of the two turns therefore has D=−1 and T=−i(1−cos q). The pulse resolves both roots since m₀m₂−m₁²=sin²(q)/2 ≥ 3/8 here. Thus the phases are π/2 ± ω, where cos ω=(1+cos k)/2. They move in opposite directions between the settings. Their mean stays π/2. This uses continuous branches, with the [positive phase convention](phase_source.md) on the six.

For each link the odd rate is (1−cos(qd))/N with d its separation on the list. The path separations are 1,2,1 or 1,2,3,2,1. The sum of rates is one at every tested pitch. The dispersion derivative from the [local wave test](../row_27/dispersion_survey.md) now gives

    S = 1+cos k,       Q = 3+cos k,       v² = (1+cos k)/(3+cos k).

This proves S=Qv² on the measured standing pairs. Because the two speeds have equal squared magnitude this result is compatible with opposite streams even though the net flow is zero.

## 2b · Test ordinary longitudinal work

For a proposed effective length L, assume adiabatic mode tracking at fixed occupation with physical momentum satisfying pL constant. Assume no change of the proper time unit, dispersion, wall phases or supports except through that momentum. Then −∂E/∂log L = p ∂E/∂p. Require a common conversion between this work and the integrated pressure S. Test changes relative to the quiet uniform colour word, with any common background work subtracted. These are hypotheses about the measured turns. The different guide sizes alone do not implement an adiabatic strain.

**1. Take the measured sweep phase as energy in fixed time units.** With a common momentum p=k+α the mean phase is constant, so its work vanishes. Even allowing a different affine momentum coordinate on each branch fails. The two energy derivatives in k are ±v. For pₛ=Aₛ k+Bₛ, the factor pₛ/(∂pₛ/∂k) is k+Bₛ/Aₛ. The equal-weight mean work must therefore be a constant times v. The two six-holder readings alone exclude that relation. With speeds v,w in table order for those two rows, the maximum absolute pressure error for any common coefficient is at least

    [(3/2)w − (1/2)v]/(v+w) = .31173769…

Constant changes of phase branch or rest-energy zero cannot change the derivative. These same two launches have equal mean phase and unequal Q. A common proportional conversion from sweep phase to the time price Q fails as well.

**2. Take the conserved Q as energy.** Assume the same smooth single-marker score law on this band and one common affine momentum coordinate. The continuation Q=3+cos k follows, for instance, by averaging the two [marker scores](phase_source.md) 2−2cos θ+2sin θ at θ=π/2±ω. Work must now have the form (a₀+a₁ k) sin k for some constants. Allow both coefficients to vary freely, so even the choice of orientation is left open. At these equally spaced pitches this would require S₁+S₃=√3 S₂. The four-holder control rules out an otherwise possible line through the two six-holder readings. The smallest possible largest error is

    (2−√3)/(2+√3) = .07179677…

The bound follows by the triangle inequality. Subtract this error from each endpoint and add it to the middle reading to attain equality. At absolute match error ε the error in each S is at most 24ε. Thus ε=.0001 is more than sufficient for the latter control at exact pitch. For the first test also allow speed error. At the [fixed-input bound](../row_27/cell_current.md) of .00021 per speed, using v+.00021 and w−.00021 in the lower bound and subtracting .0024 still gives more than .308.

**Limit.** The data establish a longitudinal transport identity and exclude these two pure momentum models of work. A strain changing the local dispersion, a non-affine momentum calibration, mode-dependent boundary work or additional stress could change the comparison. The response to measured proper length and lapse, transverse stresses and physical normalization remain open for the [area and gravity test](angular_area.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.standing_strain"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_standing_strain" "$m.test_short_replay"
~~~
