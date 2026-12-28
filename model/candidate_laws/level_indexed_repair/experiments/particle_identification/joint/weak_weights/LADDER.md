# Which weak multiplet did the detector prepare?

Two single-step rates can mimic an upper weak doublet exactly. A third rate separates the following preparations when the instrument implements the calibrated ladder of a finite unitary SU(2) action. Each number is the inclusive squared transition amplitude per prepared probe, in the normalization where one downward step on an upper doublet has unit strength.

| Preparation | Up \(A\) | Down \(B\) | Down twice \(C\) |
|---|---:|---:|---:|
| Upper doublet | 0 | 1 | 0 |
| Equal shares of highest triplet and singlet | 0 | 1 | 2 |

### Bounds from the readings

In any finite unitary representation, write \(j\) for weak isospin and \(m\) for its component along the oriented ladder. For each weight put \(k=j-m,\ l=j+m\), nonnegative integers. On that weight the ladder coefficients give

\[
 A=k(l+1),\qquad B=l(k+1),\qquad C=l(l-1)(k+1)(k+2).
\]

The mean readings over the admitted preparation obey

\[
 p_{\rm upper\ doublet}\ \ge B-A-C/2,\qquad p_{\rm singlet}\ \ge 1-A-B.
\]

To check the first bound, \(B-A=l-k\). For \(l=0\) it is nonpositive. For \(l=1\) it is positive only on the upper doublet \((k,l)=(0,1)\). For \(l\ge2\) we have \(C/2\ge B\). Every nonsinglet has \(A+B=2kl+k+l\ge1\), giving the second bound. The three norm operators are diagonal in the weight basis, including the copy index. Averaging the bounds therefore allows a coherent preparation as well as a classical mixture. The [Lean proof](WeakLadder.lean) sums the inequalities without an upper bound on the admitted \(j\).

The first bound is sharp along the entire comparison in the table. Mixing a share \(p\) of the upper doublet with the control gives \((A,B,C)=(0,1,2(1-p))\). For a lower doublet exchange up and down, and measure the **two-up** strength. The resulting lower bound is \(A-B-C_{\rm up,up}/2\).

### Physical calibration and error

Identify the same enrolled preparation in the separate up, down and two-pulse trials. Independently calibrate the pulse gains, background, loss, inclusive collection over all final states and the input denominator. The required two-step strength is \(\|T_-^2\psi\|^2\), or its density-matrix average. Measure the joint sequence on the same probe, with both exposures and the intervening evolution calibrated. Dividing by the two squared gains gives this strength in the ideal ladder limit. A probability conditioned on a successful first step still needs its first-step probability. Finite-pulse corrections and any intermediate disturbance enter the error budget. The triplet control tests that the second step can register.

For simultaneous calibration and measurement intervals use \(\max(0,B_{\rm lo}-A_{\rm hi}-C_{\rm hi}/2)\) and \(\max(0,1-A_{\rm hi}-B_{\rm hi})\) as lower bounds. For example \(A\le0.01,\ B\ge0.98,\ C\le0.02\) certifies at least **96%** upper-doublet population. Postselecting detected outputs with unknown acceptance loses the inclusive bounds.

These readings certify populations in the calibrated weak action. An upper member from one copy and a lower member from another pass both population tests; lowering the first can have zero overlap with the second. A test of the chiral current matrix needs the transition into the **named** partner plus the appropriate phase comparison for any off-diagonal amplitude. Lorentz chirality, spatial spin, family identity and the relative central weights each need their own physical comparisons. [Central-weight test](CENTRAL.md) · [Two-channel neutral-current implication](../RATES.md) · [Current Level 202 gateway control](../../photon/gateways/README.md)

To propagate a population error \(\eta<1\) to a later rate, calibrate a bound \(0\le E\le M I\) for that rate on **every** admitted sector. The discrepancy from the normalized projection into the desired sector is at most \(M\sqrt\eta\). Indeed a purified input and its normalized sector projection have squared overlap at least \(1-\eta\), so their trace distance is at most \(\sqrt\eta\). If the rate operator preserves the sector, the expectation is an ordinary mixture and the sharper bound is \(M\eta\). Without a bound on the response of the contaminants, a population bound alone supplies no finite error on an arbitrary reduced rate.

Run `python3 -IBS ladder.py` for an [exact rational polynomial-model check](ladder.py), including coherent amplitudes, repeated copies and the false positive. From `Lean/`, run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/weak_weights/WeakLadder.lean` for the general inequalities. Applying either bound on Level 202 awaits a measured ladder acting on the same transported probes.
