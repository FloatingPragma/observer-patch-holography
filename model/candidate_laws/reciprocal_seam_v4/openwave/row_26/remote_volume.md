# Can the outside readings support entropy stationarity?

**Opposite changes about the same reference give identical passive readings at P through material count 47 and opposite nonzero entropy slopes at both ends.** Any area and volume inferred solely from those comparisons also stay fixed. Through count 48 the readings suffice to reproduce the slopes. Calling the reproduced answers areas would impose the equality we want to test.

[Experimental schedule and receiver](joined_probes.md) · [Integer certificates](remote_volume.py) · [Values](remote_volume.json) · [Tests](test_remote_volume.py) · [Lean proof of the derivative criteria](RemoteVolume.lean)

## 2a · Which clocks and measurements?

Use the [same registration, arms and clocks](joined_probes.md). HGI and FBA measure the [two-class entropy](class_screen.md) on copies of the original stationary nine-colour preparation at the same cut. On **other copies** D and C operate the charged apparatus. Each copy is stopped once. P reads its exterior response after the separately marked field start. No intermediate charge histories, source labels, inside reports or preparation-dependent clocks enter P's data. These are predictions for repeated simulated trials. They concern neither a continuous movie of one copy nor the elapsed age of the Level 202 slice.

The earliest counts below refer to the latest required material mark when all earlier stops are available on fresh copies. The allowed families contain an open neighbourhood of the same reference.

| Permitted variation of the preparation | BFA slope available | GHI slope available |
|---|---:|---:|
| First four cosine directions | 8 | 9 |
| All steady cosine directions | 8 | 25 |
| All steady singlet directions | 48 | 48 |

For example, in the first two families positive P0 readings have blank probability .09014184839 at 8. The [two interfering paths](../row_27/one_sign.md) give \(dw_B=400.30121538548\ldots\,dp\). Varying sine terms can move that frequency while keeping w fixed. The last row uses **the full entropy differential**, including pair changes.

## 2b · Necessity even if the inferred volume changes

Write R for the available record probabilities. For one end let A and V be candidate proper area and volume, each a differentiable function of R. Let η be the independently calibrated entropy per area. At the uniform triple \(dS=-dZ\) by [the class balance](ClassArea.lean). Fixed-volume stationarity requires
\[
       b=\eta\,dA-dZ=0\quad\text{on }\ker dV .
\]
If \(dR(u)=0\), then \(dA(u)=dV(u)=0\) and **\(dZ(u)=0\) is necessary**. This is `RemoteVolume.blind`. Here the record map is affine. The two arms along an invisible direction give exactly identical distributions, so even the finite volume along that line is identical for every fixed reconstruction. Choosing later fresh stops using earlier replies preserves this equality by induction.

For an independent survey the test has an especially short form. If \(dV=0\) throughout, require \(b=0\). Otherwise choose a single direction j with \(v_j=dV_j\ne0\). In every other independent direction i require
\[
                       v_j b_i-v_i b_j=0.
\]
This is equivalent to \(b=\lambda\,dV\), with no fit to the force. It costs three comparisons on the four-direction test. [Lean](RemoteVolume.lean) proves both directions for first variations. A flat volume derivative alone does not guarantee a path with exactly constant volume.

## How to check the count thresholds

An independent [two-bit measurement](tagged_action.md) on the original observers gives the full slope. On a triple let Σ be the sum of its three swaps and w its switch probability. In the [class register](class_screen.md)
\[
 dZ={\ln 2+(3/10)\ln 3\over6}\,d\langle\Sigma\rangle
                   +{3\ln 3\over10}\,dw .
\]
The symmetric probability is \((3+\langle\Sigma\rangle-4w)/6\) and the mixed probability is \(4w/3\). Weighting by the unresolved terms of those sectors gives this formula. Exact permutation traces and interval logarithms give both derivative rows.

P's complete passive data at each stop reduce to the mean and square mean of T. Before 8 neither changes. On the first four contacts each link is used once, so the terminal charge layout fixes its signed charge transfers. H first gets a lower at 4. I can first get one at 5, through the same incoming lower at G. They cannot both have one before 8. Their individual early probabilities are fixed by those transfers. After 8 only material marks congruent to 0 or 1 modulo 4 touch H or I. Other layers preserve the two terminal flags. For the structural argument see the [path sum](probe_paths.md) and [sign test](../row_27/one_sign.md).

* Through 47 the two moments give 40 rows on 41 independent directions. Appending **either** entropy derivative gives a nonsingular matrix. The same line is invisible to all 40 measurements and changes both entropies. Take opposite small displacements on that line within the positive preparation neighbourhood.
* For each augmented matrix L the [integer check](remote_volume.py) finds X with \(\|X\|_F<9.1\times10^6\), \(\|XL-I\|_F<10^{-4}\) on the rounded table and last column norm below 27000. Including the [per-entry error](joined_probes.md) of \(2\times10^{-9}\) keeps the residual below 3/4. For a unit vector u on the true invisible line, \(XLu\) is the last column times \(dZ(u)\). Thus \(|dZ(u)|>1/108000\) nats per Euclidean dial unit at **each** end. This bound concerns the derivative. Its measurement requires repeated trials.
* The [21-stop certificate](joined_probes.md) proves sufficiency through 48. Restricted to the first 4 or all 20 centred cosine directions, the first 4 or 20 moment rows are already invertible. Deleting the last stop and adjoining the GHI derivative gives independent rows, by the verified right inverses. This proves necessity. The [sign symmetry](singlet_modes.md) pairs the eigenphases, and the simple spectrum and 20 independent centred cosines exhaust the cosine variations. BFA uses the single sign above.

## Why this still leaves a physical test

Once all 41 comparisons are available, weights computed from the same table reproduce both dZ rows with absolute sums about 2625 and 847. This deliberately circular control would give perfect apparent stationarity with constant V and area defined from the weights. Yet the [independently launched light pilot](../row_27/joined_light.md) gives exactly the same transfer across all 28 charge outcomes. The new information is in what is emitted.

The distinction also occurs in standard holography. [Harlow's code theorem](https://arxiv.org/abs/1607.03901) concerns entropy and recovery for specified algebras. [Jacobson's equilibrium argument](https://arxiv.org/abs/1505.04753) uses proper geodesic balls. Recovering a family of probabilities is weaker than recovery of the whole quantum algebra, and neither probability inversion nor the count of available records locates a proper boundary.

**Shortest remaining physical comparison.** On the cosine family predict \(\eta\,dA_B=(3\ln3/10)\,400.301215\ldots\,dp\) at fixed volume. On the first cosine direction the required derivatives in entropy units per unit dial are **+.0122788140 for BFA and +.0078647468 for GHI**. The two settings ±1/8 change the probability at P by .00002326718. The area prediction is a derivative at zero. Extending it to a finite difference needs a remainder bound.

Use a [weighted boundary and interior survey](rim_balance.md) identified independently of p. Reserve a change of the GHI setting alone and a joint change leaving both triples fixed. Apply the volume cancellation above if required. To predict [release and light](four_paths.md) this would still need a common metric, a physical stress calibration and the exterior implication at the same coupling. A null for one held field protocol places no general upper bound on v4 gravity.
