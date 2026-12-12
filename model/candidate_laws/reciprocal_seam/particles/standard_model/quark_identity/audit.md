# Independent review of the common-turn comparison

**The six-mode result holds on the specified terminal instrument.** The measured correlations rule out two permanently unmixed three-dimensional blocks with the same history-independent reference. The three owners can be addressed as two ordinary colour stocks and one ordinary weak stock throughout the construction. Their combined response has one irreducible six-dimensional sector on the tested preparation. Multiplicity, physical spin, family and spatial binding require other comparisons.

## Same source and observer records

I re-ran the [two-repair source](../quark_flavour/PAIR.md), the [joint detector](measure.py), and both local Lean checks. The [independent calculation](audit.py) uses the archived wiring, the native Python material columns and oriented frames directly. It imports no code from the detector, its rank certificate or the weak-transfer script.

On all four hosts the two admitted services are disjoint. The first returns its partner to the second centre by the stated path. The second supplies the tested centre and its exterior probe. The union of the two birth seams and the probe and partner paths is a tree. With the face step held, two histories with identical final site charges therefore have the same seam currents. The incidence operator has zero kernel on a tree, by stripping a leaf at a time. The controls that copy a probe or path deliberately retain more information. The two unmeasured assignments of the second birth have distinct outside records even with both collar coins retained. Conditioning on one probe label before this comparison would change the marginal.

I rebuilt the integer tensor on six tips and the four weak labels from their signed assignments, including the collars. The local matrix on the unpaired centre and both its tips has trace 768 in this integer normalization, and its square equals 128 times itself. Dividing by the trace gives six equal nonzero weights. This check uses the actual exterior probe records. No independent assumption of a uniformly occupied six-dimensional index is needed.

I then exponentiated each individual colour and weak projector, obtained the 18-dimensional two-tip and centre action by a tensor product, and evaluated returns before restricting to any pair coordinates. Both the single pulse and the four-pulse letter give numerical rank 36 through words of length two. The 36 selected words reproduce the stored complex Gram to within 8 × 10⁻¹⁰ per entry, including rounding. All twelve longer histories reproduce both recorded plus probabilities to the printed precision. These are finite model comparisons with calibrated operations. They have no statistical sampling errors to treat as experimental error bars.

## A second rank certificate

The [reported panel](algebra.json) is Hermitian at the printed precision. Realify it as the 72 by 72 matrix with blocks Re G, −Im G above Im G, Re G. Multiply by 10⁹ and subtract 46,000,000 times the identity. Integer fraction-free elimination without exchanges gives 72 strictly positive leading principal minors. Sylvester's criterion puts every eigenvalue of the printed Gram strictly above **0.046**. The test does not rely on an estimated eigenvalue or on the modular prime used by the original certificate.

An error bound ε on the modulus of each complex overlap bounds the spectral norm of the 36 by 36 perturbation by 36 ε. At ε = 0.00025 this is 0.009. Thus any exact comparison within that error of the printed panel has rank 36. The conditioning statement assumes a common calibration and this uniform bound. It does not establish either from a finite sample.

For rank to exclude a pair of independent triplets, all histories must implement linear operators on the same active space, and the reference and final readout must yield its one common Gram comparison. A fixed block sum can span at most 9 + 9 matrix entries. The calibrated output sector spans at most 36 because each endpoint action preserves the odd pair and the single weak stock. Equality fills that entire matrix algebra. Once all matrix units are available, the [commutant proof](Subspace.lean) allows arbitrary operations on untouched repeated copies, with only a scalar on a single active copy. Identical repetitions and the original pair-plus-centre construction give the same readings.

The two histories use the [returned signed port calibration](../../../coupled/ELECTRIC_READERS.md). The final charge shift is determined by the initial and final weak label, and those labels are already resolved by the original exterior partner and the output. The coherent detector and charge-changing pulse are commissioned. A detector with a copied intermediate current can have a larger history span, as the rank 72 control shows. A closed free evolution of the original weak source does not perform these turns or supply the missing detector. No autonomous weak transition rate or unique constituent identification follows.

## Reproduction

Use the observations directory of release `20261203-electric-seams-v1` as `ARCHIVE`. The verified Level 1 manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

```sh
base=model.candidate_laws.reciprocal_seam.particles.standard_model
for run in quark_flavour.measure quark_identity.measure quark_identity.audit
do
    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$base.$run" --archive "$ARCHIVE"
done
cd Lean
base=../model/candidate_laws/reciprocal_seam/particles/standard_model
lean -DwarningAsError=true "$base/quark_flavour/WeakCurrent.lean"
lean -DwarningAsError=true "$base/quark_identity/Subspace.lean"
```
