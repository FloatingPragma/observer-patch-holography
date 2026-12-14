# Which modular flow matches the record clock?

**The local comparison works.** One calibrated contact advances by a modular parameter of magnitude 2.85561673. Keeping the contacts in order recovers the v4 motion, including the sign correlation .48205755 after two records. A [single modular flow of the whole five-holder reference](modular_rate.md) fails that comparison on the tested range.

[Phase proof in Lean](PairClock.lean) · [Replay](pair_clock.py) · [Records](pair_clock.json) · [Checks](test_pair_clock.py)

## What OPH already establishes

The [record-clock proposition](../../../../../paper/executable_observer_construction.tex#L1543-L1583) counts one committed outcome per active transition. Its two-mode reference gives a phase increment θ/log 3. A wait counts here when the continuing v4 program records it. An idle holder has no local exchange rotation. A sealed journal stops.

The [clock criterion](../../../../../paper/executable_observer_construction.tex#L1231-L1253) compares the logarithm of the chosen faithful reference with the generator on the chosen observable algebra. The [operational clock definition](../../../../../paper/observers_are_all_you_need.tex#L502-L520) additionally asks for an instrument and a calibrated correspondence. The theory distinguishes counting records, calibrating a phase and inferring proper time.

## 2a · The v4 comparison

Use the [live Level 4 bridges](shared_relays.md) 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups on the [common reference](overlap_reference.md). Measure each sign just before the contact on separate undisturbed copies. Each active pair has marginal

    σ = (1−p) P₊/6 + p P₋/3,      p = .2238760453.

P₊ and P₋ select even and odd exchange. Common colour rotations give uniformity within each part. The triple reductions and their [branch weights](patch_charge.md) give the same odd rate on the four visits. The [repeat test](live_source.md) checks p independently. The gap of −log σ is s = log[(1−p)/(2p)] = .5500725326. Excluding the common electric part the exchange generator (π/2)P₋ equals **(π/(2s))(−log σ) plus a scalar**.

For the convention σⁱᵘ B σ⁻ⁱᵘ on effects, the signed increment for the Heisenberg action of the v4 gate is u = −π/(2s). Equivalently exp(−i |u| (−log σ)) on amplitudes has odd relative phase −i. The [Lean calculation](PairClock.lean) proves the gap formula and its substitution through any ordered sequence. It uses the supplied pair spectra and phase law. Different contacts need not commute.

On 291–290 alone start with ordered colours 1 and 2. In the even and odd basis the two analyser probabilities are (1+cos θ)/2 and (1+sin θ)/2. They give .5 and 1, fixing θ = π/2 on the declared short branch. The second analyser needs coherent access and a phase standard. Apply the resulting increment with the four reference marginals, first on links 1 and 3, then 2 and 4. Keep these generators fixed for changes of input. Each participant counts its own continuing records, with alignment and preparation supplied.

| Sign product on 481–483 | Two records | Four records |
|---|---:|---:|
| Reference | .48205755 | .38414362 |
| 1% change | .47992928 | .38325891 |
| Second harmonic | .48852459 | .45686475 |

The [direct check](test_pair_clock.py) retains all four joint signs and verifies six preparations and all 243 basis columns of the release. Applying all four generators simultaneously gives .52506955 for the first reference comparison. Reversing the phase sign gives .45737344. The second harmonic has different active rates .178689 and .237705. Rebuilding the reference from each input changes the predicted dynamics. A completely uniform pair has zero modular gap.

## 2b · Scope

This decomposition of the colour action uses the reference for each calibrated contact, even when the input has correlations across pairs. It gives no identity with the logarithm of the correlated five-holder reference. That stronger assumption is unnecessary for [the gravity theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). The proper lapse, physical stress and area calibration need independent evidence. The [local beats](pair_beat.md) and [tagged intervals](../row_27/paired_tags.md) test clock-rate interpretations separately.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.pair_clock"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_pair_clock"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/PairClock.lean)
~~~
