# Can both ends infer the same entropy comparison?

[Three-holder calculation](cut.py) · [Tests](test_cut.py) · [Record ceiling](ENTROPY.md) · [Gauge scope](../../GAUGE.md)

**Yes for the same exchange question.** Observers 0 and 16 can each reconstruct the odd probability on their shared contact from local marker detections and the phase settings. They can agree on its entropy without measuring that sign directly. With a different choice of interior reading, even the same complete four-word report gives another entropy derivative.

## Two local reconstructions

Use the [registered path](../../SPEC.md#the-local-comparison). A exchanges 16–12 first, then B exchanges 0–16. On fresh copies follow one marker among two identical spectators. In order 0,16,12 write x,y,z for the marker amplitudes at count one, including the matched electric readings. The colour marker and colour background have the same charge, giving outward readings (−1,−2) in A,B order. With a colour on vacancies, the three readings are (0,0), (0,−1) and (−1,−1) respectively. The calculation checks resting gradients on the whole chart. Balance the first preparation with a lower at 3, the second with colours at 3 and 4 and a lower at 5. Hold the outside fixed.

Set g = π/4 and χ = 1/108. Put d = 0 for equal charges and χ/2 for vacancies. With w = √(g²+d²), set

    D = cos w + i d sin(w)/w,      β = g sin(w)/w.

The active B matrix on x,y has first row (D,iβ) and second row (iβ,D*) up to a common phase. The shared odd probability is p = |x−y|²/2. At launch 0 applies the phase ±i D*/|D| conditional on its marker. It commutes with A. Supply the coherent phase operation and compare the setting labels after the trial. At count two, 0 and 16 have local detection probabilities I± and J±. Write X=|x|², Y=|y|² and R=Re(x*y), with * denoting conjugation of x.

    I± = |D|² X + β² Y ± 2 β |D| R
    J± = β² X + |D|² Y ∓ 2 β |D| R.

Use separate count-one copies to measure X at 0 and Y at 16. Each observer solves its own two equations for the other population and R. Each obtains p = (X+Y)/2−R. No location measurement interrupts the two-contact trial. The code pulls both estimators back to launch and checks equality with the odd projector as matrices, covering every mixture on this subspace. For equal charges **I− = J+ = p**. These are matching probabilities on separately labelled copies. No equality of individual clicks on different copies is implied.

For example, in the equal-charge one-colour experiment let P project onto the uniform vector on the three positions. The supplied mixture ρ = uP + (1−u)(I−P)/2 commutes with both generators. Both local estimators give (1−u)/2 for every u in [0,1]. With the exterior reporting only marker presence at 12, the joint probabilities are p, 2/3−p and 1/3. All three are equal at u = 1/3. The exchange-sign interior then has completion counts 1 and 2 and entropy derivative ln 2 per unit increase in p. The matched settings of this probe are extra operations on copies. The unprobed mixture itself is invariant.

## A family with identical position records

As a different trial prepare the marker in the equal superposition of colours 2 and 3, on colour 1 or vacancies. Choose the incoming amplitudes by inverse A so that at count one

    x = z = cos(t)/√2,    y = exp(i arg D) sin(t).

This is a supplied two-sided variation. The original middle amplitude before A is D* y−iβz up to phase. The final left amplitude after B is Dx+iβy up to phase. Both squared moduli are even in t, as are all location probabilities at counts 0,1,2. Without the phase scans, a sharp address reader cannot see the change of sign of t.

The two separate odd probabilities are equal since x=z. The mean electric contribution is 5χ or χ respectively. Both contact prices at the middle count are that contribution plus 2g p. At t = 0, p = 1/4 and p′ = −cos(arg D)/√2. The binary entropy slope is therefore ln 3 times the contact price slope divided by 2g.

**An agreement control.** The two estimates of B above concern the same observable. Exchanging A for B changes the question. In the marker coordinates the odd vectors (0,1,−1)/√2 and (1,−1,0)/√2 have overlap −1/2. Supply two sequential projective sign measurements, A then B, at the middle count. For x=z the probabilities in order odd-odd, odd-even, even-odd, even-even are p/4, 3p/4, p/4, 1−5p/4. The disagreement probability is p, and the second odd probability is p/2. Equal marginals on undisturbed copies alone cannot identify a common recorded event.

## What is invariant under a change of description?

At count one the B sign and the colour reading at 12 commute. Their four possible joint outcomes are odd with background, even with background, even with 2, even with 3. With b=|z|² the probabilities are p, 1−p−b, b/2, b/2. All four equal 1/4 at the reference. On this specified register the completion identity in [the regional derivation](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016) gives two comparisons.

| Interior question | Exterior completion counts | Interior entropy slope at zero |
|---|---|---|
| B odd or even | 1, 3 | p′ ln 3 |
| What does 12 read? | 2, 1, 1 | 0 |

Both keep every joint outcome. Both completion slopes cancel their own interior slopes. A bijection preserving the interior question preserves its fibres and their sizes. Switching which observer's reading defines the interior changes those fibres. An area inferred from the exchange comparison therefore cannot be assigned to every choice of interior without specifying the region and the comparison map.

**Colour control.** A common change of basis on colours 2 and 3 with the corresponding detector transformation preserves the readings. Rotating the detector alone by π/12 changes the two conditional tip probabilities to 3/4 and 1/4. All four outcomes remain possible, the odd probability stays fixed, and at the reference the full joint distribution ceases to be uniform. The binary sign still saturates its coarse completion bound. This explicitly separates a coordinate change, a changed instrument and the choice of interior question. No change of the registered gauge service is involved. This one-marker sector cannot certify the full [twelve-current comparison](../../GAUGE.md).

These results do not identify the contact price with regional stress or the completion slope with measured proper area. The clock alignment, supported coherent preparations, phase reference and terminal instruments are supplied.

## Replay

Level 1 release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the wiring. Run from the repository root, omitting `--mounted` for the deposited chart.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.cut --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_cut.py
