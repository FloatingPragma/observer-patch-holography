# Can a seam word measure quark triality?

Two simulated observers independently programmed the five seams at level-13 cell 0, port 0 with the gauge paper's quadrupole. They found a common −120° relative phase across the whole three-colour first sector. The phase-matched detector clicked **22 and 38 times in 8,388,608 launches**. These readings bound the Frobenius distance from the ideal phased identity by **0.00881 and 0.01051**, respectively, with simultaneous 99% coverage. The upper bounds apply to every input colour in the enrolled sector. The registered real current cannot give this nontrivial centre phase at any word length. [Frozen protocol](PROTOCOL.md) · [Full detector banks](results.json) · [Finite readout identities](TrialityReadout.lean)

| Prepared specimen on the completed first sector | Measured triality, lab A / lab B | What participates in the same order comparison |
|---|---:|---|
| One fundamental | 1 / 1 | One standard three-colour coupling |
| Conjugate | 2 / 2 | The same physical pulse menu with the conjugate material coupling |
| Antisymmetric diquark | 2 / 2 | Two fundamental couplings |
| Contracted meson | 0 / 0 | A fundamental and a conjugate |
| Baryon determinant | 0 / 0 | Three fundamental couplings |
| Separable triple | 0 / 0 | Three independent fundamental preparations |
| Two-fundamental trace preparation | 2 / 2 | The same internal trace template as the meson, with both couplings fundamental |

Here 2 means −1 modulo three. All 14 first-sector held inputs inherited from the three level-13 neighbouring cells gave the predicted one-body reading after independent replay in each lab. The other 22 were in the second sector. All 22 refused first-sector enrollment and all were measured separately in their own sector, where the quadrupole leaves the real rotations intact. None returned the nontrivial phase. Each held input was independently re-prepared from its archived sector and word at the measuring apparatus. This test supplies the re-preparation and does not assert a native transport from the archived cell. [Source rows and enrollment counts](results.json) · [Sphere selector](../../assignments/colour_matter/__main__.py)

## Which operations produce the phase?

Let A be the clock plate diag(1, ω, ω²), B the cyclic shift, and ω = exp(2πi/3). The A-then-B arm gives BA while the B-then-A arm gives AB. With this convention the relative matrix R = (AB)†BA is ω²I for the ideal plates. Each arm executes the same two forward operations. Scalar phases on either A or B cancel from the relative reading. An arbitrary change of colour coordinates conjugates R and preserves its distance from a scalar. The apparatus preserves coherence between the paths and uses separate copies for the settings and the probe. A read of which order occurred would remove the interference. [Coherent two-order measurement](__main__.py) · [Proof of plate-phase cancellation](TrialityReadout.lean)

The compound pulses use 16 complete passes through all five physical seams incident at port 0. The port-current generators use the paper's Qₚ = vₚvₚᵀ/2 − |vₚ|²I/6 + I/12 on the first triplet. An optimization on the five actual seam exponentials supplies 80 forward contrasts for each plate, bounded by √2. Before finite booking noise, their phase-adjusted Frobenius errors relative to A and B are 2.11 × 10⁻⁸ and 7.11 × 10⁻¹⁰. The central scalar part of Q does not affect the order difference. Each observer independently read the settings using 2²⁴ comparison-stock SWAP trials per pulse and applied the measured value in both paths. The largest applied contrast displacement was below 0.000593. This constructive program establishes reachability at the declared tolerance with the specified completion and addressing policy. The spontaneous generation of the two words is a further physical premise. [80-pulse programs](pulses.json) · [Compiler and analytic derivative](compiler.py) · [Gauge-paper completion](../../gauge_symmetry/README.md)

## How can the observers exclude a one-colour false positive?

A uniform mixture of the three basis inputs gives the complex path fringe tr(R)/3. The detector set to phase z has dark probability p = (1 − Re[z* tr(R)/3])/2. Unitarity and |z| = 1 give the exact identity ‖R − zI‖²_F = 12p. A small measured upper interval for p therefore bounds the error of the same phased identity on arbitrary input, including inputs entangled with a passive reference in operator norm. For the real registered word the normalized trace has the form (1 + 2cos θ)/3. At either nontrivial cube root this forces p ≥ 5/12 at every depth. Replaying the optimized time slots at Qₚ = 0 gave normalized trace about 0.209 in the first sector, with imaginary part consistent with zero in both labs. [Readout proof](TrialityReadout.lean) · [Recorded quadratures and simultaneous dark bounds](results.json)

A real control composed of two half-turns, with axes 30° apart, gave the expected cube root on a circular specimen and unity on the axial specimen. Its complete-colour fringe was consistent with zero. In a second control, adding an extra path phase on idle material faked the nontrivial centre even on the full-colour test. The matched blank exposed and removed that offset. Independent scalar phases on the two compiled plates preserved the genuine signal. Reversing the paths exchanged trialities 1 and 2; dephasing erased the fringe. [Specificity control fixed before sampling](SPECIMEN_CONTROL.md) · [Controls and single-path distributions](results.json)

## Which particle claims follow?

The tensor law multiplies the centre phases. Conjugate materials invert the phase. In the declared coupling a single fundamental and a pair of antifundamentals share the same triality; a meson, a baryon and a separable triple can all have triality zero. Both a meson contraction and a baryon determinant returned unit phase on a noncentral registered word as well. The measured precursor licenses the centre character in this matter module. Hypercharge, the weak centre and the common kernel of a physical gauge group require their additional premises. [Finite centre descent](../../../../../Lean/Screen/Z6Descent.lean) · [Matter triality selection](../../../../../Lean/Screen/BaryonDimensionSix.lean) · [Gauge-structure theorem](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex)

As a second check on ancestry, the two orders of the even and odd slots from each first-pass archive word were compared directly. Neither station found a nontrivial scalar centre in any of the 36 held neighbours' words, at either Q setting. At each setting both observers certified the ordinary identity on 24 held words, and the other 12 had resolved or unresolved noncentral responses outside the identity tolerance. The registered and completed controlled programs are separate interventions on the same seam law. [Archived word comparisons](results.json)

The rotor measures a three-valued representation label. A quark flavour requires its own interaction tag. Assignment of the unmarked preparation to down, strange or bottom and of the marked preparation to up, charm or top requires further evidence; the marked sector has no positive centre reading from this program. This test measures no strong binding energy, rest mass or CKM parameter. [Charge and conjugation instruments](../../particle_properties/colour_matter/README.md) · [Related colour-quartet experiment](../../family_hypotheses/quarks/README.md)

Reproduce from the RER root:

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_discriminators.quarks --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/family_discriminators/quarks
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/family_discriminators/quarks/TrialityReadout.lean)
~~~

The module's optional `--verify-archive PATH` compares the four source rows against the mounted formation archive. Running `python -m model.experiments.mamenas_visser_family_measurements.family_discriminators.quarks.compiler` regenerates the pulse witness from its fixed target and start seed.

