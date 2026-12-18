# Which port settings can a Unison hand distinguish?

**1 · Substrate and 2a · Observer measurements.** This implementation enlarges the private hand of [Unison](../SPEC.md) by three levels. A load change turns that hand, each local write advances its phase and the original sign detector reads it. The twelve real controls, sector sizes, frames and access to coherent preparations are supplied. The [certificate](certificate.json) separates replay of existing journals from new, conditional sign trials. Both the original two-level implementation and this one predict the same unprogrammed journals. No comparison here measures 2b geometry.

## What survives a load change?

Fix the class of private instruments that keep a definite sharp load and make a five-dimensional input space available at *each* load. Leave the shared meters and public classical records alone. Originally each load projector has rank two on load times hand. No isometry of five levels fits in any one of its ranges. A five-dimensional subspace assembled across the three loads is cut into pieces by the very first sharp comparison. An invariant subspace carrying every native hand preparation would have to include both the reset ket and its nonparallel one-step image in every load sector. Those six independent vectors already exhaust the original six dimensions.

The three mutually orthogonal load sectors therefore require at least 15 dimensions in this class. We attain 15 with a five-level hand per sharp load. We make no lower-bound claim allowing additional coherent storage elsewhere. The code here means the available carrier and its reversible operations. The sharp sign followed by a pure reset cannot preserve an arbitrary unknown logical word. Conditional on either result of nonzero probability, every input gives the same reset ket. Even retaining the classical sign cannot restore superpositions. Preservation of a noiseless five-dimensional memory through reset remains open for a different construction.

Use the [twelve generators](../../chime/PORTS.md#which-readings-imply-the-algebra) of the [gauge paper](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L500). Only the generator matrices and algebra checks are reused. Here the hand supplies its own phase reference. There is no second path or extra detector.

    Hₚ = Pₚ ⊕ (−Qₚ),     D(s) = i ∑ₚ sₚ Hₚ
    Fₙ = (cyclic triplet shift)ⁿ ⊕ planar rotation(nπ/3)
    Vₙ = [Fₙ e₀, Fₙ e₃],     Rₘₙ = Fₘ Fₙ†

Indices start at zero. The two columns of Vₙ span the native hand at load n. Across the three possible loads their union spans five dimensions. On an actual transfer n → m use Rₘₙ, which maps both columns to their new values and acts unitarily on all five levels. These turns are in SU(3) × SU(2). Diagonalize each block, choose eigenphases summing to zero by shifting one by an integer multiple of 2π and expand the resulting Hermitian logarithm in the Hₚ basis. [The implementation](active.py) checks the resulting drive against every requested turn. The home keeps its actual incoming and outgoing loads and its existing partner readings.

Apply the common drive sₚ = θ/10 once per admitted write, including waits, deliveries and seal, with θ = π/6. Since ∑Hₚ = diag(4,4,4,−6,−6),

    U Vₙ = exp(0.4iθ) Vₙ diag(1, exp(−iθ)).

Equivalently U equals σ raised to iθ/log 3 up to phase for the supplied faithful reference σ = diag(3,3,3,1,1)/11. Each Vₙ compression after normalization has odds 3 to 1. The reference is scalar on each block and U commutes with every R. The three turns telescope even on a return to the original load. The trigger still tests each individual movement.

For home parity j, the positive projector is onto Vₙ(1,iʲ)/√2. Its complement has rank four. On a trigger use that sharp partition and separately prepare Vₙ(1,1)/√2 again. Otherwise keep the hand. Starting at reset, after g admitted writes the plus probability at a read is (1 + cos(gθ + jπ/2))/2. The identities above give the entire original conditional sign law by induction, including the case of multiple transfers within a write. Nothing in the load or corner instrument uses the hand result. Coupling the two samplers with the same sign uniforms therefore preserves the joint baseline record law. This also explains why the unprogrammed data cannot identify the extra levels.

Replay checks the shared comparisons and commitment hashes, every transfer and trigger, the conditional sign probabilities and the support of every recorded sign. The four primary folders contain 371,840 home writes and 24,875 sign reads including seals. This checks compatibility. The original sign uniforms are unnecessary for it.

## What selects a sharp update?

For incoming load n use |n⟩⟨n| ⊗ I₅ at each end. Their tensor products read the ordered pair. Balancing, frame transport, sign measurement and reset are separate operations. For either sharp partition the reporting isometry ψ ↦ ∑ₖ Pₖψ ⊗ |k⟩ gives subnormalized branch PₖρPₖ. This fixes all matrix units in its range, also with an untouched reference. The code checks 75 local load units and 102 units across six sign partitions. Tensoring the local equalities covers both homes and their coherences. The [certain-state theorem](../../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L547) says that a finite Kraus branch with the projective effect and this invariance must be Lüders. Here the reporting isometry supplies the premise. The entire read-and-reset map fails invariance. The noisy corner readings have different effects.

A phase flip inside the minus space can keep the repeat sign certain and take a known superposition to an orthogonal one. After reset this particular difference disappears. A hidden equal-drive π kick after one sharp load report commutes through the later transports. At level 0, home 8, write 1 it changes the native plus probability from 0.93301 to 0.06699 while preserving all load results. Omitting the frame movement alone gives 0.0625, omitting the clock alone gives 1. These are branch calculations. A single archived click cannot discriminate the four probabilities.

## Which directions does the detector see?

The [four conditions](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L249) concern the reversible port controls. These are the only internal continuous drives declared here. The trace Gram matrix is (4J + 6I − 4O)/5 with J all ones and O the antipodal permutation. This follows by taking the two projector overlaps in the [frame calculation](../../chime/PORTS.md#which-readings-imply-the-algebra). Its eigenvalues are 10, 2 and 2/5 with multiplicities 1, 6 and 5. Hence the twelve iHₚ give a faithful real basis of the traceless anti-Hermitian block algebra, of dimension 9 + 4 − 1. This proves reversibility and closure. Opposite-sign pulses of 2π/5 at antipodes implement rotations about those axes. The check enumerates all 60 properly oriented permutations and verifies the action by conjugation, together with all 66 brackets. This realizes su(3) ⊕ su(2) ⊕ u(1) on the specified local carrier. It supplies no dynamics of a gauge connection between homes.

For a discriminating follow-up, condition on the actual three contacts of level 0, home 8, first write. The home starts at 2, moves to 1 on its second contact and has a scheduled X sign. A matched trial inserts three additional internal exposures just before this sign. First rotate the already phased hand to (u,v)/√2 for unit triplet and doublet rays. Pulse one port through angle t. Lastly rotate the analyzer (u,iv)/√2 to the scheduled positive ket. Each turn uses the same twelve controls. The resulting observed event is the usual positive sign. These settings cost additional operations within the version. No conditional trial introduces a new load, repairs a second time or acquires a new field sample.

Put a = u†Pₚu and b = v†Qₚv. The amplitude is

    [1 + a(exp(it) − 1) − i(1 + b(exp(−it) − 1))]/2.

For its probability p(t), d(t) = [p(−t) − p(t)]/sin t = a + b − 2(1 − cos t)ab. Thus 2d(π/3) − d(π/2) = a + b. This cancellation uses the declared pulse form. At each block take the basis rays and all normalized pair sums with relative factor 1 or i. Use all nine triplet rays at fixed first doublet ray and the three remaining doublet rays at fixed first triplet ray. If a linear combination of port columns vanishes, each block's quadratic form on this list equals the same constant. The basis probes give the diagonal and the two pair sums recover each complex off-diagonal entry. Both blocks are the same scalar, which vanishes by tracelessness. Faithfulness then forces the combination to vanish.

The saved counts are simulated independent binomial aggregates on that conditional prefix. They are additional trials, outside the four primary tapes. Each of the 576 settings has 2²⁰ signs. The muted control substitutes a zero exposure for the test pulse at port 11 only, reusing the other columns and taking 48 fresh rates. It tests that pulse, with preparation and analysis held fixed. The exact control loses one rank. For 624 rates Hoeffding and a union bound give simultaneous error ε = √(log(2 × 624/0.05)/(2 × 2²⁰)) at 95% coverage. The matrix spectral error is at most 12(4/sin(π/3) + 2)ε = 0.17452. The estimated least singular values are 0.30595 and 0.00489. The positive lower bound 0.13143 resolves all twelve directions in the programmed panel. Zero remains compatible with the muted control. This uncertainty covers counting alone. Uncalibrated turns, the chosen block law and assumptions about which additional operations observers can perform remain outside it.

[Integration and replay instructions](INTEGRATION.md)
