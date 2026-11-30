# Test reordered blocks and return commutators for a cubic centre

Either primitive cubic phase is excluded on **1,052,676** paired compositions of the archived held turns. The tested families swap the two halves of a forward word or form their return commutator. At three keyed offers a commutator gives \(+2.094361613\) radians with 75.5% all-zero terminal-work weight. Both observer banks separate it from the positive cubic target. A supplied cyclic address reference yields that exact target on both marked and clear material with the work bin unchanged. [Protocol](DESIGN.md) · [Counts and exact enclosures](records.json.gz)

## Compare different orders of the same turns

Reuse two independent enrollments of the sweep-48 transported pair and the complementary sharp-work code. Both logical limbs assign one rung zero and one rung one to the two local copies at each endpoint. The supplied coherence-preserving total-rung check selects those limbs without reading which copy carries each rung. Keep the original commissioning histories, unsuccessful preparations, four terminal matter rungs and four work debits. The work meters identify the input and output levels on each copy. [Original enrollment](../ranged_extraction/README.md) · [Complementary code and work read](../work_compatible_centre/README.md)

At each stop split its original posted word into its first floor-half sweeps \(A\) and all remaining sweeps \(B\). The half-order swap applies \(B\) then \(A\), retaining the orientation of every native turn. The return commutator applies \(A\), \(B\), \(A^\dagger\), then \(B^\dagger\). Order control and the adjoint replays are supplied. At each keyed placement pair independent moved and home stops 0–512 within each family. Hence there are 263,169 pairs per placement per family.

The independently replayed protected word and the sensing word each meet their own adjoint reference. On the full all-zero terminal-debit word, the two logical limbs have the equal diagonal-product amplitude of the original two-copy protocol. Interim work can still distinguish competing histories. To test that, keep sharp work at the midpoint of the composed schedule as a separate comparison. This cuts between \(B\) and \(A\) in the swapped word and between the forward and adjoint halves in the commutator.

## Exclude both roots on the registered families

Directed enclosures of each defining sector rotation propagate through the posted prefixes, their transposes and the two changed orders. The prefix and suffix are reconstructed from the same ordered readings. Orthogonality bounds the multiplication error at each step without amplifying earlier operator error. Its largest certified radius here is below \(5.154\times10^{-48}\).

On a nonzero ready bin the real middle-rung factors cancel from the forward-to-adjoint phase ratio. Write the product of the circular return components as \(z=x+iy\). An exact primitive cubic phase requires \(y=\pm\sqrt3x\). The deposited grid intervals exclude zero for both residuals at every paired stop. The smallest certified absolute lower margin exceeds \(1.0581\times10^{-9}\). A separate integer decoder checks \(y^2-3x^2\ne0\) from the same prefix enclosures. This extends the previous fixed-prefix exclusion to two explicit new orders. Mixed orders, longer adaptive schedules and new couplings remain open. [Preceding signed-root proof and rotation bounds](../exact_centre_echo/README.md) · [Integer certificate and records decoder](verify.py)

## Read held lamps against the independent cubic reference

The prospective lamp read uses a retrospective numerical selection of stops. The closest numerical half-order swap at two keyed offers is 302 moved sweeps and 508 home sweeps. It misses the negative target by \(5.4294\times10^{-6}\) radians. The closest commutator there is 24/410 and misses the same target by \(8.6345\times10^{-6}\) radians. Both have more than five percent ready weight. These near matches are excluded by the interval certificate. The sampled settings additionally require a predicted chord gap of at least \(3\times10^{-5}\) for the available detector resolution.

At three offers the selected return commutator uses stops 260/243. Its phase misses \(+2.094395102\) by \(3.3489\times10^{-5}\) radians. The independent stations record 902 and 883 root-dark clicks in about 3.14 trillion ready reads each. The forward and protected phase intervals each miss the installed marked-root interval at simultaneous 99% coverage. Copying the midpoint work words leaves visibility about 0.8039 on this panel. The two sampled half-order comparisons leave about 0.0621 and 0.2247. Replaying the same postings on a supplied clear comparison gives different ordinary phase readings.

The source-blind positive control shifts a three-path Fourier address register cyclically. The shift has the signed primitive cube root as an exact eigenvalue on its selected reference line. The prepared reference line is supplied independently of the transported material. The shift gives zero root-dark clicks on both marked and clear arms and leaves every marginal matter and work bin unchanged against its own parked reference. This attributes the exact phase to the supplied address control. These are independently seeded finite-law counts, with \(2^{62}\) starts per commissioning fill. The original archive supplies the settings and histories. [Finite cyclic-phase and work identities](NativeCentreComposition.lean) · [Archive and detector replay](__main__.py)

**OW-22 remains Partial.** The work-compatible code excludes exact cubic action on both newly tested composition families. The observed cyclic control is compatible with the entire terminal work record and source-blind. A native source-linked cubic action outside the excluded families, independently protected phase references, separately recorded shared load and physical distance remain open.

From the RER root, run the archive replay, integer and count decoder, and finite identities.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.native_centre_composition
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.native_centre_composition.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/native_centre_composition/NativeCentreComposition.lean)
~~~
