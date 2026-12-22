# How much local memory do Loom signs require?

**1 · Substrate and 2a · Observer measurements.** In an isolated sequence
of two active writes the table of conditional sign probabilities has
**rank 24**. If all dependence on the first write passes through one
quantum memory, that memory needs at least five levels. A third write
identifies the three local response generators up to a common change
of basis in the ideal probability law. With the OPH cell turns as a
premise, these determine twelve labelled responses.

The [eight settled deliveries](manifest.json) contain **17 two-write
signs and one three-write sign** of this kind. They establish occurrence.
Their counts cannot establish rank 24. One comparison with the sign
law also gives an unusually low number of positive readings.

[Reader](loom_hankel.py) · [All signs, receipts and calculated checks](loom_hankel.json)
· [Tests](test_loom_hankel.py) · [Longer transported paths](GAUGE.md)

## Which records enter?

Use each home's own active origin writes, from opening or the first
write after a sign and reset. Require no load change on the first
write, and on the second too for a three-write sequence. Require a
strict repair on the last write and no odd-total transfer anywhere in
the sequence. A return after an exchange is excluded even when the
final load equals the initial load. Compare all three slots per write.

Loom's [interaction](law.py) applies a link only on an odd-total
transfer. Thus the hand stays at one home, receives three ordered
pulses per write plus its commuting clock phase and is read only
at the end. On a seam with lower address first, the local angle is
\(z=\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\) at the first end and
\(-z\) at the other. Both openings have the same electric mean.
Their difference cancels it, including after earlier link updates.
Given the opening, appointments and comparator signs, all load changes
and the stop are fixed. The magnitudes of these angles remain
independent standard half-normal variables. This uses the innovations
of the declared Gaussian instrument. Integrate out the electric and
loop reports, other hand readings and subsequent commitments.
Conditioning on their values could change the experiment.

This proves that the [isolated sign argument](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/HANKEL.md)
applies to Loom. It uses no assumption that a transported hand has the
same dynamics. The [occurrence test](test_loom_hankel.py) independently
follows the two ends of all exchanges and compares the selected sign
probabilities against the [full Loom decoder](reader.py) through each
last selected write.

## Exact implication for the conditional law

Keep the home, slot order, reset history and entire comparator sign
pattern fixed. Divide the magnitude of each of three local angles into
the five intervals \([j,j+1)\), \(j=0,\ldots,4\). Every combination
has positive probability. Other magnitudes are outside this table.
Let \(H_{ab}\) be the probability of a positive hand sign for final
bin triple \(a\) and initial bin triple \(b\). Then
\[
 H_{ab}=\operatorname{tr}(E_a R_b)
\]
with averaged effects \(E_a\) pulled back through the last write and
averaged prepared projectors \(R_b\) after the first. This factorization
uses the independence of the magnitudes across the cut. Both families
live in the 24-dimensional real space of Hermitian matrices with equal
traces on the triplet and doublet blocks. The reset ray and each
analyser have equal squared norm in the two blocks. All three port
turns and the clock preserve that relation.

Each family spans the space. A pulse has three frequencies
\(-1,0,1\) on the doublet ray, the complement and the triplet ray,
respectively. Conjugation therefore uses harmonics from −2 to 2.
The [exact Fourier calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/hankel.py) gives
24-row minors **4, 35, 93, 54, 88, 70 modulo 101**, in lexicographic
order of the six permutations of \((0,1,5)\). The [reduction](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/ALGEBRA.md)
preserves the defining algebraic identities. Nonzero minors give a
lower bound on the original rank. The clock and change of analyser
phase act by invertible common conjugations. Pulling an effect back
reverses the order and negates the angles. Negating any slot only
permutes Fourier labels. In each slot averaging over the five intervals
is invertible on these harmonics. A nonzero real trigonometric polynomial
of degree at most two with zero average under a positive density on
each interval would have five distinct interior zeros in less than
one period. Complex coefficients reduce to real and imaginary parts.
The trace pairing on this real space is positive definite, giving
rank 24 for the ideal \(125\times125\) table. Locking all three slots
to port 0 reduces the preparation span to five.

A model passing the full dependence across this cut through a single
\(d\)-level quantum memory factors the table through at most \(d^2\)
real coordinates. Thus \(d\ge5\), attained by Loom. A finite classical
Markov memory in the same class needs at least 24 states. A competing
reader with access to an earlier transcript, a correlated auxiliary
device, or a neighbour retaining the prefix can evade the factorization.
This result places a bound on that interface alone.

## Completing the three directions

Use the **one observed three-write context**, L2-7093, home 210,
writes 3–5. The order is \(1,0,5\), the local contrast signs are
\((---),(---),(-+-)\), and the analyser is X. The endpoint reported
minus. The model's probability of plus at the actual angles is 0.00122,
against 0.413 for a reset just before the last write.

Separately, calculate the ideal sign probabilities in all
\(125^3\) bin combinations of this context. The calculation uses the
three calibrated port matrices, the clock, reset, analyser and angle
law. The final recorded sign never enters the table. With signed
middle angles \(x\), choose a 24 by 24 minor \(M\) invertible at zero.
The spanning argument guarantees one because middle conjugation is
invertible. The five calibrated bin moments per slot determine both
value and slope there under the degree-two hypothesis. In signed angle
coordinates,
\[
 \partial_j M(0) M(0)^{-1}
    = E\,\operatorname{ad}_{iH_{p_j}}\,E^{-1}.
\]
The suffix effects supply the same basis \(E\) for all three slopes.
The clock and prefix cancel. A traceless block generator commuting
with every balanced Hermitian matrix commutes with all off-diagonal
matrix units, hence is scalar and zero. This representation of the
Lie algebra is faithful. The three directions generate dimension
twelve by the modular bracket calculation and the traceless block
upper bound.

Requiring the [proper cell turns](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L252)
to act by inner conjugation, the [completion proof](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/EXTENSION.md)
now applies in these sign coordinates. Only the three recovered slopes,
their order and labelled cell incidence enter the completion. The
remaining nine matrices are used for validation. The resulting Gram
eigenvalues are \(10,2,2/5\) with multiplicities \(1,6,5\).
At a test angle of 0.73 radians the largest discrepancy from the nine
held probability predictions is \(2.3\,10^{-11}\). Interchanging
labels 4 and 7 changes a prediction by 0.470. These are numerical
checks of the model calculation. The chosen minor has condition number
about 868. Estimating this inverse from signs would require a separate
error analysis. No extra pulse has been sent. The [global covering
ambiguity](SWEEP.md) remains.

## What the observers actually recorded

Receivers 0 and 79 or 319 match their active receipts against the
manifest. The count includes all origin writes up to the stop.
The intervals above do not filter the archive counts.

| Settlement | Writes | Two-write signs | Three-write signs | Positive signs |
|---|---:|---:|---:|---:|
| L1-6092 | 25 | 2 | 0 | 0 |
| L1-7092 | 6 | 0 | 0 | 0 |
| L1-8092 | 18 | 0 | 0 | 0 |
| L1-9092 | 9 | 1 | 0 | 0 |
| L2-6093 | 165 | 3 | 0 | 0 |
| L2-7093 | 87 | 4 | 1 | 1 |
| L2-8093 | 66 | 4 | 0 | 0 |
| L2-9093 | 44 | 3 | 0 | 0 |

Of 10,163 active signs, 18 qualify. Score each only once at its own
observed angles and parity. All alternatives use these same records.
Higher log gains favour the calibrated model. The last column gives
its conditional standard deviation in nats, calculated by summing
the Bernoulli log-ratio variances.

| Alternative | L1 gain | L2 gain | Pooled gain | Pooled SD |
|---|---:|---:|---:|---:|
| Reset before the last write | 0.42 | 3.79 | 4.21 | 2.81 |
| Every pulse on port 0 | 2.76 | 0.79 | 3.55 | 2.69 |
| Reverse the three slots each write | 2.29 | −0.06 | 2.23 | 2.04 |
| Constant plus probability 1/2 | 1.21 | 6.14 | 7.35 | 1.99 |
| Uniform five-level input, plus probability 1/5 | −0.20 | 0.48 | 0.28 | 1.89 |

Only home 163 at write 40 of L2-7093 gave a plus. The calibrated
prediction is 4.37 positives pooled. Given the settings and the
transaction words, the fresh sign draws are independent and never
control a subsequent transfer. Multiplying the polynomials
\((1-p_i)+p_i z\) gives probability **0.0279** for at most one plus.
This retrospective discrepancy deserves retention. The reversed order
scores slightly better on L2 and the pooled gain over 1/5 is small.
These data do not resolve the competing memory dimensions. The
conditional calculation uses no claim of independent whole experiments
across other analyses of these deliveries.

From the repository root, replay with

~~~sh
python3 -B -m model.candidate_laws.unison_loom.loom_hankel
python3 -B -m pytest -p no:cacheprovider -q model/candidate_laws/unison_loom/test_loom_hankel.py
~~~
