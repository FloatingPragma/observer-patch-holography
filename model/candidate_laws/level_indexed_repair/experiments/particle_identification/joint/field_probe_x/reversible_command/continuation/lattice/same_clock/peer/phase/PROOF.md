# Three scalar tests force commuting answers

Use only [W’s first incoming N mark](README.md). No second receipt, door identity or prior agreement on elapsed time enters the argument.

A source Uᵢ fixes u=i and uses the two values of v equally. Vⱼ does the reverse. We count before choosing the order, with no selection on the outcome. Event probabilities are fractions of those trials.

| W event | U₀ | U₁ | V₀ | V₁ |
|---|---:|---:|---:|---:|
| NPPPN gives 2 | 1 | 0 | 1/2 | 1/2 |
| PPNNP gives 2 | 1/2 | 1/2 | 1 | 0 |
| NPNPP gives 2 | 1/2 | 0 | 1/2 | 0 |
| NNPPP gives 0 | 0 | 1/2 | 0 | 1/2 |

The first two rows alone admit the two qubit bases (|0⟩, |1⟩) and (|+⟩, |−⟩), with |±⟩=(|0⟩±|1⟩)/√2. The last two rows separate two of the four original openings.

## Which quantum description is being tested?

Suppose a single prepared memory predicts the answer to any one chosen order. It has no other preparation signal. In the proposed description states are density matrices, effects are positive contractions and probabilities are traces of their products. These are hypotheses to test. We obtain the probabilities from [native books](records.json.gz).

The same uniform mixture of the four actual openings can be grouped either way. Require the description to preserve that physical mixing operation,

    Ω = (U₀ + U₁)/2 = (V₀ + V₁)/2.

This is automatic if the description assigns a state to each opening and respects randomization. We only require the equality for these pools. Compress the effects to the support of Ω, where Ω is faithful.

## The implication

1. Certainty and impossibility put the two U supports in the 1 and 0 eigenspaces of the first effect. They exhaust the support of Ω. Thus this effect is a projection P. Likewise the second is a projection Q. Both commute with Ω and U₀=2ΩP, V₀=2ΩQ.
2. Write E for the third effect. The two zero probabilities force its range into the intersection of the ranges of P and Q. For the projection R onto that intersection we have 0 ≤ E ≤ R ≤ PQP. The last inequality follows by splitting off the intersection, where PQP is identity.
3. The third row gives Tr(ΩE)=1/4. The cross reading Tr(U₀Q)=1/2 gives Tr(ΩPQP)=1/4. Faithfulness now forces E=R=PQP.
4. Since PQP is a projection, PQ(I−P)QP=PQP−(PQP)²=0. Thus (I−P)QP=0, and taking adjoints gives PQ=QP. All four joint sectors have weight 1/4 from the cross readings. The prepared support has dimension at least **four**. A diagonal memory with one slot per opening attains four and reproduces every order.

The last row checks the opposite intersection. The first three rows suffice. With the sharp and cross readings exact, a qubit also has a quantitative failure. Let x be the mean response of E on U₀,V₀ and y its mean on U₁,V₁. The first two tests fix unbiased qubit bases, so the eigenvalues of (U₀+V₀)/2 are (1±1/√2)/2. The other average is its complement. Positivity implies y ≥ (3−2√2)x. At x=1/2 the qubit has a lower bound of approximately **8.58%** on the two excluded preparations on average. Both measured values are zero.

## If the pool names alone are kept

Equality of two averages on a limited list of detectors need not imply equality as matrices. Here is an explicit alternative if the common-mixture condition is dropped. Use four coordinate axes labelled by the openings. Represent each pool by the unit vector with amplitude 1/√2 on its two coordinates and zero elsewhere. All four vectors lie in the three-dimensional plane perpendicular to (1,−1,−1,1). Measuring the coordinate effects compressed to that plane gives precisely each pool's two-point distribution. Relabelling those outputs reproduces all ten tables and the full W record. The two density averages differ, for instance on the off-diagonal entry between 00 and 01. This fit cannot describe a common randomized preparation of the four openings.

The proof limits a particular identification of two physical readings. It neither derives the general Born rule nor forbids noncommuting measurements on a different preparation. The [operational Born theorem](../../../../../../../../../../../../../Lean/EventAlgebra/OperationalBornBridge.lean) needs a representation and implementation of effects beyond these events. The [source phase theorem](../../../../../../../../../../../../../Lean/QFT/SourcePhaseLiftBridge.lean) specifies a tomographically sufficient operator. Neither supplies an instrument that realizes it here.
