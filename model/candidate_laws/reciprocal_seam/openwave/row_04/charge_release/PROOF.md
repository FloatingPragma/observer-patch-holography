# Derivation from charge records to a distant electric test

The [registered comparisons](../../../SPEC.md#declared-construction) supply the echo and the calibrated chart, time correspondence, phase convention and transverse vacuum. The [quantum flight proof](../quantum_flight/PROOF.md) gives the free oscillator rotation. The [pair derivation](../../row_23/released_onset/PROOF.md) gives the conditional charge displacement. We add a coherent measurement of a **total**, a reference qubit and controlled phases before release. This experiment compares fresh simulated copies. It does not read hidden charge labels from the archive. The [records](electric.json) are expectation values with a specified resolution. They are not samples from a laboratory detector.

## Preparation

Use the same three contacts as [phase memory](../released_memory/README.md). Put doubles at 1, 10, 25 and vacancies at 3, 11, 66. The first nine other owners by address receive +1 in thirds, cycling through the three colours. The remaining holders are neutral upper singles. On this stock word all 102 other primary comparisons are quiet, including after any of the three contacts has completed. Each double and vacancy has a single strict comparison. Check both collar outcomes and keep the coin coherent. The sign convention absorbs the singlet minus at each moved word.

Let B be outward incidence and C signed face boundaries. For charge q, the stationary gradient E₀ solves BE₀=q with CᵀE₀=0 and zero magnetic displacement. The prepared transverse field is in its declared ground. At each strict contact the changed word translates the corresponding electric reading by 3. The labels unchanged and moved have amplitudes 1/√2. Coherently count how many moved. Keep the outcome one, probability 3/8. Erase all working copies of the positions. Reading three positions and forgetting them would destroy the interference. This filter is supplied.

On the retained three words, write Q for the real 3×2 matrix with columns (1,−1,0)/√2 and (1,1,−2)/√6. The subspace is orthogonal to the common direction. A qubit controls multiplication of the three moved positions by (1,ω,ω²) or its conjugate with ω=exp(2πi/3). These two columns, divided by √3, form an orthonormal basis for the same subspace. Starting the qubit in the equal superposition and changing its local measurement basis gives the joint coefficients Q/√2. The retained qubit is a reference. There is no subsequent reference interaction with the source or receiver. This prepares an entangled test input in a **dressed** charge code. The launch electric translation is part of its definition. There is no claim of an initially bare material qubit or an unknown input delivered independently of selection.

Wait one common local record on these coherent openings. For each moved link i, its first relative phase is

    θᵢ = h (9 + 6 E₀ᵢ) / (2κ) = 1/12 + E₀ᵢ/18.

This follows from the difference of electric squared norms in the c4 factor, with h=1/3, κ=18. The gradient remains stationary. The change on the seam decomposes into longitudinal and transverse parts, whose squared norms sum to nine. The [direct launch calculation](acquire.py) adds the linear term. On one bank compensate only the measured E₀ᵢ/18 rotation using a supplied phase at the inverse. The common 1/12 drops out. Keep a second bank uncorrected. The target openings, phase control, inverse operations, reference and blank flags are assumed coherent across the three contacts with no extra intervening field step. The comparison does not derive that apparatus.

## Return to blank and release

On the free oscillator basis write R=diag(exp(−iφⱼ)). If αᵢ is the normalized transverse displacement of the sharp 3-unit kick, the inverse removes the initial translation. The remaining displacement is dᵢ=(R−I)αᵢ. The [independent recurrence](test_release.py) gives the same electric change by starting with the sharp kick, stepping once and subtracting that kick. Divergence returns to the original charge. The phase above includes the Weyl product. A successful inverse restores the strict blank of the apparatus, including the original double and vacancy. It does not erase an external path report. No primary service is re-enrolled. Release starts **after** this operation. There are no further exchanges or driving pulses.

For either input word the blank port of c1 has amplitude 1/√2. Select three blanks. The successful branch is proportional to

    Σᵢᵣ Lᵢᵣ |r⟩ |dᵢ⟩ / 4,

with L=Q or Lᵢᵣ=exp(−iθᵢ)Qᵢᵣ. With Hᵢⱼ=dᵢ†dⱼ and Mᵢⱼ=exp(Hᵢⱼ−(Hᵢᵢ+Hⱼⱼ)/2), its probability given the initial filter is Z/16, Z=tr(L†ML). The probability per prepared triple also includes 3/8. The other 26 outputs of the three compressed inverses are included in the normalization check. If the address is copied, the off-diagonal overlaps vanish. With no interval before the inverse, all d vanish and Q's column sums give zero successful amplitude. With no inverse, the orthogonal stocks themselves preserve the path information. Tracing the stocks leaves a mixture of products of the reference and field. This is the [intact-endpoint exclusion](../released_memory/ORDINARY.md#why-the-phase-has-no-independent-distant-reader) applied to each cross term.

The one-quantum projection has amplitude matrix T=d diag(exp(−Hᵢᵢ/2))L where d has the three displacement columns. Its weight is tr(T†T)/Z. The extreme probabilities over logical inputs follow from the generalized eigenvalues against L†ML on the two-column preparations. The predicted pair of orthonormal packets U is the polar factor of dQ. Against the maximally entangled reference and the two propagated packets the squared overlap is |tr((RⁿU)† RⁿT)|²/(2Z). The [scalar rotation](../quantum_flight/Flight.lean) preserves it for every available free wait. This is a calculation under the source model. The distant test below can reject a separable output without inferring this number from the receiver.

## One pair of outside observers

Observers 52 and 56 see opposite views of one signed seam. The lesser of their graph distances to any source endpoint is seven, the unique maximum. This is a contact separation. Use no ruler or travel time inferred from that number. At a chosen count t since release each reads the same oriented electric value up to sign. Subtract the stationary gradient before squaring. Normalize by the vacuum deviation. On the calibrated chart this is

    X(t) = Σⱼ cⱼ [exp(−itφⱼ) aⱼ + exp(itφⱼ) aⱼ†],    Σ cⱼ² = 1.

On separate copies the retained reference returns a sign along each of X, Y and Z. The observers can compare the mean square and its signed means afterwards. The [portable reader](listen.py) combines these four real numbers into the 2×2 reference matrix of X(t)², using the Pauli expansion. It also reads the reference marginal. Each measurement uses all heralded copies at its setting. The choices of measurement settings must be independent of the herald and the receiver cannot select its outcomes by reference sign. The design assumes the **same** prepared ensemble and free law at all waits. In the source calculation the coherent pair of histories i and j contributes

    ⟨dⱼ|X(t)²|dᵢ⟩ = Mⱼᵢ [1 + (uᵢ(t) + conjugate(uⱼ(t)))²],
    uᵢ(t) = Σₖ cₖ exp(−itφₖ) dₖᵢ.

This is the acquisition formula. The detector inversion uses neither u nor M.

## What rules out a replacement?

For an arbitrary field output ρ jointly with the reference, assume finite second moments and the trusted mode and clock calibration. Define reference blocks

    Bᵢⱼ = cᵢ cⱼ Tr_field(aⱼ† aᵢ ρ),     L = tr B.

Here L in the receiver calculation is a scalar. B is positive since it is a Gram matrix of annihilated vectors on any purification. A separable output gives a separable B across the reference and the mode index. This follows by applying the positive map to each field factor of the mixture. No number cutoff or single-quantum assumption is involved.

Subtract the reference marginal from the measured square matrix and divide by two, giving Y(t). The identity term cancels by the commutator. The constant coefficient is Σ Bᵢᵢ. Ordered differences φᵢ−φⱼ have coefficients Bᵢⱼ for i≠j. There are also positive and negative sums from the two-annihilation and two-creation terms. Treat all of them as unknowns. There are 1 + 650 + 702 = 1,353 distinct harmonics. The 1,353 programmed waits are on independent copies, never a movie of repeated invasive reads. This count matches the full scalar interpolation problem. We make no minimum claim for testing just one inequality.

Let D be the previously computed 2×26 contraction given by the polar factor of the two predicted local amplitude rows (dQ)ᵀ diag(c), scaled by 1−10⁻⁷ and rounded. Its two singular values are at most one, checked after rounding. For any product vector, squared overlap with D viewed as a vector is bounded by the product of squared norms. Hence for separable B the full overlap ⟨D|B|D⟩ is at most L. Dropping the unknown positive diagonal blocks gives the measured witness

    W = Σᵢ≠ⱼ Dᵢ† Bᵢⱼ Dⱼ − L ≤ 0

for every such output. Dᵢ denotes a column. A positive lower bound rejects a source which merely measures the logical input and prepares a new signal, even with a probabilistic success flag, provided no other entangled resource couples the reference to the output. Heralding on the input and announcing its result cannot entangle product outputs. The inference concerns the joint field detected through the calibrated time comparisons. One local sign or square alone does not establish it.

## Resolution and controls

Compute two linear combinations of Y(t), one for W and one for L. On the tabulated frequencies the [reader](listen.py) solves the transposed interpolation system and checks the complex residual of every coefficient. It bounds the sum of Frobenius norms of the four-entry weights by H=67 or 21 respectively. Assume a total matrix error ≤10⁻⁶ on each Y(t), an absolute per-mode error ≤10⁻¹² radians per record and a numerical residual ≤10⁻⁸ in coefficient Frobenius norm including evaluation error. These are deterministic allowances. No finite shot uncertainty has been inferred. In particular the precision of field and clock calibration is an additional experimental demand.

The sum of coefficient norms is bounded by 26(2L+1/2). For number terms use Cauchy–Schwarz on the annihilated vectors, giving at most 26L. For the anomalous terms use the same inequality with created vectors whose weighted squared norms total 1+L. Both signs together contribute at most 26√(L(1+L)) ≤ 26(L+1/2). Grouping coincident terms cannot increase the sum. A phase error changes a harmonic by at most twice the per-mode angle error times the largest wait. Thus either linear estimate has error at most

    H × 10⁻⁶ + (10⁻⁸ + 2 × 262144 × H × 10⁻¹²) × 26(2L+1/2).

First bound L from above with its own inequality. Substitute in the W inequality. [Calibration.lean](Calibration.lean) checks the final scalar implication with the observed trace rounded up and witness rounded down. Source data and detector conditions are separate inputs. With marks the measured W is negative. With the free update omitted the corrected square is constant, all differences vanish, and the compensated opening's nonnegative excess leaves no positive witness. A fixed packet and reversed packet both lose overlap at 150. An independently prepared radiative replica of this exact output would give the same distant readings. The detector distinguishes preserved correlations from a separable relay. It cannot identify the microscopic origin without the source records.
