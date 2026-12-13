# Can a finite packet stay inside the two measured fronts?

**On this chart a non-vacuum field with a finite maximum occupation must change at least one of 123 exterior electric distributions.** The conclusion uses one release and one unchanged free step. A stricter hypothesis on coherence permits a test with second moments alone. An explicit [control without a cutoff](EMISSION.md) shows why the distinction matters.

[Source and integer checks](aperture.py) · [Seam lists and bounds](aperture.json) · [Independent tests](test_travel.py) · [Earlier all-input comparison](REMOTE.md)

## Who compares what?

Use the [Level 1 chart and manifest](WORK.md) and the original free transverse chart, with the central flux fixed, the lower at 10 and contacts 10–11 and 10–13. Supply the [longitudinal reference](EMISSION.md). After the first operation let the field coast once, with no more exchange. At each stop use separate copies and subtract the same known static background. At a selected seam its holders compare the distribution of the signed electric reading with that for a held lower and the transverse vacuum. A programmed change to the free step invalidates this test.

Write K = h² C A⁻¹ Cᵀ. S is the union of the two contact column supports, 23 links. T adds the supports of the columns on S, giving 64. At the first stop test the 82 seams outside S. At the next stop test the 41 outside T. These sets follow from the [current impulse](SCHEDULE.md#where-the-measured-difference-comes-from) and one free propagation. Direct electric writes on the two contacts, including their first free response, do not affect these exterior readings. This is a particular reach test, with no assumption about a speed in metres per second.

## Why the two panels resolve all 26 modes

On the transverse space put G = K − K²/4, Z = I − K/2 − i√G. For a complex transverse electric amplitude y let

    W y = (y outside S, Zy outside T).

The computed smallest gain is .00362958. The following certificate proves **‖Wy‖ > .003 ‖y‖** for every nonzero y. All norms in the residual checks are Frobenius norms. They bound the operator norms used below.

1. On the [measured chart](../influence/ELECTRIC.md) the transverse eigenvalues of K lie between 1/8 and 1. Hence √G exceeds 1/3 there. The script rounds an approximate fourth root and takes L equal to its Gram matrix. Exact integer checks give ‖L²−G‖ < 10⁻⁷. For X = L−√G, LX + X√G = L²−G. In the left eigenbasis of L and right transverse eigenbasis of √G the divisors exceed 1/3. Therefore X restricted to the transverse input has norm below 3 × 10⁻⁷.
2. Replace √G by L in W to get W₀. For a rounded complex left inverse B the integer checks give ‖B‖ < 330 and ‖(I−BW₀)K‖ < 10⁻⁶. Since ‖K⁺‖ ≤ 8, the reconstruction error of BW on transverse inputs is below 8 × 10⁻⁶ + 330 × 3 × 10⁻⁷ < .001. The gain follows from .999/330 > .003. Numerical linear algebra only proposes certificates.
3. The [tests](test_travel.py) build both panels from the face incidence alone, check the singular value directly and reject a missing root or inverse. The first panel alone has a nontrivial kernel.

## From amplitudes to observers’ histograms

A nonzero seam quadrature is, after a passive change of oscillator basis, one scaled position measurement. Subtract the known static offset. With a finite total number cutoff the reduced density matrix on that mode has finite support. Its position density is the vacuum Gaussian times a polynomial. If n is the largest occupied level, the degree 2n term comes only from its positive diagonal weight times the square of the leading Hermite coefficient. Positivity forbids off-diagonal entries beyond that support. Thus equality with the vacuum distribution forces n = 0. A zero row provides no constraint and may be discarded.

Apply this to every tested row. Each corresponding annihilation operator kills the support of the joint preparation, even with entanglement to the words. The electric lift F from oscillator amplitudes has full transverse range, and the rows of WF span the 26 modes. Hence simultaneous equality forces the transverse vacuum. Exact equality is a mathematical premise. Finite counting errors do not provide a cutoff-independent bound by this argument.

**A quantitative version.** If the reduced field commutes with total occupation and has finite mean number, the anomalous second moments vanish. With number covariance N, the summed excess of electric second moments is 2 tr[(WF)†(WF)N], choosing the covariance indices accordingly. The squared singular values of F are 27√(λ/(1−λ/4)) > 9. The sum is therefore at least **.000162 times the mean number of quanta**. Use an aggregate uncertainty below that bound to resolve a specified nonzero occupation. This version allows an infinite number tail. Coherences across number sectors can cancel second moments.

Run `.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.local_energy.aperture` from the repository root. Add `--mounted` for the archive check.
