# Which records can identify the central interaction?

**2a · Exact finite comparison on the native Duet instrument.** If observers combine the two phase labels 0 and 3 at every receiving-single detector, then every resulting recorded offer sequence, load and reserve change, electric ledger, ready or wait answer, work answer and coarse phase label has the same probability under arbitrary central link phases and arbitrary strict sector phases, at fixed classical rule. The complete raw phase answers distinguish the native link and strict sign from their removal. The classical electric ledger also affects the work and readiness independently of this phase comparison.

[Executable](backreaction.py) · [Receipt](backreaction.json) · [Native instrument](../quantum/INSTRUMENT.md). From reverse-engineering-reality reproduce with

~~~sh
.venv/bin/python -m model.candidate_laws.duet.openwave.backreaction
~~~

The receipt evaluates exact finite operator identities with numerical controls and probability distributions. It contains no sampled frequency estimates.

## The measured comparison and its scope

Use the ordinary [Duet](../SPEC.md) operations at the same preparation and offered settings. At each receiving sharp phase instrument, record one of four answers
\[
\{0,3\},\quad \{1\},\quad \{2\},\quad \{4\}.
\]
In the implemented process the hidden fine result still projects the hand as specified by the native instrument. The coarse reader sums the probabilities of every hidden fine history. It retains all earlier work and readiness answers, including waits. No additional reset or change of the sharp detector is inserted.

The comparison holds the actual integer electric ledger and its use for every classical budget calculation fixed. Vary only the scalar phases on the triplet and doublet of the transported quantum hand, including changing the coupling coefficient in the native central link. The strict controlled sign can independently have an arbitrary phase on each ordered pair of sectors. Removal of both factors is a particular control. These are phase-operation variants used to test which observable can determine their value.

The theorem concerns the distribution of the actual observer records. Probability vectors computed by the simulator and its internal hand amplitudes are audit information. Releasing the fine conditional-probability vectors or consulting hidden fine labels to adapt future offers would give a different interface. The native offer lottery consults neither, and its allowed load, face and reserve branches depend on the matched earlier classical records.

## Dual algebra proof for arbitrary histories

Let \(T=\operatorname{span}(e_0,e_1,e_2)\) and \(D=\operatorname{span}(e_3,e_4)\). On one code consider the block-diagonal observable algebra
\[
\mathcal A=\operatorname{End}(T)\oplus\operatorname{End}(D).
\]
On a set of homes use its tensor product, equivalently the operators block-diagonal in the ordered list of home sectors. The one-home algebra has dimension 13 and the two-home algebra has dimension 169. Each readiness or work Kraus operator is block-diagonal, and every ordinary port turn preserves the blocks. A transported swap permutes the two sector labels. These operations preserve the algebra backward under their ordinary dual maps. The classical ledger determines which are applied.

For the sharp phase measurement at home \(i\), the two fine projectors \(P_\pm\) project onto the supplied rays \((e_0\pm\zeta_i e_3)/\sqrt2\), where \(\zeta_i=1\) at even homes and \(i\) at odd homes. For any \(A\in\mathcal A\),
\[
P_+ A P_+ + P_- A P_-=
\frac{A_{00}+A_{33}}2
\left(|e_0\rangle\langle e_0|+|e_3\rangle\langle e_3|\right).
\]
This is block-diagonal even though either fine branch may contain interblock coherence. The other three phase projectors already lie within their respective sectors. The same formula holds for coefficients which are operators on other homes, by linearity. Thus the **actual sum of the two sharp branches** preserves the tensor algebra backward, with any specified preceding work-answer filter included. Simultaneous work and phase detectors on the two strict receivers give products of these maps and preserve it as well.

All central links are scalar on each home sector. The strict controlled sign \(I-2\Pi_D\otimes\Pi_D\) is scalar on each pair sector. Consequently each commutes with every member of the pair algebra. For a specified coarse event and a future effect \(B\) in the algebra, propagate \(B\) backward through the later local detector branches. Their sum is again in the algebra. Moving back through the link and strict sign leaves that effect invariant for every choice of their central phases. Then propagate back through the block-preserving turns, the swap and the readiness filters to obtain the same initial effect. Non-admitted and waiting branches have the same ledger and identical local filters in both comparisons. Face and reserve branches use only the filters and the classical budget write.

Induct from the identity at the end of any finite coarse history. Its backward effect belongs to the algebra and is independent of all those phases, even though the conditional fine-state paths may differ. The initial state's trace pairing with that effect is therefore the same, for each specified coarse history. The result holds for any initial legal preparation, including the upper/ground mixtures and coherent triplet/doublet preparations. The operator proof also holds for the declared extension to arbitrary density inputs on the comparison codes. The classical choices have identical conditional probabilities and ledger updates. Summing histories gives identical marginals for any coarse receiver trace, elapsed ready-count distribution or stopping comparison determined by those records. The orientation and central parameters may vary from offer to offer. The fixed classical rule and absence of a fine-label-dependent controller are essential to this conclusion.

A coherent Lüders projection onto the combined two-ray subspace would be a different detector. For example, on the sharp \(e_0\) ray, the actual merged sharp measurement leaves equal \(e_0,e_3\) probabilities, whereas the coherent merged projector preserves \(e_0\). At reserve 3 the next native readiness rates for these continuations differ by **.07369035**. The proof uses the native merge.

## Complete local checks and raw phase controls

The executable checks the dual map on all 13 local block matrix units for each coarse tag and work setting, for both even and odd receivers (312 checks). It also checks the readiness filter at different reserves. For actual L0 comparisons it constructs the full native Kraus branches and groups them by the retained readiness, work and coarse phase answers. It evaluates each grouped dual on all 169 pair-block matrix units. Across 33 pair cases this gives 540,969 grouped basis-effect checks. Every off-block entry vanishes within numerical precision. It changes the pair-sector phases by arbitrary unequal complex factors and separately removes the native link and strict sign. All those grouped operator actions agree. Cases include both strict signs and settings on the three active material port directions, live charged reverse moves, quiet and holding turns, insufficient reserve and reserve transfers. Every port and detector-parity combination realized on L0 has a representative pair check. The five-home face maps follow from the tensor products of the tested readiness filters. The receipt includes a two-contact check after a successful strict comparison, summing every coarse first-read branch followed by each native second readiness pattern. All 576 corresponding two-contact weights agree under sign removal.

Two raw controls on named receivers distinguish the variants:

- **Live seam.** A native move creates \(e_{01}=+1\), and the receiving-single phase answer 0 at 0 prepares its coherent hand. A later reverse move transfers that hand to 1. Summing all work outcomes, the native phase contrast \(P(0)-P(3)\) at 1 is **−.13048389**. With only the link phase removed, it is **+.07159219**. In both comparisons the combined answer has probability .96377221, and the remaining coarse tags agree. This reads the transported single on the live seam.
- **Strict sign.** On the [native phase-tag preparation](STRICT.md), the conditional sign correlator is .75872210 with the sign and zero with its removal. All joint work answers and coarse tags agree, when the raw label distinction is summed.

These controls preserve the actual receiver settings and the matched classical ledger. The omitted-phase arms are operator comparisons of hypothetical variants. The positive raw differences are predictions for the native detector, with the phase preparation and comparison references retained.

## Changing the ledger

Hold the local hand preparation, incoming loads and reserve prices fixed, and compare the live reverse move above with a fresh seam opening at zero electric record. Both openings have admissible initial-offset records. The native move across \(e=+1\) releases one unit of field price, whereas across \(e=0\) it spends one. The receiving reserve is therefore 19 or 18, respectively. Keep receiver phase outcome 4 on each, which prepares the same upper ray. Its next local ready probabilities are .35920110 and .38236758. This is a recorded price and readiness distinction under changing the actual ledger. The classical ledger can feed into later dynamics even though the phase-only variations are invisible to the coarsened history.

## Consequences for the charge and force comparisons

The signed load gain, flux change and compensated work are retained even under the coarse reader. They still distinguish different classical price histories. They cannot identify the link phase coupling from that reader's observations, including the inferred long-run transport response. The raw detector distinguishes some central transport and strict-phase comparisons that the coarse reader loses.

For OW-20, transport, timing or work profiles made from these coarse records alone do not constrain the central link strength. Independently calibrated electric charge, spatial range and the sign and magnitude of the force on a selected excitation remain required. For OW-05, raw phase readouts admit an internal response to the link, but a static dipole, a dynamical Larmor reading and their common calibrated magnetic moment remain separate premises. A phase-sensitive physical comparison with the recipient's fine answers retained could supply additional information. This result concerns the actual choice of detector records, rather than excluding every possible dipole or force interpretation of Duet.
