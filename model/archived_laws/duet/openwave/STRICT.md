# The sign and the work left by a strict repair

**1 and 2a · Finite native comparison.** On a strict 0–1 repair, observer 0's phase contrast reverses sign when observer 1's native phase answer tags the upper ray rather than the reference ray. The two contrasts are **+0.758722 and −0.758722** after summing all work outcomes. Removing the declared joint sign gives **+0.758722 for both tags**. Dephasing the opening gives zero for both. The comparison also works with the two detector roles reversed. The strict repair cancels one positive and one negative **load deviation** and transfers the former load cost into measured seam and reserve prices. Identification with physical charges and decay products requires further comparisons.

[Executable](strict.py) · [Receipt](strict.json). From reverse-engineering-reality run

~~~sh
.venv/bin/python -m model.candidate_laws.duet.openwave.strict
~~~

The receipt calculates complete detector distributions on the declared finite rule. It checks the native work and phase answers through the executable and retains their conditional probabilities. It supplies no sampled frequency estimate.

## Which records distinguish the sign?

Start with a vacancy at 0, a double at 1, all reserves at the floor and every seam label zero. Use seam 0–1's registered axial port. A second opening exchanges the loads and predeclares the opposite fair setting. In each arm prepare separate incoming hand rays. Choose them by inverting the known successful readiness filter and axial turn on the two selected ground/upper alternatives. This supplied preparation gives equal coherent reference and upper amplitudes at each receiver just before work, with the chosen receiving detector axes. It does not require an altered receiving analyser.

At the first shared question of 0 and 1, keep the successful strict comparison with the predeclared fair setting. Score zero if either observer had an earlier question, the setting differs, or anyone waits. Offers not touching these homes can occur before this read. All other homes start single at the reserve floor, so those offers leave the inputs to the selected comparison unchanged. Its setting weight is \((0.65/60)/(5/24)\), and the both-ready factor is .80407810 on the supplied matched rays. Each participant reads on its first own ready tick in the matched branch. Join the two phase answers on their common event key. A previous-version exchange across 0–1 delivers each answer to the other endpoint.

For one receiver, the ordinary phase analyser distinguishes two coherent alternatives in its \(e_0,e_3\) span. Assign \(X=+1\) to label 0 and \(X=-1\) to label 3. Prepare the other receiver's alternatives along \(e_0,e_4\), so its ordinary analyser tags the lower reference by labels 0 or 3 and the upper ray by label 4. Assign \(Z=+1\) and \(-1\) to those tags respectively. The other answers, if present, score zero. No extra turn or rotation of the final detector is used.

If the lower/upper bits on the two receiving codes are written \(0,1\) in those local phase conventions, the joint sign changes the balanced product amplitude at \(11\) relative to \(00,01,10\). It commutes with the store filters, the opposed block-preserving turns and the label swap. Thus the strict gate gives \(X=+1\) in the lower-tag arm and \(X=-1\) in the upper-tag arm when both work answers are the middle score. That middle outcome attenuates both occupied alternatives equally, with joint chance \((2/15)^2\) conditional on ready. Including all work answers multiplies these contrasts by
\[
\eta=b+2\sqrt{b(b+\mu)}=0.758722101310,\qquad
b=(1-\mu)/3,\quad \mu=0.6 .
\]
This is the overlap between the two square-root work filters on the occupied sectors. The program sums every work branch and tests the returned native phase distributions directly. It evaluates sign removal by deleting \(I-2\Pi_D\otimes\Pi_D\) algebraically on the same native instrument, and dephasing by mixing the input’s lower and upper alternatives with their original probabilities. The latter is an allowed mixed preparation on the unchanged law.

| Comparison | \(E[X\mid Z=+1]\) | \(E[X\mid Z=-1]\) | \(E[XZ]\) |
|---|---:|---:|---:|
| Native, all work answers | +.758722 | −.758722 | .758722 |
| Native, two middle work answers | +1 | −1 | 1 |
| Sign removed, all work answers | +.758722 | +.758722 | 0 |
| Dephased opening, all work answers | 0 | 0 | 0 |

The expected signed product per opening, including each unselected history as zero, is **.03172373** on the native arm. The ground or upper tag is a **native phase answer**, independently of the signs supplied at preparation. An opening wholly in the upper block at both homes gets only a common phase from the sign. It has no relative interference signal.

### Two correlations on one preparation

Prepare both receivers in their respective native \(e_0,e_3\) coherent alternatives under the same inverse-filter calibration. Keep the native work and phase answers on the same joint copies. The work-only score \(Z_w=(1_{\mathrm{work}=0}-1_{\mathrm{work}=3})/\mu\) reads the lower minus upper population. On separate participants it can be multiplied by the other's phase score \(X\). The two mean products \(XZ_w\) and \(Z_wX\) are each .758722 on the selected both-ready branch. The sign-removal control gives zero for both. These correlations use one preparation and one declared measurement interface. A separable two-qubit preparation on the calibrated support has \(|\langle XZ+ZX\rangle|\le1\) by the two local Bloch inequalities. The native work read attenuates each cross term by \(\eta\), giving a separable bound of .758722 on their summed detector score. The calculated sum is 1.517444. This is a trusted-instrument witness of the two-code joint phase, before the final detector projections. It concerns one strict comparison with both homes participating.

These signs concern a declared controlled phase of the native repair. A spin or particle-exchange interpretation requires its own identified excitations, unchanged reference and physical rotation or exchange. The [particle paper's statistics proposition](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1055) supplies independent spin, cancellation of other rotation factors, a vertex grammar and antisymmetry. Those hypotheses do not follow from this detector.

The [separated detector bound](../quantum/INSTRUMENT.md#which-correlations-can-survive-a-completed-comparison)
explains why this joint signal can coexist with a classical CHSH
bound on later disjoint comparisons from the recorded product openings.

## What can disappear or be created in the load records?

Write \(q_i=a_i-1\) for the signed deviation indicated by a load read. Let \(N_+\) count doubles and \(N_-\) vacancies in a fixed whole sphere. The nine local pairs and two settings exhaust the possibilities:

| Accepted load action | Effect on \(N_+,N_-\) | Effect on each acted-on register |
|---|---|---|
| Equal loads | No change | Opposed turns, same loads |
| Odd unequal loads | No change | One deviation moves or stays |
| Strict opposite loads | Both decrease by one | Two singles, two receiving work and phase records |
| Wait, refused offer, face or reserve | No change | Bookkeeping or local filters as recorded |

Consequently \(N_\pm(t)=N_\pm(0)-C(t)\), where \(C(t)\) is the number of strict cancellations up to a consistent cut of the compared causal history. The two load-sign counts never increase on the whole sphere. The net signed load is conserved. In a region count odd entries and exits of each sign separately, and subtract each strict cancellation whose endpoint of that sign was inside the region. A strict comparison across the rim may remove just one of the two deviations from that regional count. The signed electric update is \(e\mapsto e+f\) when the lower load gains \(f\), so the local differences satisfy \(\Delta q_a=\Delta e=-\Delta q_b\). The algebra is the charge-continuity implication in [ObserverProtocol Lean](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L180) applied to the **native load-deviation** dictionary. The corresponding [rim theorem](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L350) uses balanced initial flux and charge for an absolute rim reading. Duet's zero initial flux gives relative deviation from the opening. Applying the physical charge or sector classes requires their independently matched dictionary and admissible vertices.

For the blank strict comparison, the two load deviations lose two work units. The squared seam price gains one and the two reserves gain one in total. The complementary opening reverses the signed seam change and gives the same price budgets. The resulting unit seam is face-stable on this preparation. The receipt follows one positive reserve continuation 0→6. The two neighbours agree on the arriving half-unit. Both loads remain single, the receiving seam remains zero, and each hand undergoes only its own readiness filter. This is an outgoing work record with zero signed-load deviation on that payment. It has no established calibrated charge, radiation mode or species.

The change also makes two receiving-single **hand** records, with a joint phase before their projection and a separately read outcome at each endpoint. These are new records on the continuing five-level interfaces. The monotonic load-count statement applies to loads. It permits generated correlations and changed seam and reserve records. It supplies no general exclusion of particles encoded by other observer comparisons.

## Species and product premises

| Target | Measured comparison here | Open physical identification |
|---|---|---|
| OW-08 | Opposite signed load deviations cancel, a shared seam and paid reserve account for both units, and the strict phase is readable. | Identify physical conjugates, both electric charges, a radiative release and the photon or positronium channels. Reversing the load labels preserves the witness; it does not establish charge conjugation of the hand code. |
| OW-18 | An endpoint phase tag can condition the other's interference while the load transition stays fixed. | Select and distinguish pion and kaon channels, including the strange daughter records and the parent's energy and charge. |
| OW-24 | One paid reserve increment can leave a strict pair. Ordinary odd transfer retains the sign of a moving load deviation. | Select a muon parent, identify the electron and neutrino products on coincident independent detectors, and distinguish the channel from transfer of the same deviation or reserve. |
| OW-25 | Two receiving labels appear after opposite deviations cancel. Opposite signed load deviations cannot be created by the grammar. | Select the neutron and the proton, electron and neutral daughter on the same clocks, with calibrated charges and energy. A different emergent encoding of the particles remains possible. |

The conditional finite sign and the signed-load conservation close their own premises on Duet. They supply a detector and controls for testing a future species identification. They leave calibrated conjugation, decay-product identity and the outgoing radiation comparison open.
