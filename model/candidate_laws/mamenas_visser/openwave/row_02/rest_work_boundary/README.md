# Can one native receiver collect the complete work of two resting marks?

The common receiver can see both source addresses clear and can register an excited clear stock on those same trials. The two marks still appear elsewhere in the instrument. In **75,497,472** double-load simulated starts, both source addresses cleared **9,441,325** times. In **491,242** of those starts the common receiver also read an excited clear stock. Its two outlets still contained both marks on every such trial. There were zero native records of either a single or a double load clearing the complete material inventory into a neutral work reading. [Exact protocol](DESIGN.md) · [Complete joint records](records.json.gz)

## What was compared

The 18 unfiltered singly marked sources are the archived nine-per-level set at levels 12 and 13. The original sector-reading service holds a marked address, and the earlier singleton experiment uses a same-seam transfer to join its departure to three internal energy readings. Each of the present two stations receives the same preparation on a four-contact circuit around one clear receiver. The second source is staged as an independent repeat of the archived preparation at a second port, two native seams from the first. The other two contact endpoints are clear outlet stocks. Every trial retains its sign word and five-address inventory mask. The meter level is a separate read at the central address. Each of four load settings keeps 2,097,152 starts per donor per station. These are samples from the computed detector laws. [Authenticated singleton sources and earlier work](../singleton_removal/README.md) · [Count-only test](test_rest_work_boundary_records.py)

| Source load | Both original addresses clear | Both clear, common receiver clear and excited | Complete material conversion into a neutral reading |
| --- | ---: | ---: | ---: |
| 00 | 75,497,472 | 0 | Baseline |
| 10 | 28,320,800 | 1,095,321 | 0 |
| 01 | 37,748,268 | 1,960,679 | 0 |
| 11 | 9,441,325 | 491,242 | 0 |

The positive circuit readings diagnose a material transfer. The two original sites and the central address can all be clear while the two other addresses hold the marks. This is why the control checks the complete inventory alongside excitation of the receiver.

## Finite boundary of the native measurement

Every booked one-port turn and sector projection preserves its sector. Exchange preserves the sum of the two occupations. Both native delivery and both retained signs therefore preserve the total marked inventory, including the detector stocks. The replay checks those local support identities on all 30 internal seams at zero and maximal contrast. The sector block form extends the support identity to every allowed contrast. Composition extends it to finite adaptive programmes whose choices are functions of the recorded outcomes. The terminal all-clear event from a nonzero load has exactly zero weight on that domain. [Candidate service](../../../candidate.py) · [Finite count composition](../../row_03/clock_handoff/HandoffBalance.lean) · [Terminal read and probability identities](RestWorkBoundary.lean)

A shift $f(N)$ of total marked inventory $N$ commutes with these same operations. For a fixed load it contributes a phase that disappears from every joint record. In the paired replay, a nonzero shift only at load two changed the largest detector probability by 5.56 × 10⁻¹⁷, at floating-point roundoff. Conditional internal work within a conserved inventory also cancels the shift. Across loads, the connected rest work would instead acquire $f(2)-2f(1)+f(0)$. Thus even granting the 511 keV scale for one full copy, the native records permit both 1,022 and 1,149.75 keV for the pair. These are alternative work assignments used to test identifiability. [Earlier separated phase and energy counterexample](../native_flight/PAIR_WORK.md)

## Calibrated detector and the missing work comparison

The separate supplied receiver resolves levels zero through three. Its adjacent rung calibration covers 0.28498–0.28614 radians per comparison period, and the independent level-two and level-three clock reads resolve distinct energies. Two reversible control couplings have identical blank and single-source outcomes. Both move the encoded material into a neutral memory. One gives a common receiver read of two on the double load, and the other gives three. This demonstrates sensitivity to a pair-only change. The supplied controls prescribe which output energy is deposited.

To close OW-02 by the separated-copy route, use dynamically held equivalent copies, independently calibrated complete work on a common reference, and the same four load arms. Retain residual material, collector and controller work including reset, and constrain the energy of any charged reservoir left at the end. A genuine conversion into a neutral receiver, an independently calibrated charged reservoir, or a finite theorem from measured complete local energy densities could provide that reference. Compare the single-copy work at A and B before inferring additivity. For $E_A=W_{10}-W_{00}>0$, the fractional error on the prediction of twice the single-load work is bounded by

$$
\left|\frac{W_{11}-W_{00}}{E_A}-2\right|
\leq
\frac{|W_{11}-W_{10}-W_{01}+W_{00}|+|W_{01}-W_{10}|}{E_A}.
$$

This carries both the same-apparatus connected-work error and any mismatch between the two single placements. The existing conditional local-work theorem applies if the complete ledger terms have independently established separate support. The [separated work comparison](../local_rest_work/README.md) now checks separate support empirically for the calibrated material and switch terms. The four native arms above qualify inventory and readout sensitivity and identify the missing physical premise. **OW-02 remains Partial.** [Additivity precedent](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/openwave/xperiments/m10_oph/research/findings/m10_2_maintainer_review.md#5-the-three-rows) · [Conditional local-work theorem](../common_receiver/CommonReceiver.lean)

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.rest_work_boundary.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_02/rest_work_boundary
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/rest_work_boundary/RestWorkBoundary.lean)
~~~
