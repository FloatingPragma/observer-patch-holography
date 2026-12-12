# Charged-single persistence: method and proof map

**Scope**: Every admissible local stock measurement of a native heralded load-one, charge-minus-one single after any finite sequence of completed primary repairs, with arbitrary retained references. The declared field-only update may evolve the external dressing. The registered primary service returns every stock pair that contains a load-one stock unchanged, and the field step writes no stock, so the declared quiet branch carries the persistence, and it holds for every load-one stock. The registered whole-stock exchange and the continuous contrast and exchange generator H = Σ[8(n_a − n_b)² + (I − S^E)/2], which is commissioned beside the registered services and used for row 13, are outside this scope. This is retrospective exact source/instrument execution and a finite theorem, with no assigned lifetime. The package is on HOLD ([independent audit of 8 December 2026](AUDIT.md)).

## Equations

The calibrated local readings and identifying event are

\[
N=(0,1,1,1,1,1,2),\quad q=(0,1,1,1,0,-3,-3),\quad
Q=\mathbf1_{N=1}\mathbf1_{q=-3}=|5\rangle\langle5|.
\]

For conserved ternary pair loads, strict descent of \(L(a,b)=a^2+b^2\) is equivalent to \((a,b)=(0,2)\) or \((2,0)\), with output \((1,1)\). The no-enabled-transaction rule of 26 November 2026 fixes the protected readings otherwise. With the addressed charge reading of 3 December 2026 among those readings, a completed contact touching a single preserves its addressed \((N,q)\) event. The registered quiet branch implements this as the identity on every stock pair that contains a load-one stock: 45 of the 49 ordered pairs. The choice ledger line for the addressed charge reading is open ([premises](PREMISES.md)).

The blank-input native map \(W\) retains the output stocks, signed seam current, collar coin and oriented contrast. There are 49 input columns and 55 distinct output words: 47 identity columns and 2 strict columns with four terms of amplitude \(\pm1/2\) each on disjoint output words (55 = 47 + 8). The exact reconstruction checks

\[
W^\dagger W=I_{49},\qquad
\Delta E=q_{\rm left,out}-q_{\rm left,in},\qquad
q_{\rm left,out}+q_{\rm right,out}=q_{\rm left,in}+q_{\rm right,in}.
\]

Each strict source has two flux heralds with weight \(1/2\). Its charged endpoint obeys \(\rho_A=Q\). Before the herald the endpoint density has rank two. Withholding formation leaves \((0,6)\) or \((6,0)\), and the joint single-identification meter accepts neither endpoint.

For a finite purification with arbitrary reference index \(a\), certain acceptance gives

\[
\sum_{i\ne5,a}|\psi_{ia}|^2=0
\ \Longrightarrow\ \psi_{ia}=0\;(i\ne5)
\ \Longrightarrow\ \rho_{i a,j b}=Q_{ij}\sigma_{ab}
\ \Longrightarrow\ p(E)=\operatorname{tr}(EQ)
\]

for every local effect \(E\). A complete linear channel whose sharp peer columns have this support preserves it for every coherent peer and spectator. Induction covers every finite composition without intermediate observation. The exact replay checks all 49 peer matrix units in each endpoint orientation, including all off-diagonal units. The sharp-column premise of each step is checked on the 14 blank-input charged columns, which are the identity. Premarked and refused-collar inputs are not in the receipt.

The changed-service control uses \(S|5,4,E\rangle=|4,5,E+3\rangle\) and its inverse. Full exchange removes the original owner's reading. With \(U=(I+iS)/\sqrt2\), original-owner acceptance is \(1/2\). Inverting \(U\) returns 1 on an intact preparation and \(1/2\) after an unread location measurement. Thus a coherent pair cannot be silently substituted for the heralded single in the proof. Both exchange maps are inserted controls. No operation in the claimed class moves or spreads the single.

Source-free electric evolution satisfies

\[
B'=B-hC^\mathsf{T}E,\qquad E'=E+hCB',\qquad DC=0.
\]

It updates field registers only and preserves each closed-cut electric reading. Its quantum extension must preserve \(Q\otimes\mathcal H_{\rm ref}\); field-only channels and stock-diagonal phases do. Other matter-field mixing is not included. These field steps need not preserve the external dressing or individual seam values.

## Equation-to-code and formal proof map

| Mathematical object / conclusion | Executable source | Formal source |
| --- | --- | --- |
| Ternary strict-descent alternatives | `headline.py:evaluate`; research `check.py:check_selector` | `QuietSelector.lean:descent_iff`, `fixed_if_single` |
| Joint load/charge event rank one | Calibrated `N,q,Q`; research `check_selector` | Finite event identification is supplied to `RankOnePersistence` as `tag` |
| Native source/current/isometry | Raw 147 columns in `data/instrument.json`; `headline.py:material` | Source implementation, exact arithmetic check; no unproved source matrix is credited as derived physics |
| Complete herald and inactivity control | `headline.py:evaluate`; research `check_births`, `check_instrument` | Rank-one premise then enters `zero_outside_amplitudes` |
| Positive support and reference factorization | Exact source reduction in `headline.py:reduced` | `zero_outside_amplitudes`, `joint_kernel_factorizes` |
| Every local observable has its fixed law | Complete local density \(Q\) | `local_state_is_stock_projector` |
| Arbitrary coherent peer / reference | 98 peer matrix units in `evaluate` | `no_leak_for_superpositions`, `native_service_preserves_local_state` |
| Arbitrary finite completed-service prefix | Column composition and native free-class restriction | `native_sequence_preserves_local_state`; earlier sharp `charge_at_each_receipt` |
| Full/half exchange sensitivity | Exact two-dimensional joint stock/link matrices in `evaluate`, which returns the half-exchange acceptance 1/2 as a literal (line 157); research `check.py:check_controls` computes it | Direct SymPy arithmetic, not an asserted universal physical law |
| Changing field with fixed closed cuts | Independent `D,C` calculation in `evaluate`; native `ElectricField.step` in research check | Existing [SeamField.lean](../../../model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean) |

All seven declarations in `RankOnePersistence.lean` were checked with Lean 4.29.1 and `-DwarningAsError=true`. They use only the standard `propext`, `Classical.choice` and `Quot.sound` axioms. They have no admitted proof. Positivity/Born pairing, normalization and the registered sharp support remain explicit premises; [PREMISES.md](PREMISES.md) identifies how each enters the observer experiment.

## Observer source and denominators

The observers and concrete contact are specified in [PREMISES.md](PREMISES.md). The full native source execution retains both positive-weight heralds of each orientation and every unified instrument refusal/complement branch. The source weights sum to one; a conditional acceptance of one is never reported as an unconditional event of probability one at a fixed preselected endpoint.

The existing Level 202 camera gives 414 complete terminal comparisons, 367 later charged-owner contacts and 304 contacts capable of distinguishing the swap; 12 incomplete boundaries remain outside the cohort. The copied `data/quiet-selector.json` preserves the original counts, raw archive hashes and fresh matched electric-cut outcomes. The separate 74-herald profile and its moving/spreading controls remain linked in the research result. No new archive sampling is claimed by this packet.

## Scope and reproduction

This is a retrospective exact finite implication and source/instrument execution on the declared seven-stock native primary law. It tests the complete local stock observer algebra, permits an arbitrary retained reference, and counts ordered services rather than physical time. It does not derive a continuum matter equation, spin, binding, charge quantization, or stationarity of a whole dressed field configuration. The public scientific claim is exactly the row-4 nomination stated here.

From the OPH root:

```sh
python3 -I -B openwave/4/charged_single/headline.py
node model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/acquire.mjs --ldc ../large-defect-collider
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_04/full_local_state/check.py
(cd Lean && lake env lean -DwarningAsError=true ../openwave/4/charged_single/QuietSelector.lean)
(cd Lean && lake env lean -DwarningAsError=true ../openwave/4/charged_single/RankOnePersistence.lean)
```

The first command is a bounded offline replay with no repository imports or network. With `-I` the interpreter needs SymPy in its own site-packages; the interpreter of the repository's virtual environment runs the same file with `-B` and passes. The replay completes in under two seconds in the independent audit, reconstructs the saved headline exactly and rejects a changed column and a missing herald. Both rejections test conformance to the declared columns. The second command executes the pinned Collider implementation and compares its complete receipt byte for byte. The third compares native RER and Collider columns and binds the prior receipts. The two source repositories, law pins and module hashes are stated in [PIN.md](PIN.md).

Verify the package's source and wording manifest with `python3 -I -B openwave/4/charged_single/manifest.py`, or run `sha256sum -c openwave/4/charged_single/MANIFEST.sha256` from the OPH root. The manifest excludes itself and includes the audit record and the review of the session that produced the package. It is separate from the checksum lists of the older row 4 packet in `openwave/4/`.
