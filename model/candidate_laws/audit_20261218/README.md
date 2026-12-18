# Can one observer use the records that repair actually produced?

[Seven laws × ten criteria](../README.md) · [Audited revision 1a517a42b](https://github.com/FloatingPragma/observer-patch-holography/commit/1a517a42b727c12f32c54181e22569dc82df0e52) · 18 December 2026

**Unison is the first choice for another experiment during settlement.** Its receiver issued predictions from arrived readings, committed them before the targets and compared them against later accepted reports. On the [independent 1,280-home run](UNISON.md#two-more-settlements), the mean error on 27 projections improved by 2.01% over zero. Four frequency groups out of seven got worse. There is evidence for a restricted wave description. The records admit a classical alternative. [Arc](../unison/round_screen/BULK.md) gives a conditional de Sitter scalar construction with an exact alternative metric when gain and clock rate are adjustable. No candidate closes all ten comparisons on one preparation.

## How to read the table

1. **Substrate.** Check balanced outcomes, which event orders are legal, what is retained at agreement, and how long the memory bound applies. Reversing a sealed priority tests sensitivity to preparation. Confirming a local tie leaves global settlement as a separate question.
2. **2a · Observer measurements.** Name the preparation, instruments, version or clock and information available at prediction time. An implemented sharp projection qualifies on its own branch. A theorem proving a reading from measured premises on the same construction also qualifies. A preselected gauge representation, reference measure or supplied response must be identified. A fit confined to smooth measurements cannot answer every possible question in a journal.
3. **2b · Shared history.** Match events and dependencies before comparing clock, direction or distance. A physical de Sitter reading can be entirely observer-relative. It needs calibrated comparisons that distinguish a changing metric from changing clock or detector response. A mathematical continuation by itself earns conditional credit.

The case notes use **Y** for direct support on their named domain, **B** for bounded evidence, **C** for conditional results, **O** for open questions and **X** for a failed test. The overview uses the scope of the **whole criterion**. For example, it counts only a finite subregister or a bounded cutoff as ◐ for memory. It gives △ for maximum randomness with supplied constraints even where an exact constrained theorem holds. A finite flag test earns ◐ if the advertised large run uses a different update. A separate launch earns △ for a field reading of settlement. A failed comparison can coexist with a useful narrower result. ⚠️ marks a substitution of evidence or a stronger claim than the source supports. A documented negative control alone receives no warning.

## Scorecard review

| Candidate and source | What to retain | What to withhold |
| --- | --- | --- |
| [Cadence v4](../cadence/SCORECARD.md) · [Audit](CADENCE_PHASE.md) | Recorded sampled load repairs, flag arrays, committed topology and finite calibration tests | The reported Level 2 runs do not verify exact sharp conditioning, the finite transfer bound, independent channel propagation or curvature from clicks. FT-BORN and FT-CURRENT need their specified small instruments. |
| [Chime](../chime/SCORECARD.md) · [Audit](CHIME_HUSH.md) | Matched loads, sharp monitor and held post-settlement meter response | The centred response survives removal of the repair impulse. A finite edge check cannot bound a full sphere. The card identifies the additional monitor. |
| [Chime II premises](../chime_v2/README.md) · [Audit](CHIME_HUSH.md) | Entropy theorem with retained occupation header, explicit event projection and finite cutoff comparison | The header is reconstructed with terminal information and excluded from forecasting. Polynomial ordering uses a supplied response. The documented depth translation fails. |
| [Hush](../hush/SCORECARD.md) · [Audit](CHIME_HUSH.md#hush) | Matter comparisons, sharp coin circuit and forecast of ensemble sensitivity | The overview discloses that no coin history was drawn. Its card still describes measured records. Whole and half estimates fail the common-history identity. Single-coin fairness does not establish joint maximal randomness. |
| [Phase Ledger](../phase_ledger/SCORECARD.md) · [Audit](CADENCE_PHASE.md) | Flood order and a separate propagation comparison | The field and timing interpretations require other preparations. The six-step product differs from the stated exponential. Both spherical timing fits give the same error. |
| [Reciprocal Seam v5](../reciprocal_seam_v5/SCORECARD.md) · [Audit](SEAM.md) | Fair local operation, priority-preserving consensus, actual receipt order and booked gauge controls | H-FIELD, W-FIELD and G1 retain explicit missing comparisons. The primary pass can leave strict pairs. |
| [Unison premises](../unison/PREMISES.md) · [Audit](UNISON.md) | Arrived-report forecasting, agreement checks, conditional field limits and bounded approximation | The tests admit a classical meter law. The Arc contrast bound does not extend to the raw large launches. Common proper time and depth remain open. |

The three generated scorecards each contain 22 research criteria and 31 local OpenWave rows. In the following inventory D/P/O are the authors' demonstrated, partial and open counts. The audit retained their grades, added notices and checked generated output, unique row IDs and tracked evidence paths across all **159** entries. The scientific review concerns the ten requested questions. It does not independently regrade 93 competition entries or rerun all cited Lean proofs. Chime II and Unison use premise pages in place of generated scorecards.

| Card | Research D/P/O | Local OpenWave D/P/O |
| --- | ---: | ---: |
| Cadence | 8 / 9 / 5 | 0 / 7 / 24 |
| Phase Ledger | 7 / 10 / 5 | 0 / 8 / 23 |
| Reciprocal Seam v5 | 11 / 7 / 4 | 1 / 5 / 25 |

## Reproduction

Run from the repository root with the project's Python environment. The audit used Python 3.12.6. Set `OPH_V5_OBSERVATIONS` to the observations folder of the campaign in [SEAM.md](SEAM.md) for the Level 10 replay. That single test skips without the mount. The seven-law top-level selection passed **111 tests** including that replay. By directory in loop order the counts were 8, 11, 24, 12, 8, 23 and 25. The recursive Unison suite passed 107 including its 25 top-level tests. The v5 clock selection passed 6. The separate Rise follow-up passed 47.

~~~sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
p=model.candidate_laws.audit_20261218
python3 -B -W error -m "$p.sanity"
python3 -B -W error -m "$p.replay_unison"
for law in cadence chime chime_v2 hush phase_ledger reciprocal_seam_v5 unison unison_rise
do
  python3 -B -W error -m pytest -q --noconftest -p no:cacheprovider \
    -o consider_namespace_packages=true model/candidate_laws/"$law"/test_*.py || exit 1
done
python3 -B -W error -m pytest -q --noconftest -p no:cacheprovider \
  -o consider_namespace_packages=true model/candidate_laws/unison/
python3 -B -m model.evaluation.evaluate --check
python3 -B -m model.candidate_laws.cadence.evaluate_law --check
python3 -B -m model.candidate_laws.phase_ledger.evaluate_law --check
~~~

[Sanity checks](sanity.py) reproduce the failure cases as well as the passing checks. In particular the curvature calculation gets only the sky directions and weights reconstructed from incidence. With no outcomes available it returns **0.9998** and predicts **0.999971** for its own generated seventh cut on this machine. A rotated numerical eigenbasis can shift the final digits. [The Hush check](hush_control.py) compares the inputs before fitting. [The Cadence check](cadence_control.py) uses the declared sharp reader. [Unison replay](replay_unison.py) checks the deposited forecasts, two receivers and a damaged copy. Passing these controls means the audit reproduced its observations.
