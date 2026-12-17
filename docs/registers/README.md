# The observables register

[`OBSERVABLES.json`](OBSERVABLES.json) lists what OPH has to reproduce and what
its theorems assume, one row each. [status.floatingpragma.ai](https://status.floatingpragma.ai/)
shows it. The [scorecard](../../model/candidate_laws/reciprocal_seam_v5/SCORECARD.md)
answers the second question: which requirements the reciprocal seam law meets.

## Rows

| Field | Content |
| --- | --- |
| `id` | Stable name. It is never renamed or used twice, because pages link to it. |
| `kind` | `observable`: a property of our Universe. `premise`: an assumption of a theorem, with an id `PR-nn`. |
| `name`, `category` | Title and group |
| `status` | One of the four below |
| `what`, `why` | One sentence each: what it is, and why it matters |
| `premises` | The premises an observable waits on |
| `lean`, `model`, `papers` | Evidence: files in this repository or public links |
| `statement`, `premise_kind` | Premises only: the exact assumption, and whether it is `declared` (a choice of the construction), `derivable` (the model has to supply it), a `calibration` or established `mathematics` |

## Statuses

- **Demonstrated.** The whole row follows from a theorem chain whose premises are
  all established on the same construction, or the observers' records show it.
- **Conditional.** Proved, with at least one premise that needs confirmation. The
  row names it.
- **Partial.** Some clauses, a restricted domain, a supplied apparatus, or a
  comparison with data that were public.
- **Open.** No result.

Rules for a judgement:

- A status rests on a committed file that states the result.
- A measurement closes a premise when it establishes exactly the statement of that
  premise, on the same construction and domain, within its error. A measurement of
  something related leaves the transfer between them to show.
- Once every premise is closed, the conclusion is shown too. Direct detection of
  the final effect is a further test and no requirement.
- A value used as calibration supports at most Partial for that same value.
- Particle mass values never appear in the register.

## Score and upkeep

Demonstrated counts 1, Partial 1/4 and Open 0. A Conditional observable counts 1/2
plus half the mean score of its premises. The completion score is the mean over all
observables.

When a result lands, change the rows it affects, re-judge the observables that wait
on a closed premise, add a row for every new assumption, and run
`python3 tools/check_observables.py`.
