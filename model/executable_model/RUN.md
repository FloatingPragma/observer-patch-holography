# Try a repair law

From the repository root, install [the dependencies](../../requirements.txt) with `python -m pip install -r requirements.txt`. Start on a complete sphere of 20 homes. A run answers one question. What did the selected observer record under this rule?

~~~sh
python -m model run --list
python -m model run unison_spindle --seed 1990003 --observer 16
python -m model run unison_loom --seed 1990003 --observer 16
python -m model run folio --seed 1990003 --observer 16
~~~

Default settings are `--level 0 --seed 1990003 --observer 0`. Levels 0, 1 and 2 have 20, 80 and 320 homes. Homes are numbered from zero. Use `--output reading.json` for a new file or omit it for JSON on standard output. The seed and level describe the run. They are outside the observer's records.

## Change one thing

Copy the [complete example](example.py) to a file of your own. These two commands work before any edits.

~~~sh
cp model/executable_model/example.py my_law.py
python -m model run my_law.py --observer 0
~~~

The example shuffles the external seams once per round. Each contact balances two loads and uses a fresh fair draw for a spare unit. Each endpoint records the comparison from its own side. The driver supplies the schedule, a global stopping test and a limit of 10,000 rounds. Exceeding the limit raises an error. This classical teaching example has no quantum clock or delivery seals.

Try changing `remember` to keep only the final local load. Run the same seed again. Which transfers can the observer still distinguish? Restore the memory rule before changing `repair` to isolate the effect of a different comparison.

## Use your own law

A single file can replace the example. For a candidate folder use `model/candidate_laws/my_law/runner.py` and run `python -m model run my_law`. A folder can use package-relative imports. The list command discovers these entry points without running them. Running a law executes Python locally. Only run code you trust.

Implement `run(board, *, level, seed, observer)`. The [runner](experiment.py) provides the checked [carrier](carrier.py) and passes the three options unchanged.

* `board.cells` counts homes. `board.external` lists pairs of connected port numbers. Port `p` belongs to home `p // 12` at local port `p % 12`. `board.seams` also includes internal seams.
* The law controls initialization, legal comparisons, memory, local clocks, consent and delivery. Use the actual rule throughout. Identify any supported preparation or size limits.
* Return a JSON-compatible dictionary with a `records` list for the requested home. The runner puts this dictionary under `result`. Use separate entries for preparation, receipts or diagnostics. A legitimately quiet opening may give an empty list. Identify incomplete runs explicitly or raise an error.

The runner performs input and output checks. It cannot certify that a custom program executed its stated rule or that its observer could access an exported value. Include a reproducible comparison, ideally one that could distinguish your rule from a simpler one.

## Compare existing laws

[The Unison adapters](../candidate_laws/common/run_unison.py) call the native Python settlement and delivery code for Spindle and Loom. They export the selected home's own active writes from its verified delivery. The [Collider](https://github.com/muellerberndt/large-defect-collider) and the individual candidates' replay instructions provide the independent forward execution used in published experiments.

Each active record has a local version, three contacts in visit order, a hand sign (zero for no read) and the corner readings. Each contact gives the peer, its recorded word, the two loads before and after in local-first order, the offers `lo` and `hi` ordered by home number, and the closing meter. Match contacts at two receivers before comparing clocks. A local version number alone supplies no physical duration.

Folio returns one record for each of the selected home's twelve accounts, called tabs. Compare the number of attempts, approvals and payments on each tab. For a clock comparison across 80 homes, run `python -m model run folio --level 1 --seed 20270714 --observer 0`.

## Share a result

The [search](../candidate_laws/README.md#criteria-for-one-law) asks how both quantum mechanics and curved 3+1D spacetime emerge from the same records. Tell readers which probabilities, memory updates and geometry you supplied, which ones follow from repair, and what further reading your explanation predicts. A contribution can address just one of these questions.

[Pull requests](https://github.com/FloatingPragma/observer-patch-holography/compare) adding interesting laws are welcome. Give the rule, what memory survives a contact, one command, the preparation, and a reading someone else can check. Include failures, controls and any assumptions the observer needs. A counterexample to a [proposed test](../candidate_laws/REQUIREMENTS.md) is useful research too. The runner assigns no grade.
