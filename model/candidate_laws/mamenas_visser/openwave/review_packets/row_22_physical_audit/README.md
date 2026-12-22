# OW-22 · Strong force: confinement

**Mamenas–Visser Open. Full-criterion filing HOLD.** The previous colour return fails a necessary static-energy inequality at 17 of 21 paths. A positive transfer on independently commissioned native colour clocks gives a ground decay of 0.10643653 per visit with independent comparisons and zero with paired comparisons at every tested distance. Adding one real clock per intervening hop gives a slope of 0.07444379 per hop per visit. Full credit still requires a separation-dependent static interaction selected by the native source and a measured positive slope near 1 GeV/fm. [Clause-by-clause assessment](CLAUSES.md) · [Method](METHOD_NOTE.md) · [Independent review](REVIEW.md)

## Reproduce the comparison

From this folder with Python 3.12, NumPy and SciPy, run the following offline. The first command checks every archived file. The second reads the individual sign and energy banks. The third rebuilds the native interventions from the pinned inputs. The final command runs a separately written finite calculation.

~~~sh
python3 -B verify_manifest.py
python3 -B replay.py
python3 -B replay.py --full
python3 -B replay.py --cross-review
~~~

The recorded altered operation makes `python3 -B replay.py --mutate` exit with code 1. The attachment contains the source, explicit apparatus, all original-launch or declared conditional records, and a file-by-file distinction between pinned and local bytes. Previous source and independently signed evidence are included intact. [Clean replay](VALIDATION.json) · [Source attachment](source.tar.gz) · [Preceding packet](PREVIOUS.tar.gz) · [Simulator](SIMULATOR.md)

The current public M10 column records Interval Echo. This packet assesses the zero-charge Mamenas–Visser law. The owner requested local preparation only. [Official authority](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L458) · [Checklist](CHECKLIST.md) · [Local cell](CELL.md)
