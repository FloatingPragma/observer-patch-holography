# OW-17 · Nuclear structure (levels, halos)

**Mamenas–Visser Partial. Full-criterion filing HOLD.** A formed lower-edge pair separates at the same constituent energy. A separate low/high pair completes a measured round trip. Independent comparison stocks change the largest deuterium-anchored pulse prediction to 6.333658 MeV, 1.22% above tritium. The same value recurs for two, three and four marks. A separately prepared four-plus-two source releases both outer marks. The observed helium-6 half-life times a different daughter channel. Full credit still requires independently identified isotopes with their intrinsic separation and excitation energies, and an identified halo decay channel with a calibrated lifetime. [Clause-by-clause assessment](CLAUSES.md) · [Method](METHOD_NOTE.md) · [Independent review](REVIEW.md)

## Reproduce the comparison

From this folder with Python 3.12, NumPy and SciPy, run the following offline. The first command checks every archived file. The second reads the individual sign and energy banks. The third rebuilds the native interventions from the pinned inputs. The final command runs a separately written finite calculation.

~~~sh
python3 -B verify_manifest.py
python3 -B replay.py
python3 -B replay.py --full
python3 -B replay.py --cross-review
~~~

The recorded altered operation makes `python3 -B replay.py --mutate` exit with code 1. The attachment contains the source, explicit apparatus, all original-launch or declared conditional records, and a file-by-file distinction between pinned and local bytes. Previous source and independently signed evidence are included intact. [Clean replay](VALIDATION.json) · [Source attachment](source.tar.gz) · [Preceding packet](PREVIOUS.tar.gz) · [Simulator](SIMULATOR.md)

The current public M10 column records Interval Echo. This packet assesses the zero-charge Mamenas–Visser law. The owner requested local preparation only. [Official authority](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L452) · [Checklist](CHECKLIST.md) · [Local cell](CELL.md)
