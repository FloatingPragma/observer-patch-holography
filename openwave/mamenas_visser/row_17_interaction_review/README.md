# OW-17 · Nuclear structure (levels, halos)

**Mamenas–Visser Partial. Full-criterion filing HOLD.** Two independent clocks resolve a 0.0341-radian joint shift after subtracting both single-stock responses. Removing one mark from four gives a positive reading in all 16 held comparisons. Testing all eight breakup partitions reveals a negative four-free-fragment threshold, −0.671 to −0.642 radians. A separate exchange meter resolves travelling few-mark binding and exactly zero rest gaps. Full credit requires isotope-identified intrinsic separation and excitation energies on one reference, and a physical halo parent, daughter and calibrated lifetime. [Clause-by-clause assessment](CLAUSES.md) · [Method](METHOD_NOTE.md) · [Independent review](REVIEW.md)

## Reproduce the comparison

From this folder with Python 3.12, NumPy and SciPy, run the following offline. The first command checks the packet manifest. The second reads the shared observer counts. The third rebuilds the native interventions from the pinned inputs. The final command runs a separately written finite calculation.

~~~sh
python3 -B verify_manifest.py
python3 -B replay.py
python3 -B replay.py --full
python3 -B replay.py --cross-review
~~~

The recorded altered operation makes `python3 -B replay.py --mutate` exit with code 1. The attachment contains the source, explicit apparatus, all original-launch or declared conditional records, and a file-by-file distinction between pinned and local bytes. Previous source and independently signed evidence are included intact. [Clean replay](VALIDATION.json) · [Source attachment](source.tar.gz) · [Preceding packet](PREVIOUS.tar.gz) · [Simulator](SIMULATOR.md)

The current public M10 column records Interval Echo. This packet assesses the zero-charge Mamenas–Visser law. The owner requested local preparation only. [Official authority](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L452) · [Checklist](CHECKLIST.md) · [Local cell](CELL.md)
