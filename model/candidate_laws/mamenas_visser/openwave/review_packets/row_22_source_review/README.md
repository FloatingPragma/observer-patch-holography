# OW-22 · Strong force: confinement

**Mamenas–Visser Partial. Full-criterion filing HOLD.** Moving a charge through a calibrated material link changes its retained exchange parity. On the enrolled field, two fixed charges at graph distance d require at least d odd links and a shortest path attains d. Across 39 distance increments the simultaneous 99% bounds span 0.9710–1.0286 work units per gateway. Leaving a supplied second pair at the pins returns the link work to zero.

The positive work is in a measured binary-flux sector. Full credit requires an approximately linear static potential near 1 GeV/fm between identified colour charges. Inferring it from this link meter also requires an independent way to bound screening and transfer its work and distance units. [Clause decisions](CLAUSES.md) · [Observer instruments and finite implication](METHOD_NOTE.md) · [Independent review](REVIEW.md)

## Reproduce the result

Run these commands from the unpacked directory with Python 3.12, NumPy and SciPy. The headline reads the recorded observations. The full run rebuilds the native sources, controls and finite inference in a temporary directory. The independent calculation has separate code.

~~~sh
python3 -B verify_manifest.py
python3 -B replay.py
python3 -B replay.py --full
python3 -B replay.py --cross-review
~~~

The changed physical instrument makes `python3 -B replay.py --mutate` exit with code 1. The package contains the exact local source, scientific records, scope, calibration choices and earlier sealed evidence. [Observations](reading/README.md) · [Executable source](source.tar.gz) · [Clean execution](VALIDATION.json) · [Preceding package](PREVIOUS.tar.gz)

The official M10 column is scored on Interval Echo. This local assessment is on the Mamenas–Visser zero-charge law. [Published criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L126) · [Official cell](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L458) · [Full local checklist](CHECKLIST.md)
