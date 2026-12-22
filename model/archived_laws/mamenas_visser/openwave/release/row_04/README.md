# Reproduce the Mamenas–Visser free-release test

On one 12-port cell, a port observer compares two copies with a common service history. The calculated SWAP-plus probability stays at one at the originally polarized port and two thirds at each background port. The saved draws resolve every hidden address through 150 bookings. They also distinguish endpoint exchange and polarization erasure. The larger register, shared settings, one-sector launch and terminal comparison are part of the declared experiment. [Equations, controls and scope](METHOD_NOTE.md)

From the root of the **prepared source checkout**, run the receipt check and author replay. The small check uses Python's standard library. The full computation was tested with Python 3.12.6, NumPy 2.3.5 and SciPy 1.18.1. The domain tests also use pytest 9.0.2.

~~~sh
python3 openwave/mamenas_visser/row_04/headline.py
OPENBLAS_NUM_THREADS=1 python3 -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_04.independent_release --check
python3 -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_04/independent_release
LC_ALL=C shasum -a 256 -c openwave/mamenas_visser/row_04/SOURCE.sha256
~~~

In the research working tree, run the sibling `headline.py` or use the same module command. The tested source and original inputs have their candidate-relative paths in [the source manifest](SOURCE.sha256). The two full terminal and calibration streams are saved in the candidate's `row_04/independent_release/records.json`. The basic address result extends to any finite history on the stated apparatus. The finite-sample confidence bound above the discrimination threshold is quantified through 150 bookings.

The row is on **HOLD for a full-credit filing**. A spectroscopy experiment fixed the material preparation. The first published two-endpoint product rule and the stability pilot appear together. A later Bell calibration audits that rule's consequence and cannot date the original choice. The simulations provide historical model evidence. The [public display](https://floatingpragma.ai/oph/simulation/openwave/row-4/) shows the previously adopted Interval Echo release and its marks. [Platform decision](https://github.com/openwave-labs/openwave/pull/754)
