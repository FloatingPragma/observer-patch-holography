# Reproduce the local closure study

Each row ZIP contains all the members of its preceding release under `previous/`, along with the new evidence bank, instrument and a standard-library replay. Extract the ZIP, change into its `OW-XX` directory and run `python3 -I -B headline.py`. The scientific studies retain their RER paths. References from a scientific note to other historical studies can be opened in the restored tree.

The new common `SCIENCE.zip` contains the Git evidence bundle, baseline inventory, every current study, the observed input overlay and the audited recovery program. An existing local clone of [RER with this public commit](https://github.com/FloatingPragma/observer-patch-holography/tree/6bf94c39e82f255cdcab6e01a8593a3ba70c69d3) supplies the bundle's prerequisite. Use a Python interpreter with RER's NumPy and SciPy environment. From a directory containing this version of the scientific ZIP run

~~~sh
python3 -m zipfile -e SCIENCE.zip extracted-kit
/path/to/rer/.venv/bin/python -B extracted-kit/science.py --restore SCIENCE.zip --base-repo /path/to/rer
~~~

The verifier restores the recorded commit in a temporary local clone, verifies each input hash and executes each declared acquisition with the restored inputs. The ZIPs themselves include the compact previous and new evidence replays. The preceding common source kit in RER’s `electron_followup/` directory reproduces the older development acquisitions. No held future comparison is used.
