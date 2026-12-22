# Recover the full acquisition

The compact packet replays with Python's standard library. Its previous review retains its original member files under `previous/`. New studies use their repository paths under `model/`. Links to earlier studies in the scientific notes use the same paths in the full restored scientific tree.

The common `SCIENCE.zip` contains the original Git evidence bundle, the historical inventory, the new acquisition code and measurements, and a runnable verifier. Provide a local clone of [public RER at the prerequisite](https://github.com/FloatingPragma/observer-patch-holography/tree/6bf94c39e82f255cdcab6e01a8593a3ba70c69d3) and a Python environment with its scientific requirements installed. Save the common ZIP, then run the following commands from its containing directory.

~~~sh
python3 -m zipfile -e SCIENCE.zip review-kit
/path/to/rer/.venv/bin/python -B review-kit/science.py --restore SCIENCE.zip --base-repo /path/to/rer
~~~

The verifier checks the earlier Git evidence, restores it in a temporary clone, overlays the exact follow-up sources, verifies the observed file inventory and reruns each acquisition. The complete review set also includes the compact row packets, decisions and manifests. The new studies use development inputs. The restore command does not exercise a prospective held acquisition.
