"""Current repair laws and the original import paths of archived comparisons."""

from pathlib import Path

# Spindle, Loom and Duet still use readers and carrier operations from older
# experiments. Keep their module names stable without listing them as candidates.
__path__.append(str(Path(__file__).resolve().parents[1] / "archived_laws"))
