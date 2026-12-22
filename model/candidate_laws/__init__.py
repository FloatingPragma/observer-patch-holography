"""Current repair laws and the original import paths of archived comparisons."""

from pathlib import Path

# Keep the original imports used by replays and the reference readers.
# Candidate discovery scans the physical candidate directory only.
_model = Path(__file__).resolve().parents[1]
__path__.extend(str(_model / name) for name in ("law_support", "archived_laws"))
