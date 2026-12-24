"""Current repair laws and the original import paths of archived comparisons."""

from pathlib import Path

# Keep the original imports used by the archived replays.
# Candidate discovery scans the physical candidate directory only.
_model = Path(__file__).resolve().parents[1]
__path__.append(str(_model / "archived_laws"))
