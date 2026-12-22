"""Earlier experiments, with the shared readers required by relative imports."""

from pathlib import Path

__path__.append(str(Path(__file__).resolve().parents[1] / "law_support"))
