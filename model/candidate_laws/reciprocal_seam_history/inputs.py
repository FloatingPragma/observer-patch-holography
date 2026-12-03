"""Authenticate retained wiring and require explicit inputs for retired collider studies."""
import gzip
from hashlib import sha256
import os
from pathlib import Path

TILE = Path(__file__).resolve().parents[1] / (
    "reciprocal_seam/openwave/row_12/submission_preparation/source/compact-cells.json.gz"
)
TILE_SHA256 = "5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413"


def tile_bytes(path=None):
    path = TILE if path is None else Path(path)
    raw = path.read_bytes()
    if raw.startswith(b"\x1f\x8b"):
        raw = gzip.decompress(raw)
    if sha256(raw).hexdigest() != TILE_SHA256:
        raise ValueError("Compact cell geometry differs from the registered RER wiring")
    return raw


def archive_checkout():
    configured = os.environ.get("OPH_HISTORICAL_LDC_CHECKOUT")
    if not configured:
        raise FileNotFoundError(
            "This historical comparison requires its original collider preparations and tools. "
            "Set OPH_HISTORICAL_LDC_CHECKOUT to the archived checkout identified in the study."
        )
    root = Path(configured)
    if not root.is_dir():
        raise FileNotFoundError(f"No archived collider checkout at {root}")
    return root


def archive_data():
    return archive_checkout() / "docs/LSS/data"


def science_module(name):
    """Resolve a commissioned instrument only when an archived study requests it."""
    from importlib import import_module
    import sys
    folder = archive_checkout().resolve() / "science"
    expected = folder / (name + ".py")
    if not expected.is_file():
        raise FileNotFoundError(f"The archived collider instrument {expected} is required")
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))
    module = import_module(name)
    if Path(module.__file__).resolve() != expected:
        raise ValueError(f"Collider instrument {name} came from a different checkout")
    return module
