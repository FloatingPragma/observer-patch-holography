"""First deliveries on a loop, dated only by local issue and receipt order."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "loops.py"))
RING = (11, 14, 29, 30, 37, 26, 17, 18)
PATH = RING + RING[:1]
BUYERS = RING[1::2]
ORDERS = ("opposed", "mixed", "reversed")
DOSES = (96, 192, 6480)
FILE = HERE / "order.json.xz"


def neighbours(i):
    """Plus and minus neighbours of the station in slot i."""
    before, after = RING[i - 1], RING[(i + 1) % len(RING)]
    return (after, before) if i % 2 else (before, after)
