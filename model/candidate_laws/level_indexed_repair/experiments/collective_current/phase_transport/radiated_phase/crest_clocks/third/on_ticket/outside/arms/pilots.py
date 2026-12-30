"""Two local counters with their own funding, between two first reports."""

from hashlib import sha256
import json
import lzma
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "pilots.json.xz"
CLOCK = {0: 5, 10: 23}
STARTS = (3, 21, 19)
SEEDS = (31000, 31001)
ARMS = ("both", "no16", "no1", "solo", "low")
