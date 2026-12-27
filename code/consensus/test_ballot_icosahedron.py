import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).with_name("ballot_icosahedron.py")


def test_ballot_counts_on_the_icosahedron():
    out = subprocess.run([sys.executable, str(SCRIPT)], capture_output=True, text=True, check=True).stdout
    counts = json.loads(out)
    assert counts == {
        "words": 1048576,
        "settled": 133630,
        "unanimous_settled": 2,
        "more_than_one_settled_word": 474412,
        "independent_sets": 5828,
        "reach_unanimous_some_order": 11656,
        "reach_unanimous_every_fair_order": 7736,
    }
