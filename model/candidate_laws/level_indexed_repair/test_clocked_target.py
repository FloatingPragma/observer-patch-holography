"""Audit who paid for the clocked return and the two independent measurements."""

from copy import deepcopy
from hashlib import sha256
import gzip
from pathlib import Path
from runpy import run_path
import subprocess
import sys

import pytest


HERE = (Path(__file__).parent / "experiments/particle_identification/energy"
        / "recoil/shared_motion_reading/hold")


def test_readings():
    read = run_path(str(HERE / "read.py"))
    rows = read["check"]()
    assert sum(rows.values()) == 48
    assert rows["outer", 3, "together", "joint", 4] == 4
    assert rows["long", 3, "late", "return", 1] == 4
    side = run_path(str(HERE / "orders.py"))
    assert side["check"]() == {
        "full ticket comparisons": 144, "dark": 48, "selected": 48, "control": 48,
        "short classification": 24, "long separated": 16,
    }
    answers = run_path(str(HERE / "answer.py"))["check"]()
    assert len(answers) == 14
    assert answers["through/0/late"] == (["driver"], [1, 1], [3, 3])
    assert answers["through/0/early"] == (["target"], [1, 1], [3, 3])
    assert answers["through/1/together"] == (["driver", "target"], [1, 3], [3, 3])


def test_lost_confirmation_and_wrong_bid():
    read = run_path(str(HERE / "read.py"))
    key = "0/3/hit/long/0"
    old = read["load"](read["ROUND"] / "books.json.gz")[key]
    good = read["load"](HERE / "books.json.gz")[key]["early"]
    row = deepcopy(good)
    del row["pages"]["2042"]
    with pytest.raises(AssertionError):
        read["read"](old, row, "long")
    row = deepcopy(good)
    row["tests"]["2037"][0][0][0] -= 1
    with pytest.raises(AssertionError):
        read["read"](old, row, "long")


def test_books():
    for name, digest in {
        "books": "9d4ce29ddb80db860cd9a086d2bf57aab76374d7e2de0a6b4aa9cf27e873a91f",
        "pilot": "47bd8a1a1ff2dc2ed08da6541c1b4d9ee3ac55038dfaaab8c56a2b73a99faa1e",
        "side": "f1b380ecf7b69aba3f9d3305e8bac8a4edbcd3db7b5d1addc51882366e5a8a44",
        "echoes": "71f4f776935e8a5a0abc45e0cb15ddd81bc02f60f7a04291b4ef77d58540c237",
    }.items():
        raw = gzip.decompress((HERE / f"{name}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == digest


@pytest.mark.skipif(sys.platform != "linux", reason="Native Linux replay")
@pytest.mark.parametrize("file", ["acquire.py", "side.py", "echoes.py", "../echo_clocks/acquire.py"])
def test_clearance_and_replay(file):
    subprocess.run([sys.executable, "-IB", str(HERE / file)], check=True)
