"""Check the assessment against the saved per-law results."""

import json
from pathlib import Path
import numpy as np
from .generate import ARMS, KEYS, REVISION


def test_receipt():
    r = json.loads(Path(__file__).with_name("measured.json").read_bytes())
    assert r["ldc"] == REVISION and set(r["pins"]) == set(ARMS)
    assert r["omitted"] == [] and r["field"]["used"] == len(KEYS) == 384
    (field,) = r["field"]["common"]
    assert field[0] < 1 / 9 < field[1]
    expected = {"projection": 1, "spindle": -1, "loom": -1}
    for arm, sign in expected.items():
        law = r[arm]
        primary = law["primary"]
        target = law["ahead"]
        assert abs(target["readings"] - target["expected"]) <= target["allowance"]
        assert target["readings"] == target["all"]["n"]
        for d in (primary, law["twice"], target["all"], target["twice"]):
            assert sign * d["log_advantage"]["reset"] > np.log(1000)
            if arm == "projection":
                assert min(d["log_advantage"].values()) > np.log(1000)
        for test in (primary["parity"], primary["address"], law["channel"]):
            assert (test["observed"] > test["upper"] + test["allowance"]) == (
                arm == "projection"
            )
        plus = law["positive"]["parity"]
        assert plus["observed"] <= plus["upper"] + plus["allowance"]
    law = r["projection"]
    for row in (law["internal"], law["primary"]["step"], law["twice"]["step"]):
        (interval,) = row["retained"]
        assert 0 < interval[0] < 1 / 3 < interval[1]
    assert law["primary"]["positive"] == 3645
    assert (law["primary"]["n"], law["twice"]["n"]) == (19098, 17301)
    assert law["ahead"]["all"]["n"] == 2381
    replication = json.loads(Path(__file__).with_name("replication.json").read_bytes())
    assert replication["memory"] == r["memory"]
    assert replication["pin"] not in r["pins"].values()
    assert replication["bookings"] == 384 and not replication["omitted"]
    assert replication["readings"] == 19225 and replication["count"]["observed"] == 3589
    assert replication["count"]["upper"] > 0.01
    assert replication["interval"][0] < 0 < replication["interval"][1]
    waits = json.loads(Path(__file__).with_name("wait.json").read_bytes())
    for arm in ARMS:
        w = waits[arm]
        assert w["counts"][0] == r[arm]["positive"]["n"]
        assert w["immediate"]["keep"] and w["native"]["keep"]
        assert not w["stopped"]["keep"] and not w["only_last"]["keep"]
        (interval,) = w["retained"]
        assert 0 < interval[0] < np.sqrt(field[0]) < np.sqrt(field[1]) < interval[1]
    assert (
        abs(law["channel"]["projected"] - law["channel"]["observed"])
        <= law["channel"]["allowance"]
    )
