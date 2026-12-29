"""Transfer the restored-work comparison to funding sites on both optical paths."""

from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
METER = HERE.parents[2] / "energy/rest_pair/optical_x"
starts = run_path(str(HERE / "starts.py"))
meter = run_path(str(METER / "read.py"))
data = meter["load"](METER / "books.json.gz")


def check(sense):
    path, source = starts["guide"](sense)
    upstream = set(path[:-6])
    ref = data[f"{sense}/flight"]
    assert sha256(bytes.fromhex(source["science"])).hexdigest() == ref["ref"]["prefix"]
    assert path[-1] == meter["X"] and path[-2] == meter["A"]
    assert ref["rows"] == data["1/flight"]["rows"]
    assert ref["rows"]["optical"] == ref["rows"]["direct"]
    short = data[f"{sense}/last"]["rows"]["optical"]
    turn = "32676874"
    assert meter["BASE"]["incoming"](
        {int(u): r for u, r in ref["roster"].items()},
        32676879, ref["rows"]["optical"]["1/1"][0],
    ) == [int(turn)]
    assert ref["rows"]["optical"]["1/1"][0][turn] == "0401"
    assert short["1/1"][0][turn] == "0400"
    assert starts["reader"]["peers"](int(turn))[:2] == (32676891, 32676879)
    region = set(map(int, ref["roster"]))
    assert len(region) == 22 and region.isdisjoint(upstream)
    funds = {meter[k] for k in ("A", "X", "M", "K", "B")} | {meter["PROBES"][1]}
    assert funds <= region
    for tests in ref["rows"].values():
        for stages in tests.values():
            assert all(set(map(int, stage)) <= region for stage in stages)
    return path, ref


def replay(c, width, sense):
    path, ref = check(sense)
    n = len(path) - 6
    ref_bank, ids, _ = c["mounted"](width, sense, "flight", meter["X"])
    # Recover only the laboratory opening, before any admission. The reserved
    # bank's allocation budget includes the grant and must not be used here.
    lab = c["LAB"]
    opening = replace(ref_bank.a, stock=ref_bank.opening_stock.copy())
    initial = lab["SP"]["Settlement"](opening).advance()
    assert initial.settled and not c["book"](initial) and not initial.mask.any()
    for i in (0, 1, 77, n // 2, n - 2, n - 1):
        bank, actual = c["travel"](initial, ids, [path[i]])
        assert actual == starts["bilateral"](path[i:])
        assert c["book"](bank) == actual
        terminal = None
        for kind, x in (("optical", 1), ("A", 0), ("direct", 1)):
            body = bank if kind == "optical" else c["control"](bank, ids, kind)
            for ap, xp in c["menus"](1, x):
                restore = (ap, xp) == (1, 2 - x)
                end, stages = c["assay"](body, ids, ap, xp, restore)
                expected = ref["rows"][kind][f"{ap}/{xp}"]
                assert [{str(u): w for u, w in step.items()} for step in stages] == expected
                assert (c["TGT"] in stages[4]) == restore
                if restore:
                    if terminal is None:
                        terminal = c["capacity"](end)
                    assert c["capacity"](end) == terminal
                    assert ap + xp + 5 == 8 - x
    print(f"Width {width}, circulation {sense}. Six launches, three preparations, three bids each.", flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions. Use --native for fresh assays.")
    meter["main"]()
    for sign in (-1, 1):
        check(sign)
    print("Both paths avoid upstream overlap in all 22 work stations.")
    if sys.argv[1:]:
        rig = run_path(str(METER / "capture.py"))
        for collar in (3, 4):
            for sign in (-1, 1):
                replay(rig, collar, sign)
