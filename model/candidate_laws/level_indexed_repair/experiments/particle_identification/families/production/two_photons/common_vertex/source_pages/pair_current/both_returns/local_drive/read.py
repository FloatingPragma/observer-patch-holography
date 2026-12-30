"""Check every signed physical ticket without loading the simulation."""

from collections import Counter
from pathlib import Path
import gzip
import json


ARMS = {
    2: (33363974, 33363971, 33360900, 33363992),
    3: (33360903, 33360898, 32674309, 33360921),
}
ORDERS = ("successive L first", "successive R first")
WITNESSES = ("33360896", "32674305")


def balanced(words):
    issues = Counter()
    receipts = Counter()
    for home, entries in words.items():
        h = int(home)
        for v in entries:
            if v > 0:
                issues[h, v] += 1
            else:
                receipts[-v, h] += 1
    assert issues == receipts


def verify():
    cases = json.loads(
        gzip.decompress(Path(__file__).with_name("tickets.json.gz").read_bytes())
    )
    assert len(cases) == 80
    counts = Counter()
    exceptions = set()
    exposures = {tuple(map(int, key.split("/")[1:3])) for key in cases}
    assert len(exposures) == 20
    for key, case in cases.items():
        arm, opening, axis, priority = map(int, key.split("/"))
        catcher, relay, adjacent, turn = ARMS[arm]
        assert set(case) == {"joint", *ORDERS, "fresh", "empty"}
        for kind, preparation in case.items():
            source = preparation["source"]
            balanced(source)
            witnessed = any(
                len(entries := source.get(w, [])) >= 2 and max(entries[:2]) < 0
                for w in WITNESSES
            )
            assert witnessed == (kind == "joint")
            assert preparation["intakes"] == (
                [[-33363969], [-33360896]] if kind in ("joint", *ORDERS) else [[], []]
            )
            if kind in ORDERS:
                assert source != case["joint"]["source"]
            for direction, trial in preparation["drives"].items():
                drive = {
                    "out": {str(relay): [adjacent], str(adjacent): [-relay]},
                    "in": {str(adjacent): [relay], str(relay): [-adjacent]},
                    "quiet": {},
                }[direction]
                assert trial["drive"] == drive
                balanced(trial["release"])
                model = case["joint"]["drives"][direction]
                if kind == "empty":
                    assert trial["release"] == {}
                    continue
                assert trial["release"] == model["release"]
                expected = {
                    "in": [-catcher, adjacent],
                    "out": [-catcher, turn, -turn, catcher],
                    "quiet": [-catcher, adjacent, -adjacent, turn, -turn, catcher],
                }[direction]
                assert trial["relay"] == trial["release"][str(relay)] == expected
                if kind == "joint":
                    counts["drive/arm histories"] += 1
                elif kind in ORDERS:
                    for field in ("double_release", "local_race"):
                        balanced(trial[field])
                    assert trial["double_release"] == model["double_release"]
                    debt = trial["local_race"] != model["local_race"]
                    different_lane = trial["next_lane"] != model["next_lane"]
                    assert debt == different_lane
                    assert debt == (
                        (opening, axis, kind, direction) == (512, 0, ORDERS[0], "quiet")
                    )
                    if debt:
                        expected = [adjacent, -adjacent]
                        if arm == 2:
                            expected.reverse()
                        assert model["local_race"][str(relay)][:2] == expected
                        assert trial["local_race"][str(relay)][:2] == expected[::-1]
                        exceptions.add((arm, priority))
                    if direction != "quiet":
                        counts["powered simultaneous comparisons"] += 1
    assert exceptions == {(arm, priority) for arm in ARMS for priority in (0, 1)}
    assert counts == {
        "drive/arm histories": 240,
        "powered simultaneous comparisons": 320,
    }
    print(
        "240 same-source releases match all three occupied controls. Neither empty catcher pays."
    )
    print(
        "320 powered comparisons match under either independent simultaneous challenge."
    )
    print(
        "On opening 512, axis 0, the quiet two-relay challenge distinguishes the left-first control at both mouths and priorities."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions.")
    verify()
