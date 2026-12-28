"""Enumerate funding assignments independently and compare them with the page records."""

from pathlib import Path
import json


def assignments(arm, launches, junction):
    states = {(tuple(launches), ())}
    for u, _, _, v, _, _ in arm["edges"]:
        after = set()
        for sites, exits in states:
            for i, site in enumerate(sites):
                if site == u:
                    onward = (*sites[:i], v, *sites[i + 1 :])
                    after.add((onward, exits + ((v, i),) if u == junction else exits))
        assert after
        states = after
    return {exits for sites, exits in states}


data = json.loads(Path(__file__).with_name("receipts.json").read_bytes())
cases = data["exposures"]
j, v = data["junction"], data["namedNewReceiver"]
a, b = data["positiveFace"][0], data["negativeFace"][0]
assert (a, b, j, v) == (11, 19, 8, 21)
for key, arm in cases.items():
    setting, grammar, priority = key.split("-")
    sources = {"A": [a], "B": [b], "both": [a, b], "stagger": [a, b]}[setting]
    valid = assignments(arm, sources, j)
    if setting == "both":
        assert valid == {((21, 0), (3, 1)), ((21, 1), (3, 0))}
    if setting == "stagger":
        assert valid == {((21, 0), (3, 1))}
    # The solver only gives B a possible founding unit at its own source,
    # which remains untouched until the registered release in the stagger.
    assert len(valid) == (2 if setting == "both" else 1)
    by_kind = [(e["kind"], e["clock"]["credit"]) for e in arm["junctionBook"][1:]]
    assert by_kind == {
        "both": [("credit", 1), ("credit", 2), ("debit", 2), ("debit", 2)],
        "stagger": [("credit", 1), ("debit", 1), ("credit", 2), ("debit", 2)],
    }.get(setting, [("credit", 1), ("debit", 1)])
    calibration = []
    for single in ("A", "B"):
        r = cases[f"{single}-{grammar}-{priority}"]["junctionFrames"][-1]
        [page] = r["recipientRetains"]
        calibration.append(tuple(page))
    assert calibration[0] != calibration[1]
    payouts = [f for f in arm["junctionFrames"] if "to" in f]
    if setting == "both":
        got = arm["junctionFrames"][0]["receipts"]
        assert {tuple(x[3][0]) for x in got} == set(calibration)
        assert sum(x[2] == 7 for x in got) == 2
        for out in payouts:
            expected = (
                set(calibration) if grammar == "distinct" else {tuple(got[0][3][0])}
            )
            assert set(map(tuple, out["offered"])) == expected
        assert payouts[0]["recipientRetains"] == payouts[0]["offered"]
    if setting == "stagger" and grammar == "distinct":
        assert [set(map(tuple, f["offered"])) for f in payouts] == [
            {calibration[0]},
            set(calibration),
        ]
    if key == "both-same-reverse":
        assert payouts[1]["offered"] == [[0, 2, 32, 1]]
        assert payouts[1]["recipientRetains"] == [[0, 2, 64, 1]]
print(
    len(cases),
    "exposures; joint records admit both assignments; staggered records force one",
)
