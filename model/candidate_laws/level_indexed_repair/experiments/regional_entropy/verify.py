"""Read the four distinguishable paid outcomes and evaluate the finite stock identity."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from math import log
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE
BITS = ("00", "01", "10", "11")


def entropy(probabilities):
    return -sum(float(x) * log(float(x)) for x in probabilities if x)


def read():
    cal = json.loads((SOURCE / "mail_calibration.json").read_bytes())
    archived = json.loads((SOURCE / "mail_readings.json").read_bytes())
    assert (
        sha256((SOURCE / "mail_calibration.json").read_bytes()).hexdigest()
        == archived["calibrationSHA256"]
    )
    tables = {}
    for reader in ("18", "52"):
        rule = cal["decoders"][reader]
        assert (
            rule["length"] == 5
            and rule["own"] is None
            and len(set(rule["table"].values())) == 4
        )
        tables[reader] = {word: answer for answer, word in rule["table"].items()}
    rows = []
    for state, trial in archived["cases"].items():
        words = {h: trial["readers"][h]["word"] for h in tables}
        coarse = tables["18"][words["18"]] == "11"
        full = tables["52"][words["52"]]
        assert full == tables["18"][words["18"]]
        if state not in BITS:
            assert full == "01" and trial["science"] == [0, 0]
            continue
        assert full == state and list(map(int, state)) == trial["science"]
        rows.append(
            dict(inside=coarse, outside=full, at18=words["18"], at52=words["52"])
        )
    completions = Counter(r["inside"] for r in rows)
    assert completions == {False: 3, True: 1}
    slopes = {}
    for label, yes in (
        ("both_high", lambda k: k == "11"),
        ("first_high_only", lambda k: k == "10"),
        ("equal", lambda k: k[0] == k[1]),
    ):
        cardinalities = Counter(yes(r["outside"]) for r in rows)
        values = []
        for t in (F(1, 4), F(1, 2), F(3, 4)):
            weights = {k: (t if k[0] == k[1] else 1 - t) / 2 for k in BITS}
            p = sum(w for k, w in weights.items() if yes(k))
            probabilities = [1 - p, p]
            s = entropy(probabilities)
            k = sum(
                float(w) * log(cardinalities[bit])
                for w, bit in zip(probabilities, (False, True), strict=True)
            )
            kl = sum(
                float(w) * log(float(w * 4 / cardinalities[bit]))
                for w, bit in zip(probabilities, (False, True), strict=True)
            )
            assert abs(s + k + kl - log(4)) < 1e-14
            values.append(
                dict(theta=str(t), pYes=str(p), entropyNats=s, completionNats=k, KL=kl)
            )
        derivative_probability = (F(values[2]["pYes"]) - F(values[0]["pYes"])) * 2
        pstar = F(values[1]["pYes"])
        assert pstar == F(cardinalities[True], 4)
        slope = float(derivative_probability) * log(float((1 - pstar) / pstar))
        slopes[label] = dict(
            yesCompletions=cardinalities[True],
            noCompletions=cardinalities[False],
            entropySlope=slope,
            completionSlope=-slope,
            examples=values,
        )
    return dict(source=archived["calibrationSHA256"], records=rows, menus=slopes)


if __name__ == "__main__":
    result = read()
    raw = json.dumps(result, indent=2) + "\n"
    if sys.argv[1:] == ["--record"]:
        (HERE / "records.json").write_text(raw)
    else:
        assert raw == (HERE / "records.json").read_text()
    print(
        "completion multiplicities 3:1 and 2:2; entropy slopes in nats",
        [v["entropySlope"] for v in result["menus"].values()],
    )
