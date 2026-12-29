"""Score the common contact, paid neighbour readings and the receiver-door control."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE.parent / "read.py"))
CAL = RETURN["PRIOR"]


def main():
    data = CAL["load"](HERE / "books.json.gz")
    ring, rim = data["ring"], data["rim"]
    sites, roster, cases = ring + rim, data["roster"], data["cases"]
    meter = RETURN["effective_meter"](sites)
    a, b = ring[2:4]
    third = F(1, 3)
    scientific = {}
    for key, sign, rx, next_site in (
        ("common/0", third, 1, a),
        ("common/5", -third, 2, ring[4]),
        ("advanced/0", third, 1, ring[4]),
    ):
        row = cases[key]
        assert row["cold"] == cases[key.split("/")[0] + "/None"]["cold"]
        contacts = RETURN["contacts"](row, roster)
        [k] = [i for i, event in enumerate(contacts) if event[:2] == (a, b)]
        assert contacts[k] == (a, b, rx)
        assert contacts[k + 1][:2] == (b, next_site)
        assert row["grants"] == [ring[int(key[-1])]]
        assert sum((u, v) == (a, b) for u, v, _ in contacts[: k + 1]) == 1
        snapshots, _ = CAL["track"](row, roster, sites, meter)
        initial = {a: third}
        if sign < 0:
            initial[b] = -2 * third
        expected_after = {a: 2 * third, b: sign - 2 * third}
        assert snapshots[k : k + 2] == [(initial, {a: 1}), (expected_after, {b: 1})]
        assert initial.get(b, 0) - third == expected_after[b]
        assert row["cuts"][k]["entries"] == {str(a): "00", str(b): "03"}
        # A separate local copy before the incoming payment names its next actual payee.
        first = row["cuts"][k - 1]["panel"][str(b)][0]
        assert first[0] == 1 and first[4] == next_site
        assert row["cuts"][k]["panel"][str(b)][0][0] == 0
        assert row["cuts"][k]["panel"][str(b)][0][4] == next_site
        scientific[key] = contacts, snapshots
        print(
            key,
            "receiver credit",
            rx,
            "pair sum",
            sign,
            "flux",
            -third,
            "next payee",
            next_site,
        )
    pos, neg = (scientific[k][0] for k in ("common/0", "common/5"))
    assert pos[-1][1] == neg[-1][1] == rim[2]
    assert scientific["advanced/0"][0][-1][1] == rim[3]
    # Only the receiver's opening hand differs between matched scientific blanks.
    blank = [cases[z + "/None"] for z in ("common", "advanced")]
    before, after = [
        CAL["PRICES"](row["cold"], roster, Counter(), Counter()) for row in blank
    ]
    assert all(before[u][0] == after[u][0] for u in sites)
    assert [u for u in sites if before[u] != after[u]] == [b]
    for row in blank:
        assert row["grants"] == row["cuts"] == []
    for j in (2, 3):
        row = cases[f"deposit/{j}"]
        snap, _ = CAL["track"](row, roster, sites, meter)
        assert row["grants"] == [rim[j]] and not row["cuts"]
        assert snap == [({rim[j]: meter[6 + j]}, {rim[j]: 1})]
    print(
        "A single earlier door choice switches the positive flight's next payee and final catcher."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
