"""Decode probe records first, then unblind donor labels and audit every ticket."""

import argparse
from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from signed_parity import decode, parity_basis  # noqa: E402
from verify import contacts  # noqa: E402
from check import stopping  # noqa: E402


def load(name):
    return json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))


def score(public, predictions):
    forecasts = json.loads((HERE / "forecasts.json").read_text())
    hidden = load("sealed")
    doors, priority = public["doors"], public["priority"]
    hands = hidden["preparedHands"].copy()
    totals = Counter()

    def audit(tape, grants, purpose):
        rows = contacts(tape, doors, priority, hands)
        assert all(
            sum(r[:3]) - sum(r[3:]) == grants.get(u, 0) for u, r in enumerate(rows)
        )
        to_sink = sum(
            r[j] for u, r in enumerate(rows) for j, v in enumerate(doors[u]) if v == 38
        )
        assert to_sink == sum(grants.values())
        totals[purpose + "Working"] += sum(sum(r[3:]) for r in rows)
        totals[purpose + "Collector"] += to_sink

    audit(hidden["opening"], dict.fromkeys(range(38), 3), "settlement")
    site_words = parity_basis(doors)["siteSignatures"]
    refs = [site_words[i] for i in (22, 28, 26, 30)]
    masks = [k for k in range(1024) if all((k & w).bit_count() % 2 for w in refs)]
    assert len(masks) == 64
    sources = []
    assert len(public["trials"]) == 39
    for i, (trial, row, private) in enumerate(
        zip(public["trials"], predictions, hidden["trials"], strict=True)
    ):
        for train in (trial["before"], trial["after"]):
            assert len(train) == stopping(train, set(range(38))) <= 3**6
        for f in trial["before"]:
            audit(f, {26: 1}, "probe")
        u = private["donor"]
        audit(private["source"], {} if u is None else {u: 1}, "source")
        for f in trial["after"]:
            audit(f, {26: 1}, "probe")
        name = "blank" if u is None else str(u)
        word = row["parityWord"]
        odd = sum((m & word).bit_count() % 2 for m in masks)
        vector = [
            row[k]
            for k in ("parityWord", "selectedParity", "signedTernary", "residueModSix")
        ] + [odd]
        assert vector == forecasts[name]
        sources.append(
            dict(
                donor=u,
                comparison=i,
                word=word,
                ternary=row["signedTernary"],
                residue=row["residueModSix"],
                compatibleOdd=odd,
                probes=[len(trial["before"]), len(trial["after"])],
            )
        )
    assert {row["donor"] for row in sources} == {None, *range(38)}
    sources.sort(key=lambda r: -1 if r["donor"] is None else r["donor"])
    classes = {}
    for r in sources:
        classes.setdefault((r["word"], r["ternary"]), []).append(r["donor"])
    assert len({r["word"] for r in sources}) == len(sources) == len(classes)
    doubles = []
    for a, b in combinations(sources[1:], 2):
        code = (a["word"] ^ b["word"], (a["ternary"] + b["ternary"] + 1) % 3 - 1)
        for single in classes.get(code, []):
            doubles.append([single, a["donor"], b["donor"]])
    assert [33, 35, 37] in doubles
    return dict(
        sources=sources,
        tickets=dict(totals),
        fullMeterAlternatives=list(classes.values()),
        predictedSinglePairMatches=doubles,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--blind-only", action="store_true")
    args = cli.parse_args()
    panel = load("books")
    readings = decode(panel["doors"], panel["trials"])
    if args.blind_only:
        print(json.dumps(readings))
    else:
        out = score(panel, readings)
        raw = json.dumps(out, indent=2, sort_keys=True) + "\n"
        p = HERE / "readings.json"
        if args.record:
            with p.open("x") as f:
                f.write(raw)
        assert p.read_text() == raw
        print(
            "Checked all 38 donors and blank;",
            len(out["fullMeterAlternatives"]),
            "full meter classes.",
            out["tickets"],
        )
