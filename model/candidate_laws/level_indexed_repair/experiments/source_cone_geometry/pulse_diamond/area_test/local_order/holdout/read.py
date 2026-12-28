"""Read a frozen three-action window from independently matched local payment books."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[4] / "cut_variance"
sys.path.insert(0, str(CUT / "entropy_volume/material_probe"))
from read_probe import MASKS, after_source, book, load, transfers  # noqa: E402

HELD = (1502, 1503, 1504, 1505)
RECEIVE_FIRST = "receive 371, pay 381"
PAY_FIRST = "pay 381, receive 371"


def observed(row):
    state = {int(h): rec for h, rec in row["state"].items()}
    words = book(row["words"])
    events = {}
    for peer in state[434]["near"]:
        for u, v in ((434, peer), (peer, 434)):
            side = state[u]["near"].index(v)
            incoming = 3 + state[v]["priority"].index(u)
            for (
                ordinal,
                issue_entry,
                issue_credit,
                take_entry,
                take_credit,
            ) in transfers(words, state, u, v):
                issue = words[u][
                    issue_entry - state[u]["credit"] - state[u]["debit"] - 1
                ]
                receipt = words[v][
                    take_entry - state[v]["credit"] - state[v]["debit"] - 1
                ]
                assert (
                    issue & 7 == side
                    and receipt & 7 == incoming
                    and issue >> 3 == receipt >> 3
                )
                entry = issue_entry if u == 434 else take_entry
                assert entry not in events
                events[entry] = dict(
                    action=("pay " if u == 434 else "receive ") + str(peer),
                    ticket=[u, side, ordinal],
                    issue=[issue_entry, issue_credit],
                    recipient=v,
                    receipt=[take_entry, take_credit],
                    payload=issue >> 3,
                )
    start = state[434]["credit"] + state[434]["debit"]
    assert sorted(events) == list(range(start + 1, start + len(words[434]) + 1))
    anchors = sorted(
        entry for entry, event in events.items() if event["action"] == "receive 381"
    )
    chosen = anchors[1] if len(anchors) >= 2 else None
    window = (
        [events[chosen + i] for i in range(3) if chosen + i in events]
        if chosen is not None
        else []
    )
    following = ", ".join(ev["action"] for ev in window[1:])
    outcome = (
        "not reached"
        if chosen is None
        else (following if following in (RECEIVE_FIRST, PAY_FIRST) else "other action")
    )
    return dict(
        creditsAtStart=state[434]["credit"],
        entries=len(events),
        receiptsFrom381=len(anchors),
        anchorLocalRank=chosen - start if chosen is not None else None,
        outcome=outcome,
        window=window,
    )


def check_discovery(arms, raw):
    sources = load(CUT / "nested_sources/books-202-1501.json.gz")
    archived = load(CUT / "entropy_volume/material_probe/paired-1501.json.gz")
    base = {int(h): rec for h, rec in sources["sites"].items()}
    for k, measured in raw.items():
        state = after_source(
            base, book(sources["modes"]["location"]["runs"][k]["words"])
        )
        for h, observed in measured["state"].items():
            canonical = state[int(h)]
            assert all(observed[key] == canonical[key] for key in observed)
            assert measured["words"][h] == archived[k]["11+10"].get(h, "")
    for k, direction in (("10", RECEIVE_FIRST), ("11", PAY_FIRST)):
        a = arms[k]
        assert a["outcome"] == direction and a["anchorLocalRank"] == 11
        assert a["window"][0]["ticket"] == [381, 0, 683]
        assert a["window"][0]["receipt"] == [4132, 2065]


def pair_outcome(a, b):
    if (a, b) == (RECEIVE_FIRST, PAY_FIRST):
        return "discovery direction"
    if (a, b) == (PAY_FIRST, RECEIVE_FIRST):
        return "reverse direction"
    if a == b and a in (PAY_FIRST, RECEIVE_FIRST):
        return "same enrolled order"
    return "other or incomplete"


def analyze():
    raw = load(HERE / "books.json.gz")
    assert set(map(int, raw)) == {1501, *HELD}
    out = {}
    for seed in (1501, *HELD):
        k = str(seed)
        assert set(map(int, raw[k])) == set(MASKS)
        for m, arm in raw[k].items():
            pairs = ((0, 3), (2, 9), (4, 13), (6, 1))
            assert arm["sourceGrants"] == [
                pair[(int(m) >> i) & 1] for i, pair in enumerate(pairs)
            ]
        arms = {m: observed(row) for m, row in raw[k].items()}
        if seed == 1501:
            check_discovery(arms, raw[k])
        out[k] = dict(
            pair10and11=pair_outcome(arms["10"]["outcome"], arms["11"]["outcome"]),
            arms=arms,
        )
    held = [arm for s in HELD for arm in out[str(s)]["arms"].values()]
    assert len(held) == 32 and all(
        arm["receiptsFrom381"] >= 2 and arm["outcome"] == "other action" for arm in held
    )
    assert Counter(len(arm["window"]) for arm in held) == {3: 24, 2: 8}
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    data = analyze()
    path = HERE / "outcomes.json"
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    for seed, row in data.items():
        print(
            seed,
            row["pair10and11"],
            row["arms"]["10"]["outcome"],
            "/",
            row["arms"]["11"]["outcome"],
            dict(Counter(arm["outcome"] for arm in row["arms"].values())),
        )
