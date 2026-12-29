"""Use the actual outgoing 26-to-13 question for a prompt and a delayed reply."""

import argparse
from array import array
from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BRIDGE = runpy.run_path(str(HERE / "read.py"))
ARTIFACT = HERE / "prompt-books.json.gz"
CALLER, TARGET = 26, 13


def acquire():
    lab = runpy.run_path(str(BRIDGE["FREE"] / "acquire.py"))
    mounted = runpy.run_path(
        str(BRIDGE["LAW"] / "openwave/charge_profile/nested/acquire.py")
    )["mounted"]
    _, flights, path, legs, _ = BRIDGE["source"]()
    survey = lab["Settlement"](
        lab["prepare"](202, seed=1503, stock=4, reverse_priority=True)
    ).advance()
    opening = lab["settle"](survey, lab["grants"](11, lab["PAIRS"], "location"))
    assert (
        lab["since"](opening, lab["checkpoint"](survey))
        == lab["source_archive"](1503)["modes"]["location"]["runs"]["11"]["words"]
    )
    bank = lab["reserve"](opening, {47: 36})
    for flight in flights[:35]:
        start = lab["checkpoint"](bank)
        lab["advance_reserved"](bank, [47])
        assert lab["since"](bank, start) == flight
    start = lab["checkpoint"](bank)
    lab["advance_reserved"](bank, [47], limit=0)
    idx = next(i for i, (ticket, _, _) in enumerate(legs) if ticket == (26, 2, 657))
    stop = next(i for i, (ticket, _, _) in enumerate(legs) if ticket == (13, 0, 660))
    lab["pay"](bank, array("i", path[:idx]))
    assert int(bank.credit[CALLER]) == 1966 and int(bank.credit[TARGET]) == 1973
    prefix = {str(u): bank.words(u).tobytes().hex() for u in (CALLER, TARGET)}
    cuts = lab["checkpoint"](bank)
    arms = {}
    # Hold the remaining stations during the request and one three-door turn.
    # All copies offer the same three service opportunities at the responder.
    for source, assist in product(("question", "held", "local"), range(4)):
        funds = {TARGET: assist + int(source == "local")}
        trial = lab["reserve"](bank, funds)
        lab["advance_reserved"](trial, funds, limit=0)
        if source == "question":
            lab["pay"](trial, array("i", [CALLER]))
        for _ in range(3):
            code = mounted(trial, TARGET)
            if code not in (0, 8):
                raise RuntimeError(f"Unexpected response {code}")
        evidence = lab["since"](trial, cuts)
        # An independent late closing receipt lets 26 record a missing reply.
        closer = next(
            u for u in trial.a.near[CALLER] if u not in (TARGET, trial.a.sink)
        )
        marked = lab["reserve"](trial, {int(closer): 3})
        lab["advance_reserved"](marked, {int(closer): 3}, limit=0)
        cut = lab["checkpoint"](marked)
        lab["pay"](marked, array("i", [int(closer)] * 3))
        arms[f"{source}/{assist}"] = {
            "run": evidence,
            "close": lab["since"](marked, cut),
            "pilot": int(closer),
        }
    lab["pay"](bank, array("i", path[idx : stop + 1]))
    regular = lab["since"](bank, cuts)
    lab["pay"](bank, array("i", path[stop + 1 : -1]))
    assert lab["since"](bank, start) == flights[35]
    return dict(prefix=prefix, ordinary=regular, arms=arms)


def check():
    sites, flights, _, legs, _ = BRIDGE["source"]()
    data = json.loads(gzip.decompress(ARTIFACT.read_bytes()))
    assert next((s, r) for t, s, r in legs if t == (26, 2, 657)) == (
        (26, 3935, 1966),
        (13, 3950, 1974),
    )
    answer = next((s, r) for t, s, r in legs if t == (13, 0, 660))
    assert answer[0][0::2] == (13, 1976) and answer[1][0::2] == (26, 1967)
    # Recover the ordinary window directly from the original grant-36 books.
    begin = next(i for i, leg in enumerate(legs) if leg[0] == (26, 2, 657))
    end = next(i for i, leg in enumerate(legs) if leg[0] == (13, 0, 660)) + 1

    def lengths(segment):
        return Counter(
            entry[0]
            for _, send, receive in segment
            for entry in (send, receive)
            if entry
        )

    offset, windows = lengths(legs[:begin]), lengths(legs[begin:end])
    ordinary = {
        str(u): flights[35][str(u)][2 * offset[u] : 2 * (offset[u] + count)]
        for u, count in windows.items()
    }
    assert ordinary == data["ordinary"]
    assert set(data["arms"]) == {
        f"{kind}/{n}" for kind in ("question", "held", "local") for n in range(4)
    }
    for site, credit, entries in ((26, 1966, 3934), (13, 1973, 3949)):
        s = bytes.fromhex(data["prefix"][str(site)])
        assert len(s) == entries and sum(w % 8 >= 3 for w in s) == credit
        previous = "".join(f.get(str(site), "") for f in flights[:35])
        assert s.hex().endswith(previous + flights[35][str(site)][: 2 * offset[site]])
    result = {}
    for key, case in data["arms"].items():
        kind, assist = key.split("/")
        traffic = BRIDGE["bilateral"](case["run"], sites)
        closing = BRIDGE["bilateral"](case["close"], sites)
        pilot = case["pilot"]
        assert len(bytes.fromhex(case["close"][str(CALLER)])) == 1
        assert (
            sum(n for (u, v, _), n in closing.items() if (u, v) == (pilot, CALLER)) == 1
        )
        replies = sum(
            n for (u, v, _), n in traffic.items() if (u, v) == (TARGET, CALLER)
        )
        assert sum(
            n for (u, v, _), n in traffic.items() if (u, v) == (CALLER, TARGET)
        ) == int(kind == "question")
        sends = sum(n for (u, _, _), n in traffic.items() if u == TARGET)
        assert sends == min(3, int(assist) + int(kind != "held"))
        assert replies == int(sends == 3)
        result[key] = replies
    paid = data["arms"]["question/2"]["run"]
    assert paid[str(CALLER)] == data["ordinary"][str(CALLER)]
    for tape, expect_receipts in ((paid, 1), (data["ordinary"], 3)):
        recorded = bytes.fromhex(tape[str(TARGET)])
        assert (
            recorded[-1] % 8 == 0
            and sum(w % 8 >= 3 for w in recorded) == expect_receipts
        )
        assert sum(w % 8 == 0 for w in recorded) == 1
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--acquire", action="store_true")
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__ or args.record and not args.acquire:
        cli.error("Use assertions. Recording requires acquisition.")
    if args.acquire:
        experiment = acquire()
        if args.record:
            with ARTIFACT.open("xb") as f:
                f.write(
                    gzip.compress(
                        json.dumps(
                            experiment, separators=(",", ":"), sort_keys=True
                        ).encode(),
                        mtime=0,
                    )
                )
        assert experiment == json.loads(gzip.decompress(ARTIFACT.read_bytes()))
    print("Prompt replies at the four auxiliary doses:", check())
