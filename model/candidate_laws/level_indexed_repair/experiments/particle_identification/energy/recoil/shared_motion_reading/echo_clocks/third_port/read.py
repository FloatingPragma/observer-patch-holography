"""Date the registered bilateral echo on the independent third-door motor."""

import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOMETRY = run_path(str(HERE.parent / "read.py"))
TRAIN = GEOMETRY["TRAIN"]


def read_trial(arm, panel, key):
    apparatus = panel["trials"][arm]["continuation"]
    chart = panel["roster"]
    H, M = apparatus["h"], apparatus["m"]
    T = apparatus["t" if key.startswith("T") else "x"]
    row = apparatus["trials"][key]
    k = len(row["ledger"]) // 3
    clocks, counts = defaultdict(int), Counter()
    trimmed, marked, spans = [], [], []
    for cut in row["cuts"]:
        clean = {}
        replies = 0
        returned_after = None
        # Which first reply on T's local record follows its receipt from H?
        heard = False
        for raw in bytes.fromhex(cut["words"].get(str(T), "")):
            w = raw % 8
            if w == 3 + chart[str(T)]["incoming"].index(H):
                heard = True
            if w == chart[str(T)]["doors"].index(H):
                replies += 1
                if heard and returned_after is None:
                    returned_after = replies
        offset = None
        reply_tick = None
        got = 0
        for s, page in cut["words"].items():
            u = int(s)
            seq = bytearray()
            for raw in bytes.fromhex(page):
                w = raw % 8
                rec = w >= 3
                v = chart[s]["incoming" if rec else "doors"][w % 3]
                pair = (v, u) if rec else (u, v)
                is_clock = False
                if pair[0] == M:
                    counts[(pair, rec)] += 1
                    is_clock = counts[(pair, rec)] <= k
                if is_clock:
                    if u == H:
                        clocks["motor"] += 1
                else:
                    seq.append(raw)
                if u == H:
                    if not rec and v == T and offset is None:
                        offset = clocks["motor"]
                    if rec and v == T:
                        got += 1
                        if got == returned_after:
                            reply_tick = clocks["motor"]
            if seq:
                clean[s] = seq.hex()
        trimmed.append(clean)
        stream, span = TRAIN["read_round"](cut["words"], chart, clocks, (H, T))
        if cut["why"] == "reply":
            assert offset is not None and reply_tick is not None
            marked.append((offset, reply_tick))
            spans.append(span)
    # Source formation has no entries at M or any tap. Cross-check each
    # retired credit at the real local journal index against its bilateral issue.
    full = defaultdict(bytearray)
    for cut in row["cuts"]:
        for site, page in cut["words"].items():
            full[int(site)].extend(bytes.fromhex(page))
    assert not set(map(int, panel["trials"][arm]["formation"])).intersection(
        [M, *apparatus["taps"]]
    )
    for j, (u, credit, debit, stock, sink) in enumerate(row["ledger"]):
        assert u == apparatus["taps"][j % 3] and stock >= 1
        assert sink == (0 if key.endswith("/exposed") else j)
        before = full[u][: credit + debit]
        assert (
            sum(w % 8 >= 3 for w in before) == credit and len(before) == credit + debit
        )
        receipts = sum(w % 8 == 3 + chart[str(u)]["incoming"].index(M) for w in before)
        assert receipts == 1 + j // 3
    assert all(
        counts[((M, u), False)] == counts[((M, u), True)] >= k
        for u in apparatus["taps"]
    )
    return trimmed, marked, spans


def main():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = TRAIN["load"](GEOMETRY["GRAVITY"] / "same_source/books.json.gz")
    assert set(d) == {"14", "18"} and d["14"] == d["18"]
    for width, panel in d.items():
        old = original[width]
        assert panel["sources"] == old["sources"]
        for arm, trial in panel["trials"].items():
            assert trial["formation"] == old["trials"][arm]["formation"]
            assert trial["opening_bids"] == old["trials"][arm]["opening_bids"]
            apparatus = trial["continuation"]
            trials = apparatus["trials"]
            bare6 = trials["T6/bare"]["cuts"]
            for cut, archived in zip(
                bare6,
                old["trials"][arm]["continuation"]["rounds"]["on_reply"],
                strict=True,
            ):
                assert (cut["words"], cut["bids"]) == (
                    archived["words"],
                    archived["bids"],
                )
            formed = arm == "C3"
            for key, run in trials.items():
                case, programme = key.split("/")
                trimmed, stamps, spans = read_trial(arm, panel, key)
                if programme == "clock":
                    assert (
                        trimmed == [{}]
                        and not stamps
                        and not spans
                        and len(run["ledger"]) == 33
                    )
                if programme == "bare":
                    assert not run["ledger"]
                if programme == "short":
                    assert len(run["ledger"]) == 9 and all(b <= 3 for a, b in stamps)
                if programme != "mixed":
                    continue
                bare, _, _ = read_trial(arm, panel, case + "/bare")
                assert trimmed[0] == {}
                if case in ("T5", "X5", "T6", "X6", "X8"):
                    assert [c["why"] for c in run["cuts"]] == [
                        "trigger",
                        "reply",
                        "reply",
                    ]
                    assert all(c["bids"] == trial["opening_bids"] for c in run["cuts"])
                    assert all(
                        not (set(map(int, c["words"])) & set(panel["sources"]))
                        for c in run["cuts"]
                    )
                    exact = case not in ({"T6"} if formed else {"X8"})
                    assert (bare[0] == trimmed[1]) == exact and bare[1] != trimmed[2]
                    ticks = (
                        2
                        if case.startswith("T")
                        else 1 if formed else (3 if case == "X5" else 2)
                    )
                    assert stamps[0] == (1, 1 + ticks)
                    if case in ("T5", "X5"):
                        print(
                            width,
                            arm,
                            case,
                            "first full echo recovered; motor dates",
                            stamps[0],
                        )
                    if case == "X8" and not formed or case == "T6" and formed:
                        # Name the lost ordinary leg. H also paid M twice on that
                        # exposure in both runs; comparing only the echo endpoints hides it.
                        m = apparatus["m"]
                        y = apparatus["taps"][0]
                        raw = bytes.fromhex(bare[0][str(m)])
                        assert [x % 8 for x in raw] == [3, 3, 0]
                        assert [x % 8 for x in bytes.fromhex(trimmed[1][str(m)])] == [
                            3,
                            3,
                        ]
                        assert str(y) in bare[0] and str(y) not in trimmed[1]
                if case in ("T3", "T4", "X3", "X4") and not formed:
                    assert not stamps
            if not formed:
                bare = read_trial(arm, panel, "X6/bare")[0]
                assert read_trial(arm, panel, "X6/exposed")[0][1] != bare[0]
    print(
        "Both widths, all original source cuts, identical pricing controls and clock-only turns verified."
    )


if __name__ == "__main__":
    assert __debug__
    main()
