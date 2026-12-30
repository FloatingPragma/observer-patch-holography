"""Two ordinary donor jobs, each before or after the same two exposures."""

from collections import Counter
import gzip
import hashlib
import json
from math import log2
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MARKS = HERE.parent
PAGES = next(p for p in HERE.parents if p.name == "pages")
R = run_path(str(MARKS / "read.py"))
J = R["J"]
load = J["load"]
jobs = ("EE", "EL", "LE", "LL")


def capture(w):
    import numpy as np

    A = run_path(str(MARKS / "acquire.py"))
    from engine import FIELDS, Settlement

    rig = A["J"]["MOUNT"](int(w))
    loc, give, homes, mesh = (rig[k] for k in ("loc", "give", "homes", "mesh"))
    src, panel = rig["src"], rig["panel"]
    hubs, writers = src["hubs"], panel["writers"]
    prime = give(Settlement(mesh).advance(), hubs)
    continuation = None
    baseline = load(MARKS / "books.json.gz")[w]
    out = {k: v for k, v in baseline.items() if k != "cases"}
    z, roster = out["z"], out["roster"]
    assert writers == out["writers"] and hubs == out["hubs"]
    dates = load(J["PHASE"] / "dates.json.gz")[w]["tests"]
    guide = load(J["GUIDE"] / "books.json.gz")[w]["cases"]
    out["cases"] = {}

    def record(a, b):
        lo, hi = a.credit + a.debit, b.credit + b.debit
        return {
            str(homes[i]): b.words(i)[int(lo[i]) : int(hi[i])].tobytes().hex()
            for i in np.flatnonzero(lo != hi)
        }

    for key in J["KEYS"]:
        cases = out["cases"][key] = {}
        for mode in jobs:
            trial = cases[mode] = {}
            frames = trial["frames"] = []
            bank = prime

            def stage(sites):
                nonlocal bank
                prev = bank
                bank = give(prev, sites)
                assert bank.settled
                frames.append(record(prev, bank))

            stage([h for h, t in zip(hubs, mode) if t == "E"])
            for pair in key.split("/"):
                sites = [
                    h
                    for bit, u, g in zip(pair, hubs, src["groups"])
                    for h in ([u] * 3 if bit == "1" else g)
                ]
                assert len(sites) == 6
                stage(sites)
            stage([h for h, t in zip(hubs, mode) if t == "L"])
            stage([h for h in panel["callers"] for _ in range(4)])
            path = panel["path"]
            for i in range(len(baseline["cases"][key]["early"]["through"]) - 1):
                stage([h for h in (path[i], path[-1 - i]) for _ in range(4)])
            date = dates[key]["ordinary"]
            stage([h for h in date["funded"] for _ in range(16)])
            assert bank.credit[loc(z)] == 17
            # Diagnostic for ordinary service, kept out of the observers' readings.
            # Compare bytes, not hashes. Old tapes are retained but never consulted
            # by advance. The visit counter enters service only through its parity.
            assert bank.settled
            inputs = {
                name: (getattr(bank, name).shape, getattr(bank, name).tobytes())
                for name in FIELDS
                if name not in ("tape", "progress")
            }
            inputs["next"] = (int(bank.progress[0]) % 2, int(bank.progress[1]))
            if continuation is None:
                continuation = inputs
            assert inputs == continuation
            book = J["tapes"](frames)
            bits = [R["meter"](book[h], h, u, roster) for h, u in zip(writers, hubs)]
            rails = list(zip(writers, hubs, [7, 5]))
            trial["request"] = A["forward"](
                bank, rig, record, bits, rails, False, False
            )
            trial["survey"] = {}
            for tag, cfg in guide[key]["settings"].items():
                at = give(bank, cfg["early"])
                cols = trial["survey"][tag] = {}
                for h, target in cfg["book"]["columns"]["96"].items():
                    nxt = give(at, [int(h)] * 96)
                    words = record(at, nxt)
                    cols[h] = {j: words.get(j, "") for j in target}
                    assert give(nxt, cfg["late"]).settled
    return out


def entropy(items):
    return (
        -sum((n / len(items)) * log2(n / len(items)) for n in Counter(items).values())
        + 0.0
    )


def verify(w, r):
    baseline = load(MARKS / "books.json.gz")[w]
    guide = load(J["GUIDE"] / "books.json.gz")[w]["cases"]
    date = load(J["PHASE"] / "dates.json.gz")[w]["tests"]
    marks = load(PAGES / "books.json.gz")[w]["settings"]["both"]["marks"]
    roster, z = r["roster"], r["z"]
    assert {k: v for k, v in r.items() if k != "cases"} == {
        k: v for k, v in baseline.items() if k != "cases"
    }
    assert len(set(r["path"] + [r["ack"]])) == 10
    assert len(set(r["hubs"] + r["writers"])) == 4
    assert set(r["hubs"] + r["writers"]).isdisjoint(r["path"] + [r["ack"]])
    assert r["path"][3] == z and str(z).endswith("59364096")
    assert r["writers"][0] == 25 and str(r["writers"][1]).endswith("39576089")
    assert tuple(r["cases"]) == J["KEYS"]
    inventory = None
    fixed_survey = r["cases"][J["KEYS"][0]]["EE"]["survey"]
    for mode in jobs:
        books, answers, costs, credits = [], [], [], []
        ncols = 0
        for key in J["KEYS"]:
            row = r["cases"][key][mode]
            stages = row["frames"]
            book = J["tapes"](stages)
            J["paired"](book, roster)
            books.append(book)
            # Retrospective control. Compare the entire station-by-station
            # multiset of incoming and outgoing bytes before buying the answers.
            tally = {h: sorted(b) for h, b in book.items()}
            if inventory is None:
                inventory = tally
            assert tally == inventory
            assert (
                sum(op % 8 < 3 for b in book.values() for op in b)
                == {"3": 1359, "5": 1592}[w]
            )
            expected = date[key]["ordinary"]
            obs = J["CHANNEL"]["Reader"](marks, roster)
            for f in stages[:-1]:
                obs.follow(f)
            assert obs.credit[z] == 9 and len(expected["meters"]) == 6
            for i, (h, u, t) in enumerate(expected["meters"]):
                assert obs.snapshot(h)[1][i // 3] == [u, t] and t == 3
            assert stages[-1] == expected["words"]
            obs.follow(stages[-1])
            assert obs.credit[z] == 17
            if mode in ("EE", "LL"):
                control = baseline["cases"][key]["early" if mode == "EE" else "late"]
                assert book == J["tapes"](
                    [control[c] for c in ("psx" if mode == "EE" else "sxp")]
                    + control["through"]
                    + [control["report"]]
                )
            # Check which donor paid the corresponding writer during its
            # job. The meter below sees only the concatenated local journal.
            for i, (h, u) in enumerate(zip(r["writers"], r["hubs"])):
                job = J["tapes"]([stages[0 if mode[i] == "E" else 3]])
                J["paired"](job, roster)
                incoming = R["local"](job.get(h, b""), h, roster)
                assert incoming.count(("in", u)) == int(mode[i] == "E")
            bits = tuple(
                R["meter"](book[h], h, u, roster)
                for h, u in zip(r["writers"], r["hubs"])
            )
            assert bits == tuple(
                int(b) if t == "E" else 0 for t, b in zip(mode, key[:2], strict=True)
            )
            answers.append(bits)
            # Retrospective comparison to EE on the effective reported input.
            match = (
                "".join(map(str, bits)) + "/" + "".join(str(1 - bit) for bit in bits)
            )
            full = r["cases"][match]["EE"]
            compare = J["tapes"](full["frames"])
            assert row["request"] == full["request"]
            assert {h for h in book if book[h] != compare[h]} == {
                h for h, t in zip(r["hubs"], mode) if t == "L"
            }
            n = R["pickup"](row["request"]["first"], r, bits)
            inc, m = J["report"](r, row["request"]["pooled"], bits, roster)
            costs.append(n + m)
            credits.append(17 + len(inc))
            assert len(row["survey"]) == 3 and row["survey"] == fixed_survey
            for tag, col in row["survey"].items():
                assert (
                    len(col) == 5
                    and col == guide[key]["settings"][tag]["book"]["columns"]["96"]
                )
                ncols += len(col)
        # Compare the entire word at each writer, including earlier payments.
        for side, h in enumerate(r["writers"]):
            for i, a in enumerate(answers):
                for j, b in enumerate(answers):
                    assert (books[i][h] == books[j][h]) == (a[side] == b[side])
        if mode == "EE":
            # Squared deviation of the acknowledged credit from 21.
            assert [(c - 21) ** 2 for c in credits] == [1, 0, 0, 1]
        sites = set().union(*books)
        varied = {h for h in sites if len({b.get(h, b"") for b in books}) > 1}
        assert ncols == 60 and len(sites) == {"3": 101, "5": 130}[w]
        assert all(count == 20 + sum(bits) for count, bits in zip(credits, answers))
        assert costs == [{"3": 35, "5": 29}[w] + 15 * a + 21 * b for a, b in answers]
        assert varied == {h for h, t in zip(r["writers"], mode) if t == "E"}
        assert entropy(answers) == mode.count("E") and entropy(answers[::3]) == min(
            1, mode.count("E")
        )
        print(
            w,
            mode,
            ("".join("".join(map(str, b)) + " " for b in answers)),
            len(varied),
            "/",
            len(sites),
            entropy(answers),
            entropy(answers[::3]),
            credits,
            costs,
            ncols,
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Need assertions; optional --acquire")
    path = HERE / "jobs.json.gz"
    if sys.argv[1:]:
        data = {w: capture(w) for w in ("3", "5")}
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        assert gzip.decompress(path.read_bytes()) == raw
    print("Archive SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    print(
        "Width, schedule, reports, writers / active, bits (four, matching), final receipts, payments, survey columns"
    )
    data = load(path)
    for w in ("3", "5"):
        verify(w, data[w])
