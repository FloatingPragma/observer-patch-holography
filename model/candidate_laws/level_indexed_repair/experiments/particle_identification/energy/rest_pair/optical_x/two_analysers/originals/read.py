"""Reconstruct retained originals from the ordered books at both ends of every payment."""

from collections import Counter, defaultdict, deque
from copy import deepcopy
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "read.py"))
peers = cache(OPT["GRID"]["peers"])
inbound = cache(OPT["GRID"]["inbound"])
X, L, W, JOB = 32676889, 32676876, 32674310, 32674305


@dataclass
class Home:
    mask: int = 0
    credit: int = 0
    debit: int = 0
    pages: dict = field(default_factory=dict)


def advance(homes, books):
    """Match contact ordinals; respect each local order and send before receipt."""
    ink, transfers = {}, {}
    after, need = defaultdict(list), Counter()
    for key, word in books.items():
        u = int(key)
        counts = Counter()
        for j, byte in enumerate(bytes.fromhex(word)):
            idx = u, j
            mark, slot = divmod(byte, 8)
            assert slot < 6
            ink[idx] = mark
            send = slot < 3
            edge = (u, peers(u)[slot]) if send else (inbound(u)[slot-3], u)
            counts[edge] += 1
            ends = transfers.setdefault((*edge, counts[edge]), {})
            assert send not in ends
            ends[send] = idx
            if j:
                after[u, j-1].append(idx)
                need[idx] += 1
    origin, packet = {}, {}
    for ends in transfers.values():
        s, r = ends[True], ends[False]
        assert ink[s] == ink[r]
        after[s].append(r)
        need[r] += 1
        origin[r] = s
    ready = deque(i for i in ink if not need[i])
    births = {}
    while ready:
        i = ready.popleft()
        u, _ = i
        home = homes[u]
        if i not in origin:
            assert home.mask == ink[i]
            packet[i] = home.pages.copy()
            home.debit += 1
        else:
            home.credit += 1
            joined = home.mask | ink[i]
            if joined != home.mask and joined.bit_count() == 2:
                assert joined not in home.pages
                home.pages[joined] = [u, home.credit]
                births[u, home.credit] = (origin[i][0], home.mask, ink[i], joined)
            home.mask = joined
            for k, page in packet[origin[i]].items():
                home.pages.setdefault(k, page)
        for child in after[i]:
            need[child] -= 1
            if need[child] == 0:
                ready.append(child)
    assert not any(need.values())
    return births


def crosscheck(homes, observed):
    for name, record in observed.items():
        h = homes[int(name)]
        assert (h.mask, h.credit, h.debit) == tuple(record[k] for k in ("mask", "credit", "debit"))
        assert h.pages == {int(k): v for k, v in record["pages"].items()}


def transcript(earlier):
    """Check both directions of the equivalence on every recorded winning job."""
    by_mask, by_book = defaultdict(set), defaultdict(set)
    for row in earlier.values():
        for trial in row["rows"].values():
            if "work" not in trial:
                continue
            first = bytes.fromhex(trial["books"][str(X)])
            assert len(first) == 1
            signed = json.dumps(trial["work"], sort_keys=True)
            by_mask[first[0] >> 3].add(signed)
            by_book[signed].add(first[0] >> 3)
    assert len(by_mask) == len(by_book) == 10
    assert all(len(x) == 1 for x in (*by_mask.values(), *by_book.values()))
    assert sum("work" in v for r in earlier.values() for v in r["rows"].values()) == 80


def verify():
    rows = OPT["load"](HERE / "books.json.gz")
    earlier = OPT["load"](HERE.parent / "books.json.gz")
    transcript(earlier)
    assert set(rows) == {f"{s}/{c}" for s in (-1, 1) for c in (1, 13, 14)}
    reports = {}
    for label, row in rows.items():
        _, source = map(int, label.split("/"))
        pair, writer = (3, 32677792) if source == 1 else (12, 1943)
        reference = earlier[label]
        expected_ink = {br[0]: source & (1 << j) for j, br in enumerate(reference["src"])}
        for j, branches in enumerate(reference["gates"]):
            for br, b in zip(branches, OPT["PALETTES"][j % 2], strict=True):
                expected_ink[br[0]] = b
        ink = {int(k): v for k, v in row["ink"].items()}
        assert {u: b for u, b in expected_ink.items() if b} == ink
        homes = defaultdict(Home, {u: Home(b) for u, b in ink.items()})
        births = advance(homes, row["head"])
        crosscheck(homes, row["caught"])
        assert homes[X].credit == 1 and homes[X].mask == 15 and not homes[X].debit
        assert homes[X].pages == {pair: [writer, 1]} and births[writer, 1][-1] == pair
        group = {date: value for date, value in births.items() if value[-1] == pair}
        first_join = {date: value for date, value in group.items() if value[2] != pair}
        assert len(group) == (7 if source == 1 else 2)
        assert first_join == ({(32677812, 2): (32677859, 2, 1, 3)} if source == 1
                              else {(1936, 2): (2033, 4, 8, 12)})
        assert homes[L] == Home()
        win = reference["rows"]["3/12"]
        assert homes[1940].mask == source
        assert all(row["head"][u].endswith(raw) for u, raw in win["books"].items())
        assert row["caught"][str(L)]["stock"] == 1 and row["before"][str(L)]["stock"] == 0
        crosscheck(homes, row["before"])
        print(label, "pair, writer, writer credit, incoming payer:",
              pair, writer, 1, births[writer, 1][0])
        for arm, experiment in row["arms"].items():
            view = deepcopy(homes)
            words = experiment["words"]
            if arm == "release":
                assert set(words) == {str(X), str(L)}
                assert bytes.fromhex(words[str(X)]) == bytes([120 + peers(X).index(L)])
                assert bytes.fromhex(words[str(L)]) == bytes([123 + inbound(L).index(X)])
            else:
                assert arm in ("local", "noTrigger") and not words
            advance(view, words)
            crosscheck(view, experiment["end"])
            assert view[L].credit == (arm == "release")
            assert view[L].pages == ({pair: [writer, 1]} if arm == "release" else {})
            assert experiment["end"][str(L)]["stock"] == (arm != "noTrigger")
            assert experiment["end"][str(X)]["stock"] == 1
        before = deepcopy(homes)
        for stage in win["work"]:
            advance(homes, stage)
        crosscheck(homes, row["paid"])
        for u in (L, W, JOB):
            assert not before[u].pages and homes[u].pages == {pair: [writer, 1]}
        # The ordinary job can already receive the original by another route.
        assert before[32676891].pages == {pair: [writer, 1]}
        reports[label] = (win["work"], row["caught"][str(X)], row["arms"],
                          row["paid"][str(W)], row["paid"][str(JOB)])
    for sense in (-1, 1):
        a, acd, bcd = (reports[f"{sense}/{s}"] for s in (1, 13, 14))
        assert a[0] == acd[0] and acd == bcd and a[1]["pages"] != acd[1]["pages"]
    replay = json.loads((HERE / "replay.json").read_text())
    assert replay["id"] == "original-after-optical-capture" and replay["rows"] == ["OW-03", "OW-30"]
    assert [[int(x["value"]) for x in f["values"]] for f in replay["frames"]] == [
        [80, 10, 10], [32677792, 1943, 1], [1, 1, 0]]
    print("The same X ink and work books give two distinct retained originals at L, W and W's payee.")
    print("On the single free payment, the original reaches the initially unused L only from X.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
