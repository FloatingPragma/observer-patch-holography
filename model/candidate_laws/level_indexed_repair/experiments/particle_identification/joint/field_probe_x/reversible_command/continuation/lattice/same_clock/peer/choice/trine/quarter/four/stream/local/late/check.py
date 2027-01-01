"""Make a silent choice after the earlier payments, then ask twice on copies."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "questions.py"))
P, AUDIT = T["P"], T["AUDIT"]
WARM = {"B": 4, "C": 10, "A": 14}
SPLITS = {
    "B": ((2, 1, 6), (1, 2, 1)),
    "C": ((2, 1, 6), (1, 2, 1)),
    "A": ((7, 1, 19), (5, 3, 11)),
}
SITES = (8, 10)
PATH = HERE / "late.json.gz"


def acquire():
    ops = run_path(str(HERE.parent / "acquire.py"))
    reserve, advance = ops["reserve"], ops["advance_reserved"]

    def prepare(rev, k, reverse):
        ids, a = ops["setup"](202, rev, 1478)
        assert a.bea == 5 and not any(a.mask)
        parent, dates = ops["release"](a, ids, ops["PULSES"][k], reverse)

        def pos(bank):
            return (bank.credit[ids] + bank.debit[ids]).tolist()

        def entries(bank, at):
            return [
                bank.words(u)[n:].tobytes().hex() for u, n in zip(ids, at, strict=True)
            ]

        def give(bank, u, n):
            clone = reserve(bank, {u: n})
            advance(clone, {u: n}, reverse=reverse)
            assert clone.settled
            return clone

        def record(bank):
            # These data determine the whole signed journal at 0 given
            # the same opening, wiring, blank labels and funding schedule.
            assert not bank.mask[0] and not any(bank.page[0]) and not any(bank.ack)
            return dict(
                entries=int(bank.credit[0] + bank.debit[0]),
                receipts=int(bank.credit[0]),
                word=sha256(bank.words(0).tobytes()).hexdigest(),
                marks=sha256(
                    bank.front[0, : bank.credit[0]].astype("<i8").tobytes()
                ).hexdigest(),
                first=bank.first.tolist(),
                direct=bank.direct.tolist(),
                known=bank.known[0].tolist(),
                grants=[
                    [n, list(v)] for (u, n), v in bank.funding_log.items() if u == 0
                ],
            )

        warm = give(parent, 0, WARM[k])
        before = record(warm)
        choices = []
        for u in SITES:
            base = give(warm, u, 1)
            assert record(base) == before
            trials = []
            for a1, b1, cut in SPLITS[k]:
                bank = reserve(base, {0: a1 + b1})
                advance(bank, {0: a1}, limit=0)
                while pos(bank)[0] - before["entries"] < cut:
                    bank.advance(limit=1, reverse=reverse)
                    assert not bank.settled or pos(bank)[0] - before["entries"] >= cut
                assert pos(bank)[0] - before["entries"] == cut
                advance(bank, {0: b1}, reverse=reverse)
                assert bank.settled
                trials.append(
                    dict(
                        words=entries(bank, pos(base)),
                        report=record(bank),
                        marks=bank.front[
                            0, before["receipts"] : bank.credit[0]
                        ].tolist(),
                    )
                )
            choices.append(dict(site=u, words=entries(base, pos(warm)), trials=trials))
        return dict(
            key=k,
            reverse=rev,
            ids=ids,
            sink=a.sink,
            near=a.near[ids].tolist(),
            order=a.priority[ids].tolist(),
            first=a.hand[ids].tolist(),
            words=[parent.words(u).tobytes().hex() for u in ids],
            at=dates,
            warm=entries(warm, pos(parent)),
            before=before,
            choices=choices,
        )

    rows = []
    for k in WARM:
        for rev in (False, True):
            row = prepare(rev, k, False)
            assert row == prepare(rev, k, True)
            print(k, rev, row["before"]["entries"], flush=True)
            for choice in row["choices"]:
                print(
                    choice["site"],
                    [(t["words"][0], t["marks"]) for t in choice["trials"]],
                    flush=True,
                )
            print(
                "reference reports equal",
                row["choices"][0]["trials"][0]["report"]
                == row["choices"][1]["trials"][0]["report"],
                flush=True,
            )
            rows.append(row)
    return rows


def check():
    raw = decompress(PATH.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "07a5fc6f9485fe8a7658000d4e0df3296810c8b6ea74d7592d074b73ad163ce7"
    )
    rows = json.loads(raw)
    old = T["Q"]["read"]("challenge.json.gz")
    results = {}
    for (k, rev), row in zip(
        ((k, r) for k in WARM for r in (False, True)), rows, strict=True
    ):
        assert k == row["key"] and rev == row["reverse"]
        assert all(row[q] == old[q] for q in ("ids", "first", "near", "sink"))
        assert row["order"][0] == old["order"][0][:: -1 if rev else 1]
        assert row["near"][0] == [3, 5, 7] and row["near"][1] == [8, 10, 0]
        if not rev:
            assert row["words"] == old["trials"][k]["words"]

        def audit(start, words, opening, local=()):
            return AUDIT["ledger"](
                row, start, list(map(bytes.fromhex, words)), opening, {}, {}, local
            )[0]

        h, _ = AUDIT["ledger"](
            row,
            row["first"],
            list(map(bytes.fromhex, row["words"])),
            {21: 80000},
            Counter(P["OFFERS"][k]),
            row["at"],
        )
        ready = audit(h, row["warm"], {0: WARM[k]})
        before = row["before"]
        prefix = bytes.fromhex(row["words"][0] + row["warm"][0])
        assert sha256(prefix).hexdigest() == before["word"]
        assert len(prefix) == before["entries"] == dict(A=87738, B=87718, C=87730)[k]
        refs = []
        for u, c in zip(SITES, row["choices"], strict=True):
            assert c["site"] == u and c["words"][0] == c["words"][11] == ""
            start = audit(ready, c["words"], {row["ids"].index(u): 1})
            reference, contrast = c["trials"]
            refs.append(reference["report"])
            # At fixed site all the other workers keep their signed payment
            # sequence across the choice of question. This excludes metadata.
            assert reference["words"][1:] == contrast["words"][1:]
            assert reference["words"][0] != contrast["words"][0] or k == "A"
            for i, ((a, b, cut), trial) in enumerate(
                zip(SPLITS[k], c["trials"], strict=True)
            ):
                end = audit(start, trial["words"], {0: a}, [(cut, b)])
                assert end == P["drain"](P["chart"](row)[0], start, {0: a + b})[1]
                w = bytes.fromhex(trial["words"][0])
                assert trial["report"]["word"] == sha256(prefix + w).hexdigest()
                assert trial["report"]["grants"] == before["grants"] + [
                    [len(prefix), [a]],
                    [len(prefix) + cut, [b]],
                ]
                assert trial["report"]["entries"] == len(prefix) + len(w)
                assert trial["report"]["receipts"] == before["receipts"] + len(
                    trial["marks"]
                )
                totals = [w.count(v) for v in range(6)]
                if k == "A":
                    assert totals == [5, 4, 5, 2, 2, 2]
                    if i:
                        assert w[15] == 1 if u == 8 else w[15] >= 3
                else:
                    assert totals == [2, 1, 2] + [int(v != 7) for v in row["order"][0]]
                    # 3 can return straight to 0 or first visit 10.
                    detour = (k == "B") == (u == 8)
                    branch = bytes.fromhex(trial["words"][1])
                    assert branch[1] == (1 if detour else 2)
                    if detour:
                        assert row["order"][1][branch[2] - 3] == 10 and branch[3] == 2
                    if i:
                        assert w[4] == 2 if detour else w[4] >= 3
                        assert w[5] >= 3 if detour else w[5] == 2
                results[k, rev, u, i] = w
        assert refs[0] == refs[1]
        assert results[k, rev, 8, 0] == results[k, rev, 10, 0]
        assert results[k, rev, 8, 1] != results[k, rev, 10, 1]
        print(
            k,
            rev,
            len(prefix),
            "identical reference",
            *["".join(map(str, results[k, rev, u, 1])) for u in SITES],
        )
    for rev in (False, True):
        for u in SITES:
            for i in (0, 1):
                assert results["B", rev, u, i] == results["C", rev, 18 - u, i]
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. --native replays and --record creates once."
        )
    if sys.argv[1:]:
        data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"]:
            with PATH.open("xb") as f:
                f.write(compress(data, mtime=0))
        assert data == decompress(PATH.read_bytes())
    check()
