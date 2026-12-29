"""Trace the source of one returned payment after two unrestricted releases."""

from collections import defaultdict
from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PROBE = HERE.parents[2] / "photon/charged_target/converted_pair/rest_probe"
ARCHIVE = HERE / "guide_work.json.gz"
READ = run_path(str(PROBE / "read.py"))
X, R, P, L, D, N = (READ[k] for k in ("X", "R", "P", "L", "D", "N"))
FACES = {"R": R, "D": D, "L": L}
PILOT = 32676864
CASES = {
    "optical": ("flight", X),
    "short": ("last", X),
    "dark": ("blank", X),
    "divert": ("flight", N),
}


def acquire(width):
    import numpy as np

    native = run_path(str(PROBE / "clock_hold.py"))
    base = native["BASE"]
    result = {}
    for sense, (source, (case, target)) in product((-1, 1), CASES.items()):
        reference = None
        for face, next_site in FACES.items():
            rest, ids = native["OPTICS"]["flight"](
                width,
                sense,
                case,
                target,
                assay=False,
                x_door=READ["peers"](X).index(next_site),
            )
            if reference is None:
                reference = rest
            else:
                for name in ("stock", "credit", "debit", "mask", "page"):
                    assert np.array_equal(getattr(reference, name), getattr(rest, name))
                for i in np.flatnonzero(rest.debit + rest.credit):
                    assert np.array_equal(reference.words(i), rest.words(i))
                assert np.flatnonzero(rest.hand != reference.hand).tolist() == [ids[X]]
            episodes = []
            bank = rest
            for payer in (R, X, X):
                end = base["finish"](bank, ids, [payer])
                route = native["path"](bank, end, ids, payer)
                assert int(end.stock[end.a.sink] - bank.stock[bank.a.sink]) == int(
                    base["LAB"]["SP"]["drain"](route[-1] // 2)
                )
                episodes.append(
                    {"path": route, "books": base["archive_delta"](bank, end, ids)}
                )
                bank = end
            # Mark P's closing receipt with an independently funded turn at its
            # pilot. No science station acts during this final readout.
            marked = base["grant"](bank, ids, [PILOT] * 4)
            for _ in range(3):
                assert base["LAB"]["paid"](marked, ids, PILOT) is not None
            marker = base["archive_delta"](bank, marked, ids)
            result[f"{sense}/{source}/{face}"] = {
                "capturePayments": int(rest.debit.sum()),
                "opening": {
                    u: rest.words(ids[u]).tobytes().hex() for u in (X, R, P, L, D, N)
                },
                "episodes": episodes,
                "closingBooks": marker,
            }
    return result


def joined(episodes):
    words = defaultdict(bytes)
    for episode in episodes:
        for u, record in episode["books"].items():
            words[int(u)] += bytes.fromhex(record)
    return dict(words)


def check(rows):
    optical = READ["load"](PROBE.parent / "paired_star.json.gz")["trials"]
    catches = READ["load"](PROBE.parent / "opened_x.json.gz")["flights"]
    assert len(rows) == len(CASES) * len(FACES) * 2
    for sense, (source, (case, target)) in product((-1, 1), CASES.items()):
        original, counts, _ = READ["catch_books"](sense, case, target, optical, catches)
        for face in FACES:
            row = rows[f"{sense}/{source}/{face}"]
            assert row["capturePayments"] == counts[0]
            assert all(row["opening"][str(READ[k])] == v for k, v in original.items())
            for payer, episode in zip((R, X, X), row["episodes"], strict=True):
                path = episode["path"]
                assert path[0] == payer
                expected = defaultdict(bytearray)
                for a, b in zip(path, path[1:]):
                    expected[a].append(READ["peers"](a).index(b))
                    if b == 33358365:
                        assert b == path[-1] and (b // 2) % 257 == 139
                    else:
                        expected[b].append(3 + READ["inbound"](b).index(a))
                assert {str(u): v.hex() for u, v in expected.items()} == episode[
                    "books"
                ]
            marker = row["closingBooks"]
            assert bytes.fromhex(marker[str(P)]) == bytes(
                [3 + READ["inbound"](P).index(PILOT)]
            )
            assert len(bytes.fromhex(marker[str(PILOT)])) == 3
            assert {str(u) for u in (PILOT, *READ["peers"](PILOT))} == set(marker)

        a = rows[f"{sense}/{source}/R"]["episodes"]
        d = rows[f"{sense}/{source}/D"]["episodes"]
        left = rows[f"{sense}/{source}/L"]["episodes"]
        if source in ("dark", "divert"):
            assert all(s[0]["path"] == [R, X] for s in (a, d, left))
            assert a[1]["path"][:3] == [X, R, P]
            for face in FACES:
                vacant = rows[f"{sense}/{source}/{face}"]
                caught = rows[f"{sense}/optical/{face}"]
                for u in (R, P):
                    assert (
                        joined(vacant["episodes"])[u] == joined(caught["episodes"])[u]
                    )
                    assert vacant["closingBooks"].get(str(u)) == caught[
                        "closingBooks"
                    ].get(str(u))
            continue
        assert a[0]["path"][:4] == [R, X, R, P]
        assert d[0]["path"][:3] == [R, X, D] and R not in d[0]["path"][1:]
        assert d[1]["path"][:3] == [X, R, P]
        assert a[0]["path"][1:] == d[1]["path"] and a[1]["path"] == d[0]["path"][1:]
        assert set(a[1]["path"]) & set(d[1]["path"]) == {X}
        assert left[0]["path"][:3] == [R, X, L]
        assert left[0]["path"][
            left[0]["path"].index(P) - 2 : left[0]["path"].index(P)
        ] == [32670725, R]
        assert (
            joined(left[:1])[P] == joined(a[:1])[P]
            and joined(left[:1])[R] != joined(a[:1])[R]
        )
        before, after = joined(a[:2]), joined(d[:2])
        assert {
            u for u in set(before) | set(after) if before.get(u) != after.get(u)
        } == {X}
        assert before[R].hex() == "00050104020300" and before[P].hex() == "0400"
        assert before[D].hex() == "0300"
        assert (before[X].hex(), after[X].hex()) == ("0302030001", "0301020300")
        assert P in joined(a[:1]) and P not in joined(d[:1])
        assert a[2]["path"][:3] == [X, R, P] and d[2]["path"][:2] == [X, D]
        assert P not in d[2]["path"]
        for direction, episodes, closing_credit in (("R", a, 3), ("D", d, 2)):
            tape = joined(episodes)[P] + bytes.fromhex(
                rows[f"{sense}/{source}/{direction}"]["closingBooks"][str(P)]
            )
            assert sum(byte >= 3 for byte in tape) == closing_credit
    print(
        "24 native schedules. With both grants every exterior paid book ties on the crossed optical trials."
    )
    print(
        "With the second grant withheld, P receives on the R-facing capture only of that pair."
    )
    print("With a third common grant at X, P's pilot closes on credit 3 or 2.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --native to reacquire, or --record to create a missing archive."
        )
    if sys.argv[1:]:
        small = acquire(3)
        assert small == acquire(4)
        raw = json.dumps(small, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"] and not ARCHIVE.exists():
            with ARCHIVE.open("xb") as output:
                output.write(compress(raw, mtime=0))
        assert raw == decompress(ARCHIVE.read_bytes())
    check(json.loads(decompress(ARCHIVE.read_bytes())))
