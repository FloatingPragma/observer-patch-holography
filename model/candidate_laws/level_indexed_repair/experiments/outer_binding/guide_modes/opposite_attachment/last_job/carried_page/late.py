"""Replace the only surplus immediately after 484's genuine receipt from 417."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent


def capture(dose, third, api):
    G, PAY = api["G"], api["PAY"]
    source = api["load"](dose, third, True)
    bank = G["reserve"](source, {484: 2})
    cut = bank.credit + bank.debit
    old = int(bank.credit[484])
    for _ in range(190):
        G["advance_reserved"](bank, limit=1)
        if bank.credit[484] > old:
            break
    assert bank.credit[484] == old + 1 and bank.stock[484] == 2
    last = int(bank.words(484)[-1]) & 7
    assert last >= 3 and bank.a.priority[484, last - 3] == 417
    assert all(bank.credit[u] == 0 for u in (547, 474, 409))
    before = bank.credit + bank.debit
    prefix = PAY["words"](bank, cut)
    # This laboratory collection preserves 484's whole local archive and hand.
    bank.stock[484] -= 1
    bank.stock[bank.a.sink] += 1
    stopped = G["reserve"](bank, {})
    G["advance_reserved"](stopped)
    assert not PAY["words"](stopped, before)
    G["advance_reserved"](bank, [484])
    return dict(
        prefix=prefix,
        stopped=api["readers"](stopped),
        replacement=PAY["words"](bank, before),
        final=api["readers"](bank),
        funding=[484, int(before[484]), 1],
    )


def compare(archive):
    ordinary = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))[
        "cases"
    ]
    expected = {"417": [354, 1], "484": [417, 5], "1196": None, "2": [484, 2]}
    assert set(archive) == {"354", "358"}
    for dose, arms in archive.items():
        assert set(arms) == set(expected)
        for third, row in arms.items():
            science = ordinary[dose][third]["science"]
            prefix, suffix = row["prefix"], row["replacement"]
            assert row["funding"] == [
                484,
                len(
                    bytes.fromhex(
                        ordinary[dose][third]["preparation"]["484"] + prefix["484"]
                    )
                ),
                1,
            ]
            assert set(suffix) == {"484", "547", "474", "409"}
            assert (
                len(bytes.fromhex(suffix["484"]))
                == len(bytes.fromhex(suffix["409"]))
                == 1
            )
            assert {
                u: prefix.get(u, "") + suffix.get(u, "")
                for u in set(prefix) | set(suffix)
            } == science["books"]
            assert row["final"] == science["readers"]
            assert row["stopped"]["484"]["pages"][0] == expected[third]
            assert all(row["stopped"][str(u)]["credit"] == 0 for u in (547, 474, 409))


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"], ["--read"])
    path = HERE / "replacement.json.gz"
    if sys.argv[1:] != ["--read"]:
        api = run_path(str(HERE / "acquire.py"))
        runs = {n: {c: capture(n, c, api) for c in api["THIRD"]} for n in api["DOSES"]}
        raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    compare(json.loads(gzip.decompress(path.read_bytes())))
    print(
        "Every later receipt and original survives replacement after the message reaches 484."
    )
