"""Capture the signed books and every live intake-end sample at observer 28."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "switch/acquire.py"))
LAB = A["LAB"]
V = 28
PLAN = "e24e87bea3bd6faea623f24c558ae9f96608861f13942e9275827f3664318535"


def trial(parent, prep, order, n, watch):
    blocks = [[v] for v in prep]
    if order:
        blocks.extend([[34, 35, 36, 37], [order[0]], [order[1]]])
    batch = [0, 1] * n
    bank = LAB["reserve"](parent, sum(blocks, []) + batch + [26])

    def settle(grants, pause=False):
        before = A["cut"](bank)
        base = int(bank.credit[V])
        live = []
        if pause:
            LAB["advance_reserved"](bank, grants, limit=0)
            prev = 0
            while not bank.settled:
                LAB["advance_reserved"](bank, limit=1)
                pos = int(bank.credit[V]) - base
                if pos != prev:
                    live.append([pos, bank.known[V].tolist()])
                    prev = pos
        else:
            LAB["advance_reserved"](bank, grants, reverse=not watch)
        assert bank.settled and bank.stock[:38].tolist() == [1] * 38
        return A["read"](bank, before), live

    prefix = [settle(b)[0] for b in blocks]
    start = [int(bank.credit[V]), bank.known[V].tolist(), int(bank.progress[0] % 2)]
    release, samples = settle(batch, watch)
    end = bank.known[V].tolist()
    probe = settle([26])[0]
    assert not bank.remaining
    assert (
        int(bank.stock[bank.a.sink] - parent.stock[bank.a.sink])
        == len(sum(blocks, [])) + 2 * n + 1
    )
    return [prefix, start, release, end, probe], samples


def capture(extra=False):
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    if extra:
        assert (
            sha256((HERE / "SECOND_PLAN.md").read_bytes()).hexdigest()
            == "6368aa71aff723e6fdf66e41917bbfcf3e526274b3cb00ea88dddb4a74ad06a1"
        )
    menu = run_path(str(HERE / "read.py"))["extra" if extra else "menu"]
    data = []
    for flip in (False, True):
        cold = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        assert cold.a.bea == 11 and int(cold.credit[V]) == 76
        rows = []
        for p, order, n in menu():
            pages, samples = trial(cold, p, order, n, True)
            assert trial(cold, p, order, n, False) == (pages, [])
            rows.append([p, order, n, pages, samples])
        data.append([flip, A["read"](cold, [0] * 38), rows])
    return json.dumps(data, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive only.")
    for extra, name in enumerate(("marks", "extra")):
        raw = capture(extra)
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert raw == decompress(path.read_bytes())
        print(
            "Reproduced all native pages, clocks and traversals.",
            sha256(raw).hexdigest(),
        )
