"""Fund two local inquiries after the verified optical deposit at X."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CATCH = run_path(str(HERE.parent / "acquire.py"))
NATIVE = CATCH["NATIVE"]
X = CATCH["X"]
# (receiver, question junction, two independent leaves)
WINGS = (
    (32676876, 32670739, 32670748, 32670742),
    (32676866, 32676871, 32676868, 32676864),
)


def until(bank, arrived):
    view = NATIVE["View"](*(getattr(bank, k).ctypes.data for k in NATIVE["FIELDS"]))
    total = int(bank.stock.sum())
    for _ in range(8):
        if arrived():
            break
        if NATIVE["native"]().advance(
            ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, 1
        ):
            raise RuntimeError("Native service failed")
    assert arrived() and int(bank.stock.sum()) == total and bank.stock.min() >= 0


def grant(bank, indices):
    for i in indices:
        bank.stock[i] += 1
    bank.progress[1] = 0


def burst(parent, ids, names, mode):
    b = NATIVE["fork"](parent)
    x, sink = ids[X], b.a.sink
    cut = b.credit + b.debit
    assert b.stock[x] == 1 and b.hand[x] == 0
    for wing in WINGS:
        assert all(cut[ids[u]] == b.mask[ids[u]] == 0 for u in wing)
    if mode == "parked":
        b.stock[x] -= 1
        b.stock[sink] += 1
    retired = []
    if mode != "dark":
        grant(b, [x] * 3)
        until(b, lambda: b.debit[x] > parent.debit[x])
        for v in b.near[x, : int(b.debit[x] - parent.debit[x])]:
            assert (
                b.credit[v] == parent.credit[v] + 1
                and b.stock[v] == parent.stock[v] + 1
            )
            retired.append([names[int(v)], int(b.credit[v]), int(b.stock[v])])
            b.stock[v] -= 1
            b.stock[sink] += 1
    CATCH["service"](b, ids, [])
    return b, {"pages": CATCH["delta"](b, cut, names), "retired": retired}


def answers(parent, ids, names, questions):
    b = NATIVE["fork"](parent)
    cut = b.credit + b.debit
    active, donors = [], []
    for wing, pair in zip(WINGS, questions, strict=True):
        if pair is None:
            continue
        w, j, *leaves = (ids[u] for u in wing)
        # Enroll quiet apparatus only after the receivers get the burst.
        assert all(cut[i] == b.mask[i] == 0 for i in (j, *leaves))
        assert b.stock[w] == 1 and all(b.stock[i] == 1 for i in leaves)
        assert b.stock[j] == int(w == ids[WINGS[0][0]])
        b.stock[b.a.sink] += b.stock[j]
        b.stock[j] = 0
        b.hand[j] = list(b.near[j]).index(w)
        for leaf, ink in zip(leaves, CATCH["colours"](pair), strict=True):
            b.hand[leaf] = list(b.near[leaf]).index(j)
            b.mask[leaf] = ink
        active.append(w)
        donors.extend(leaves)
    grant(b, donors)
    until(b, lambda: all(b.debit[w] == parent.debit[w] + 1 for w in active))
    return CATCH["delta"](b, cut, names)


def campaign(width, sense, source):
    original, ids, names = CATCH["caught"](width, sense, source, 0, 0)
    work = CATCH["meter"](NATIVE["fork"](original), ids, names, (1, 1))
    assert (
        work == CATCH["reference_books"]()[f"{sense}/{source}"]["rows"]["0/0"]["work"]
    )
    modes = {}
    settings = CATCH["SETTINGS"]
    chart = {}
    for mode in ("caught", "parked", "dark"):
        b, pulse = burst(original, ids, names, mode)
        tests = (
            [(p, q) for p in settings for q in settings]
            if mode == "caught"
            else [(0, 0), (3, 5)]
        )
        if mode == "caught":
            tests.extend((p, None) for p in settings)
            tests.extend((None, q) for q in settings)
        rows = {f"{p}/{q}": answers(b, ids, names, (p, q)) for p, q in tests}
        modes[mode] = dict(burst=pulse, rows=rows)
        for page in (pulse["pages"], *rows.values()):
            for u in page:
                i = ids[int(u)]
                chart[u] = [
                    [names.get(int(v)) for v in arr[i]] for arr in (b.near, b.priority)
                ]
    return dict(work=work, chart=chart, modes=modes)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for sense in (-1, 1):
        for source in CATCH["BOARD"]["SOURCES"]:
            narrow = campaign(3, sense, source)
            row = campaign(4, sense, source)
            assert narrow["work"] == row["work"] and narrow["modes"] == row["modes"]
            row["narrow_chart"] = narrow["chart"]
            data[f"{sense}/{source}"] = row
            print(f"Matched widths, sense {sense}, source {source}", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
