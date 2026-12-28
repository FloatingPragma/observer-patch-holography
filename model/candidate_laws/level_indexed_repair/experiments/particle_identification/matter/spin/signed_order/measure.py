"""Reproduce the signed encounter, then compare two independently paid witnesses."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[2] / "joint/rest_transfer/order_page"
source = runpy.run_path(str(OLD / "acquire.py"))
prior, physical, chart = (source[k] for k in ("prior", "physical", "chart"))
helpers = prior["prior"]


def trial(mesh, ids, group, rest, order, setting, roster, old):
    s, u, t, b, w, z, _, r, y, end = group
    (x,) = set(chart(u)) - {s, t}
    names = {index: site for site, index in ids.items()}
    stock, hands, masks = (np.zeros_like(a) for a in (mesh.stock, mesh.hand, mesh.mask))
    stock[[ids[v] for v in (u, b, w, z, group[6], r, y)]] = 1
    stock[ids[s]] = rest
    for v, target in (
        (s, u),
        (u, s),
        (t, b),
        (b, t),
        (w, b),
        (z, group[6]),
        (group[6], r),
        (r, y),
        (y, b),
        (x, u),
        (end, w),
    ):
        hands[ids[v]] = (chart(v).index(target) + int(v == s) - int(v == x)) % 3
    for v, bits in (
        (u, 1),
        (s, 2),
        (x, 4),
        (t, 8),
        (b, 8),
        (w, 2),
        (y, 4),
        (end, int(setting in ("3", "both"))),
        (r, int(setting in ("5", "both"))),
    ):
        masks[ids[v]] = bits
    bank = physical.Settlement(
        replace(mesh, stock=stock, hand=hands, mask=masks)
    ).advance()
    grants = [ids[s]] * 3 + [ids[x]] * 3
    bank = physical.reserve(bank, grants)
    physical.advance_reserved(bank, grants, limit=0)

    def entries(before):
        out = {}
        for j in map(int, np.flatnonzero(before != bank.debit + bank.credit)):
            v = names[j]
            geometry = [
                list(chart(v)),
                [names[int(k)] for k in bank.priority[j] if k >= 0],
            ]
            assert roster.setdefault(str(v), geometry) == geometry
            out[str(v)] = bank.words(j)[int(before[j]) :].tobytes().hex()
        return out

    def pay(site):
        before = bank.credit + bank.debit
        status = source["payment"](bank, ids[site])
        assert status in (0, 8)
        return status, entries(before)

    def local(site):
        j = ids[site]
        assert j not in (0, bank.a.bea)
        return dict(
            words=bank.words(j).tobytes().hex(),
            mask=int(bank.mask[j]),
            pages=source["cards"](bank, j, names),
            stock=int(bank.stock[j]),
            hand=int(bank.hand[j]),
            credit=int(bank.credit[j]),
            debit=int(bank.debit[j]),
            sent=bank.sent[j].tolist(),
            known=bank.known[j].tolist(),
        )

    prefix, status = [], []
    requests = {"SX": [s] * 3 + [x] * 2, "XS": [x] * 2 + [s] * 3}
    for v in requests[order]:
        result, frame = pay(v)
        status.append(result)
        if frame:
            prefix.append(frame)
    checked = False
    while True:
        if not checked and bank.credit[ids[u]] == 2:
            expected = old["stops"]["U"]
            assert len(prefix) == expected["frame"]
            assert source["prices"](bank, u, ids) == expected["prices"]
            assert local(u)["pages"] == expected["pages"]
            checked = True
        if bank.credit[ids[t]] == 1:
            break
        assert not bank.settled
        before = bank.credit + bank.debit
        bank.advance(limit=1)
        frame = entries(before)
        if frame:
            prefix.append(frame)
    expected = old["stops"]["T"]
    assert checked and status == old["statuses"]
    assert prefix == old["frames"][: expected["frame"]]
    assert (
        local(t)["pages"] == expected["pages"]
        and local(t)["words"] == expected["words"]
    )
    assert all(
        bank.credit[ids[v]] + bank.debit[ids[v]] == 0 for v in (end, r, w, y, b, z)
    )
    fresh = sum(([ids[v]] * 2 for v in (end, r, t)), [])
    bank = physical.reserve(bank, fresh)
    physical.advance_reserved(bank, fresh, limit=0)
    frames = []
    for v in (end, r, w, y, t, t):
        result, frame = pay(v)
        assert result == 0
        frames.append(frame)
    return dict(frames=frames, atB=local(b), atZ=local(z)), bank


def run(width):
    with gzip.open(OLD / "books.json.gz", "rt") as stream:
        old = json.load(stream)
    rosters = [{}, {}]
    cases = {}
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = helpers["assemble"](width, priority, False)
        for i, group in enumerate(old["guides"]):
            for rest in (0, 1):
                for setting in ("none", "3", "5", "both"):
                    banks = []
                    for order in ("SX", "XS"):
                        ref = old["cases"][f"{i}/{priority}/{rest}/both/{order}/live"]
                        row, bank = trial(
                            mesh, ids, group, rest, order, setting, roster, ref
                        )
                        cases[f"{i}/{priority}/{rest}/{order}/{setting}"] = row
                        banks.append(bank)
                    if rest:
                        a, b = banks
                        for field in source["FIELDS"]:
                            if field not in ("page", "tape"):
                                assert np.array_equal(
                                    getattr(a, field), getattr(b, field)
                                ), field
                        assert source["PAIRS"][:2] == (3, 5)
                        assert np.array_equal(a.page[:, 2:], b.page[:, 2:])
                        j = ids[group[1]]
                        assert np.array_equal(
                            a.tape[: a.start[j]], b.tape[: b.start[j]]
                        )
                        assert np.array_equal(
                            a.tape[a.start[j + 1] :], b.tape[b.start[j + 1] :]
                        )
                        assert not np.array_equal(a.words(j), b.words(j))
    return dict(guides=old["guides"], rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Use --record to create a missing archive, or no option to replay."
        )
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(f"{len(data['cases'])} signed-source continuations match on both collars.")
