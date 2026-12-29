from hashlib import sha256
import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
bench = here.parent.parent
base = run_path(str(bench / "resident_control/acquire.py"))
lab = base["lab"]
j, a, b, c, d, f, z = [base[k] for k in "jabcdfz"]
settle = base["settle"]
cold_open = base["cold_open"]
fields = "near priority stock hand mask sent credit debit page offer ack known direct first".split()


def digest(x):
    return sha256(
        json.dumps(x, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def reading(bank, ids):
    pages = base["snap"](bank, ids)
    return {k: pages[k] for k in ("books", "reports", "fullBookSHA256")}


def dated(bank, ids, u):
    return int(bank.credit[ids[u]]), int(bank.debit[ids[u]])


def added(before, after, ids):
    delta = after.credit + after.debit - before.credit - before.debit
    assert int(delta.sum()) == sum(int(delta[k]) for k in ids.values())
    packed = {}
    for u, k in ids.items():
        if delta[k]:
            length = int(before.credit[k] + before.debit[k])
            packed[str(u)] = after.words(k)[length:].tobytes().hex()
    return packed


def run(width, sense, code):
    cold, ids = cold_open(width, sense, (code, 3 - code), b)
    endpoint = None
    rows = {}
    for occupied in (False, True):
        start = settle(cold, ids, [1940] + ([f] if occupied else []))
        schedules = [(0, False), (1, False)]
        if not occupied:
            schedules.append((1, True))
        for bid, together in schedules:
            top = start if together else settle(start, ids, [f] * bid)
            echo = settle(top, ids, [f, j] if together else [j])
            end = settle(echo, ids, [c])
            result = added(echo, end, ids)
            hit = False
            if str(c) in result and str(z) in result:
                issue, receipt = [bytes.fromhex(result[str(u)])[0] & 7 for u in (c, z)]
                hit = (
                    issue < 3
                    and 3 <= receipt < 6
                    and end.near[ids[c], issue] == ids[z]
                    and end.priority[ids[z], receipt - 3] == ids[c]
                )
            hit = bool(hit)
            if not (occupied and bid):
                assert hit == bool(occupied or bid)
            loss = int(end.stock[end.a.sink] - start.stock[start.a.sink])
            costs = bid + 2
            assert int(end.stock[:-1].sum() - start.stock[:-1].sum()) == costs - loss
            key = f"{int(occupied)}/{bid}" + ("/joint" if together else "")
            rows[key] = dict(
                cost=costs,
                hit=hit,
                loss=loss,
                source=reading(start, ids),
                bid=added(start, top, ids),
                probe=added(top, echo, ids),
                job=result,
                J=dated(end, ids, j),
                B=dated(end, ids, b),
                C=dated(end, ids, c),
                Z=dated(end, ids, z),
                full=digest(lab["book"](end)),
            )
            if hit and bid == 1 - int(occupied):
                assert loss == 0
                if endpoint is None:
                    endpoint = end
                else:
                    assert all(
                        (getattr(endpoint, k) == getattr(end, k)).all() for k in fields
                    )
                    assert (
                        end.settled
                        and endpoint.settled
                        and end.progress[0] % 2 == endpoint.progress[0] % 2
                    )
                    assert lab["book"](endpoint) == lab["book"](end)
                    assert endpoint.funding_log == end.funding_log
                    for index, h in enumerate((0, end.a.bea)):
                        n = int(end.credit[h])
                        assert (end.front[index, :n] == endpoint.front[index, :n]).all()
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for width in (3, 4):
        for sense in (-1, 1):
            for code in (1, 2):
                data[f"{width}/{sense}/{code}"] = run(width, sense, code)
                print(width, sense, code, "verified", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = here / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
