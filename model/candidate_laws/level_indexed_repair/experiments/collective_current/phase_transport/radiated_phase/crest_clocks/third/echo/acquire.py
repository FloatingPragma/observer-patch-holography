"""Use complete paid turns to transmit and acknowledge two crest identities."""

from collections import defaultdict
from hashlib import sha256
from importlib import import_module
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "acquire.py"))
LAB, RIG = THREE["LAB"], THREE["RIG"]
PAY = LAB["BASE"]["PAY"]
# Loading the train apparatus above makes its native continuation module available.
continuation = import_module("continuation")

F, R, F_CLOCK, R_CLOCK, SEND_END, REPLY_END = 62737, 62742, 63112, 62739, 62741, 62832
CODE = {2: 3, 3: 6}


def enrolled(reverse, arm):
    b, coord, _ = LAB["WIDE"](44, reverse)
    paths = THREE["paths"](4)
    for ph in THREE["ARMS"][arm]:
        for u, v in zip(paths[ph], paths[ph][1:]):
            t = PAY(b, coord[u])
            assert t is not None
    return b


def run(base, plain, reverse, wait, enabled, at_reply=None):
    ix = {int(h): i for i, h in enumerate(base.a.names)}

    def idx(u):
        return 2 * ix[u // 2] + u % 2

    def name(i):
        return 2 * int(base.a.names[i // 2]) + int(i) % 2

    b = continuation.reserve(
        base, {idx(F): 28, idx(R): 27, idx(SEND_END): 6, idx(REPLY_END): 6}
    )
    tax = defaultdict(list)
    chart = {}
    extra = []

    def register(u):
        if u not in chart:
            i = idx(u)
            chart[u] = [
                [name(j) for j in b.near[i]],
                [name(j) for j in b.priority[i] if j >= 0],
            ]
            assert all(j != b.a.sink for j in b.near[i])

    for u in (F, R, SEND_END, REPLY_END, F_CLOCK, R_CLOCK):
        register(u)

    def turns(u, number):
        i = idx(u)
        continuation.advance_reserved(b, {i: 3 * number}, limit=0)
        paid = []
        for _ in range(3 * number):
            t = PAY(b, i)
            assert t is not None
            sender, v = map(int, t[:2])
            register(v)
            j = idx(v)
            assert sender == u and b.stock[j] >= 1
            b.stock[j] -= 1
            b.stock[b.a.sink] += 1
            positions = [int(b.credit[k] + b.debit[k]) - 1 for k in (i, j)]
            tax[i].append(positions[0])
            tax[j].append(positions[1])
            paid.append([*t, *positions])
        return paid

    def message(u, v, delimiter, count, role):
        tickets = turns(u, count) + turns(delimiter, 1)
        raw = b.words(idx(v))
        incoming = chart[v][1]
        last = 3 + incoming.index(delimiter)
        repeated = 3 + incoming.index(u)
        assert raw[-1] == last
        size = 0
        for w in reversed(raw[:-1]):
            if w != repeated:
                break
            size += 1
        assert count <= size <= count + 1
        decoded = 2 if 3 <= size <= 4 else 3 if 6 <= size <= 7 else None
        assert CODE[decoded] == count
        extra.append(dict(role=role, decoded=decoded, length=size, tickets=tickets))
        return decoded

    far, mirror = idx(F), idx(R)
    fcode = 3 + chart[F][1].index(F_CLOCK)
    rcode = 3 + chart[R][1].index(R_CLOCK)
    group = []
    crests = 0
    pending = []
    dates = []
    while not b.settled:
        fstart = len(b.words(far))
        rstart = len(b.words(mirror))
        b.advance(limit=1, reverse=reverse)
        fb = list(map(int, b.words(far)[fstart:]))
        rb = list(map(int, b.words(mirror)[rstart:]))
        for w in fb:
            if w >= 3:
                group.append(w)
            else:
                if (
                    len(group) == 3
                    and set(group) == {3, 4, 5}
                    and list(b.words(far)).count(fcode) <= 13
                ):
                    crests += 1
                    if crests in CODE:
                        decoded = message(F, R, SEND_END, CODE[crests], "tag")
                        rt = int(np.count_nonzero(b.words(mirror) == rcode))
                        ft = int(np.count_nonzero(b.words(far) == fcode))
                        pending.append((decoded, rt))
                        dates.append(["confirmed", decoded, ft, rt])
                group = []
        if rcode in rb:
            rt = int(np.count_nonzero(b.words(mirror) == rcode))
            for decoded, at in pending.copy():
                if rt - at == wait:
                    if enabled:
                        assert (
                            message(R, F, REPLY_END, CODE[decoded], "reply") == decoded
                        )
                        ft = int(np.count_nonzero(b.words(far) == fcode))
                        dates.append(["received", decoded, ft, rt])
                        if at_reply is not None:
                            at_reply(b, decoded)
                    pending.remove((decoded, at))
    assert not pending
    digest = sha256()
    active = np.flatnonzero((b.credit + b.debit) | (plain.credit + plain.debit))
    kept = 0
    for i in active:
        word = b.words(i).tobytes()
        if i in tax:
            reject = set(tax[i])
            assert len(reject) == len(tax[i])
            word = bytes(w for j, w in enumerate(word) if j not in reject)
        assert word == plain.words(i).tobytes()
        kept += len(word)
        digest.update(name(i).to_bytes(8, "big") + len(word).to_bytes(8, "big") + word)
    assert np.array_equal(b.stock[:-1], plain.stock[:-1]) and np.array_equal(
        b.hand, plain.hand
    )
    assert kept == 2 * int(plain.sent.sum()) - int(
        plain.stock[plain.a.sink] - base.stock[base.a.sink]
    )
    return dict(
        chart=chart,
        words={u: b.words(idx(u)).tobytes().hex() for u in chart},
        extra=extra,
        dates=dates,
        sha256=digest.hexdigest(),
        kept=kept,
        active=len(active),
    )


def collect():
    result = {}
    reference = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )
    for reverse in (False, True):
        for arm in ("three", "first_two", "blank"):
            plain = enrolled(reverse, arm).advance(reverse=reverse)
            old = reference[f"4/{int(reverse)}/0/{arm}"]
            mapping = {
                2 * int(h) + s: 2 * i + s
                for i, h in enumerate(plain.a.names)
                for s in (0, 1)
            }
            assert all(
                plain.words(mapping[int(u)]).tobytes().hex() == w
                for u, w in old["books"].items()
            )
            for wait in (1, 2):
                for enabled in (
                    (True, False) if arm == "three" and wait == 1 else (True,)
                ):
                    shot = run(enrolled(reverse, arm), plain, reverse, wait, enabled)
                    result[f"{int(reverse)}/{arm}/{wait}/{int(enabled)}"] = shot
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Paired echo tokens and baseline science books verified on both windows.")
