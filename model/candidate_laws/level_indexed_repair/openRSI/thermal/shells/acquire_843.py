"""Repeat the pulse protocol of RECEIVER_843.md with native service."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PLAN = "adb1e07e9f27d65a7c8a0f35b38700139858856b83806a54eef7f20ab3c91fa1"


def forecast():
    text = (HERE / "RECEIVER_843.md").read_bytes().partition(b"\n## Results")[0]
    assert sha256(text.rstrip() + b"\n").hexdigest() == PLAN


def payment_chain(bank, start, home=843):
    """Consume exactly the new issues and their matching signed receipts."""
    import numpy as np

    end = bank.debit + bank.credit
    stream = {
        int(u): iter((bank.words(int(u))[start[u] :] & 7).tolist())
        for u in np.flatnonzero(end > start)
        if u != bank.a.sink
    }
    chain, u = [], home
    while u != bank.a.sink:
        chain.append(u)
        door = next(stream[u])
        assert 0 <= door < 3
        v = int(bank.a.near[u, door])
        if v != bank.a.sink:
            slot = next(stream[v]) - 3
            assert 0 <= slot < 3 and bank.a.priority[v, slot] == u
        u = v
    assert all(next(words, None) is None for words in stream.values())
    return chain


def capture():
    forecast()
    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    radial = run_path(str(HERE / "radial.py"))
    links, books, _ = radial["pair_data"]()
    sink, header, _, _ = json.loads(
        decompress((HERE / "two_wells.json.gz").read_bytes())
    )
    result = None
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and all(
            list(a.near[u]) == [x, y, z] and a.hand[u] == h for u, x, y, z, h in header
        )
        for back in (False, True):
            clean = Settlement(a)
            clean.advance(reverse=back)
            assert clean.settled and not len(clean.tape)
            rows = []
            for donor, counts in zip((732, 2124), books[:2], strict=True):
                bank = reserve(clean, {donor: 8192, 843: 23})
                advance_reserved(bank, {donor: 8192}, reverse=back)
                assert bank.settled and all(
                    list(bank.sent[u]) == counts[u][:3]
                    and bank.credit[u] == sum(counts[u][3:])
                    and bank.stock[u] == 1
                    for u in links
                )
                pulses = []
                for _ in range(23):
                    start = bank.credit + bank.debit
                    advance_reserved(bank, {843: 1}, reverse=back)
                    assert bank.settled
                    pulses.append(payment_chain(bank, start))
                assert not bank.remaining
                print(
                    rev, back, donor, sum(map(len, pulses)), len(pulses[-1]), flush=True
                )
                rows.append([donor, pulses])
            if result is None:
                result = rows
            assert result == rows
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Recording creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    path = HERE / "receiver_843.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(path.name, len(raw), sha256(raw).hexdigest())
