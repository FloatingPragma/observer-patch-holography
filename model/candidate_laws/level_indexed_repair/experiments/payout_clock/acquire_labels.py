"""Read the directed pulse and its carried labels from both sides of each transfer."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "local.py"))


def originals():
    raw = decompress((HERE / "local.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LOCAL["DIGEST"]
    return json.loads(raw)[0]


def capture():
    import numpy as np
    sys.path.insert(0, str(HERE.parents[1]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    def send(parent, source):
        offset = parent.debit + parent.credit
        bank = reserve(parent, [source])
        advance_reserved(bank, [source], reverse=reverse)
        assert bank.settled and not bank.remaining
        stream = {v: iter(bank.words(v)[offset[v]:].tolist())
                  for v in np.flatnonzero(bank.credit + bank.debit > offset).tolist()}
        # Store each signed pair in the unique chain order. Normalize
        # receiver slots by contact so that priorities can be compared.
        data = bytearray()
        u = source
        while u != sink:
            word = next(stream[u])
            assert word % 8 < 3
            data.append(word)
            v = links[u][word % 8]
            if v != sink:
                rx = next(stream[v])
                assert 3 <= rx % 8 < 6 and word // 8 == rx // 8
                assert bank.a.priority[v, rx % 8 - 3] == u
                data.append(8 * (rx // 8) + 3 + sorted(links[v]).index(u))
            u = v
        assert all(next(it, None) is None for it in stream.values())
        return bank, bytes(data)

    _, sink, _, header, records = originals()
    links = {u: [a, b, c] for u, a, b, c, _ in header}
    panels = []
    for placement, warm in ((3431, False), (340, False), (3431, True)):
        expected = {}
        for mute in (False, True):
            for rev in (False, True):
                start = prepare(4, placement, stock=1, seed=1477,
                                mute_fifth=mute, reverse_priority=rev)
                assert np.flatnonzero(start.active).tolist() == list(links)
                assert all(start.near[u].tolist() == links[u] and start.hand[u] == h
                           for u, _, _, _, h in header)
                for reverse in (False, True):
                    parent = Settlement(start).advance(reverse=reverse)
                    assert parent.settled and not len(parent.tape)
                    pre = b""
                    if warm:
                        parent, pre = send(parent, 5470)
                        assert len(pre) == 39 and max(pre) < 8
                    for u, _ in records:
                        _, pulse = send(parent, u)
                        if mute:
                            assert pulse == expected[u].translate(MUTE)
                        else:
                            assert expected.setdefault(u, pulse) == pulse
                    print(placement, warm, mute, rev, reverse, len(expected), flush=True)
        panels.append([placement, start.sources, pre.hex(),
                       [[u, data.hex()] for u, data in expected.items()]])
    return panels


MUTE = bytes(i & 127 for i in range(256))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    data = json.dumps(capture(), separators=(",", ":")).encode()
    file = HERE / "labels.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as target:
            target.write(compress(data, mtime=0))
    assert data == decompress(file.read_bytes())
    print(len(data), sha256(data).hexdigest())
