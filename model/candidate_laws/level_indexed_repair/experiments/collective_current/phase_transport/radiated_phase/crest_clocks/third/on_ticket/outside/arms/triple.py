"""What can three separately readable messages tell observer 0 about elapsed time?"""

from hashlib import sha256
import json
import lzma
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "triple.json.xz"
BITS = {0: 1, 10: 2, 12: 4, 14: 8, 16: 16}
CONTACTS = {3: (0, 10), 25: (10, 12), 5: (0, 12, 14), 29: (14, 16), 7: (16, 0)}
CIRCUITS = ((0, 3, 10, 25, 12, 5), (0, 5, 14, 29, 16, 7))
CENTRE = ((3, 5, 7), (5, 3, 7), (3, 7, 5))


def read(sites, arm, bits):
    """Match the two ends of each relay payment and locate the first news."""
    assert set(sites) == BITS.keys() | CONTACTS.keys()
    send, receive, controls = {}, {}, {}
    sources, relays = {}, {}
    for h, (address, near, priority, tape) in sites.items():
        assert address[1] == h % 2 and sorted(priority) == sorted(near)
        assert len(set(near)) == 3
        known = BITS.get(h, 0) & bits
        paid, heard = [], []
        for j, t in enumerate(bytes.fromhex(tape)):
            slot, mask = t % 8, t >> 3
            if slot < 3:
                assert mask == known
                v = near[slot]
                if v in CONTACTS.get(h, ()) and v not in paid:
                    send[h, v] = mask
                    paid.append(v)
            else:
                assert slot < 6
                v = priority[slot - 3]
                if h in CONTACTS.get(v, ()) and v not in heard:
                    receive[v, h] = mask
                    heard.append(v)
                    for source in CONTACTS[v]:
                        if source != h:
                            bit = BITS[source]
                            assert not known & bit and mask & bit == bits & bit
                            controls[h, bit] = j
                known |= mask
        if h in BITS:
            sources[h] = heard
        else:
            relays[h] = paid
    assert tuple(sources[0]) == CENTRE[arm]
    assert len(send) == 11 and send == receive
    for v, neighbours in CONTACTS.items():
        content = sum(BITS[h] for h in neighbours) & bits
        assert all(receive[v, h] == content for h in neighbours)
    # Check the signs with the sequences that the stations actually wrote.
    for index, ring in enumerate(CIRCUITS, 1):
        for i, h in enumerate(ring):
            before, after = ring[i - 1], ring[(i + 1) % 6]
            row = sources[h] if h in BITS else relays[h]
            assert (row.index(after) < row.index(before)) == (arm != index)
    return controls


def verify(group, arm):
    assert len(group) == 32
    plain = group[0][0]
    comparisons = 0
    for bits, (books, digest) in enumerate(group):
        assert len(bytes.fromhex(digest)) == 32
        controls = read({int(h): row for h, row in books.items()}, arm, bits)
        for h, row in books.items():
            assert row[:3] == plain[h][:3]
            assert bytes(t % 8 for t in bytes.fromhex(row[3])).hex() == plain[h][3]
        for (h, bit), j in controls.items():
            if bits & bit:
                continue
            off, on = [bytes.fromhex(group[n][0][str(h)][3]) for n in (bits, bits | bit)]
            assert off[:j] == on[:j] and off[j] ^ on[j] == bit * 8
            comparisons += 1
    assert comparisons == 14 * 16


def sharp(data):
    """Construct dates in sixths for the selected return entries, with a tick per receipt."""
    # Order 0,10,12,14,16 then 3,25,5,29,7. All issues of a relay are tied.
    offsets = [(0,) * 10, (0, -2, -4, -5, -5, -1, -3, -5, -5, -5),
               (0, 0, 0, -1, -3, 0, 0, 0, -2, -4)]
    times = {}
    for arm, group in enumerate(data):
        dates = dict(zip((*BITS, *CONTACTS), offsets[arm], strict=True))
        for h in BITS:
            book = group[31][0][str(h)]
            incoming = [book[2][t % 8 - 3] for t in bytes.fromhex(book[3]) if t % 8 >= 3]
            for u, neighbours in CONTACTS.items():
                if h in neighbours:
                    duration = 60 + dates[h] + 6 * incoming.index(u) - dates[u]
                    assert duration > 0
                    times.setdefault((u, h), []).append(duration)
    for i, ring in enumerate(CIRCUITS, 1):
        sums = []
        for arm in (1, 2):
            signed = 0
            for j, (x, y) in enumerate(zip(ring, ring[1:] + ring[:1])):
                e = (x, y) if x in CONTACTS else (y, x)
                signed += (-1)**j * times[e][arm]
            sums.append(signed)
        assert sums == ([18, -24] if i == 1 else [-24, 18])
    assert len(times) == 11 and all(max(row) - min(row) == 7 for row in times.values())


def check():
    raw = lzma.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "3fa2a7975601f754ec44d3067ee7a0276b70affac2e7dd88f0ba4aa1991540d0"
    data = json.loads(raw)
    assert len(data) == 3
    for arm, group in enumerate(data):
        verify(group, arm)
    sharp(data)
    print("Three orders, 96 openings, 672 one-bit comparisons. Sharp spread 7/6.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
