"""An interval comparison by two releases on each of twelve directed contacts."""

from hashlib import sha256
import json
import lzma
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "double.json.xz"
RING = (0, 3, 10, 25, 12, 27, 46, 31, 14, 29, 16, 7)
RELAYS = RING[1::2]
OUTER = (8, 42, 44, 50, 48, 18)
WRITERS = RELAYS + OUTER
ARMS = ("all", "blank", "turned") + tuple(map(str, WRITERS))
MARK = dict(zip(WRITERS, (1, 2) * 3 + (4, 8) * 3, strict=True))


def unpack(trial, arm):
    books, digest = trial
    assert len(bytes.fromhex(digest)) == 32
    assert set(map(int, books)) == set(RING + OUTER)
    sent, received, raw = {}, {}, {}
    for key, (address, near, priority, tape) in books.items():
        h = int(key)
        assert address[1] == h % 2 and sorted(priority) == sorted(near)
        assert len(set(near)) == 3
        known = MARK.get(h, 0) if arm not in ("blank", key) else 0
        word = raw[h] = bytes.fromhex(tape)
        credit = 0
        for j, t in enumerate(word):
            slot, mark = t % 8, t >> 3
            if slot < 3:
                assert known == mark
                sent.setdefault((h, near[slot]), []).append((j, credit, mark))
            else:
                assert slot < 6
                credit += 1
                received.setdefault((priority[slot - 3], h), []).append((j, credit, mark))
                known |= mark
    for u, v in sent.keys() | received.keys():
        if u in raw and v in raw:
            assert [x[2] for x in sent[u, v]] == [x[2] for x in received[u, v]]
    return raw, sent, received


def comparison(group, reverse):
    assert set(group) == set(ARMS)
    trials = {arm: unpack(group[arm], arm) for arm in ARMS}
    raw, sent, received = trials["all"]
    for arm, (texts, _, _) in trials.items():
        if arm != "turned":
            for h, word in texts.items():
                assert bytes(t % 8 for t in word) == trials["blank"][0][h]
    gaps = {}
    for i, h in enumerate(RING):
        a, b = RING[i - 1], RING[(i + 1) % len(RING)]
        if reverse:
            a, b = b, a
        if h in RELAYS:
            left, right = sent[h, a], sent[h, b]
        else:
            left, right = received[a, h], received[b, h]
        assert left[0][0] < right[0][0] < left[1][0] < right[1][0]
        assert left[1][1] - left[0][1] == right[1][1] - right[0][1]
        gaps[h] = left[1][1] - left[0][1]
        if h not in RELAYS:
            continue
        outside = OUTER[i // 2]
        # An external writer first receives from its own relay, then answers it.
        assert received[h, outside][0][0] == 0 and sent[outside, h][0][0] == 1
        message, _, payload = received[outside, h][0]
        assert right[0][0] < message < left[1][0]
        assert payload == MARK[h] | MARK[outside]
        for v in (a, b):
            for wave, writer in enumerate((h, outside)):
                issue = sent[h, v][wave]
                j, _, mask = received[h, v][wave]
                bit = MARK[writer]
                assert mask == (bit if wave == 0 else 3 | bit)
                assert not any(t >> 3 & bit for t in raw[v][:j])
                muted = trials[str(writer)][0][v]
                assert raw[v][:j] == muted[:j] and raw[v][j] ^ muted[j] == bit * 8
                if wave:
                    # Same directed contact, with a matched reply in between.
                    assert sent[h, v][0][0] < received[v, h][1][0] < issue[0]
                    assert received[h, v][0][0] < sent[v, h][1][0] < j
    turned = trials["turned"][2]
    for v in (0, 10):
        assert turned[3, v][0] == received[3, v][0]
        assert turned[3, v][1][2] == 3
    return gaps


def check():
    raw = lzma.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "07d7891bc2e43305f49074845a99aa4f2d6e96b55f88c4515e213b7a9609d743"
    data = json.loads(raw)
    assert len(data) == 2
    for reverse, group in enumerate(data):
        gaps = comparison(group, reverse)
        assert gaps == {h: 2 if h in (10, 46, 16) else 3 for h in RING}
        print(reverse, gaps)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
