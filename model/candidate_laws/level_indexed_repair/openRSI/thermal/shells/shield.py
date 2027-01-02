"""Local records, transient payloads and the exterior contrast in SHIELD.md."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
DIGEST = "02445a458bcc31af7f51c1ad6b5104bf0057dc05df52219451900d41dcf1352a"
U = 1338
READERS = (0, 5)
PAIRS = [(1 << i) + (1 << j) for i, j in combinations(range(5), 2)]
N = {1225, 1229, 1457}
STAR = N | {U}


class Replay:
    """Drive the ordinary service from the archived quiet hands, no probe clock."""

    def __init__(self, links, hand, sources, rev):
        self.links = links
        self.ready = hand
        self.rev = rev
        self.slots = {
            v: sorted((u for u in row if u in links), reverse=rev)
            for v, row in links.items()
        }
        self.issues = Counter()
        self.ticks = Counter()
        self.words = {u: bytearray() for u in links}
        self.mask = dict.fromkeys(links, 0)
        self.mask.update({u: 1 << i for i, u in enumerate(sources)})
        self.pages = {u: {} for u in links}
        self.known = {u: [0, 0] for u in links}
        self.front = [[], []]
        self.direct = [0] * 6
        self.first = [0] * 4
        self.offer = [0] * 10
        self.ack = [0] * 10
        self.phase = 0
        self.incoming = defaultdict(list)
        self.changes = defaultdict(list)

    def take(self, u, v):
        slot = self.slots[v].index(u)
        self.words[v].append(3 + slot + 8 * self.mask[u])
        self.ticks[v] += 1
        n = self.ticks[v]
        pi, po = self.pages[v], self.pages[u]
        self.incoming[v].append((u, tuple(sorted(po.items())), tuple(self.known[u])))
        joined = self.mask[v] | self.mask[u]
        if joined != self.mask[v]:
            if joined in PAIRS:
                k = PAIRS.index(joined)
                assert k not in pi
                pi[k] = (n << 32) + v + 1
            self.mask[v] = joined
        for k, stamp in po.items():
            pi.setdefault(k, stamp)
        for i in range(2):
            self.known[v][i] = max(self.known[v][i], self.known[u][i])
        if v in READERS:
            side = READERS.index(v)
            other = 1 - side
            self.known[v][side] = n
            self.front[side].append(self.known[v][other])
            if u == READERS[other]:
                self.first[side] = 1 + self.ready[u]
                self.first[2 + side] = self.first[other]
                self.direct[other] = self.ticks[u]
                self.direct[2 + side] = self.direct[side]
                assert self.ticks[0] < 200
                self.direct[4 + side] = self.direct[side]
                if side:
                    self.offer[:] = [po.get(k, 0) for k in range(10)]
                else:
                    for k, stamp in enumerate(self.offer):
                        if stamp and not self.ack[k] and stamp == pi.get(k):
                            self.ack[k] = n
        self.changes[v].append((tuple(sorted(pi.items())), tuple(self.known[v])))

    def settle(self, grants):
        # At clearance each worker has one protected unit.
        extra = Counter(grants)
        awake = [set(), set()]
        for u in extra:
            awake[u % 2].add(u)
        quiet = 0
        while quiet < 2:
            live = awake[self.phase]
            quiet = 0 if live else quiet + 1
            sends = defaultdict(list)
            for u in tuple(live):
                for _ in range(min(extra[u], 3)):
                    k = (self.ready[u] + self.issues[u]) % 3
                    self.words[u].append(k + 8 * self.mask[u])
                    self.issues[u] += 1
                    extra[u] -= 1
                    v = self.links[u][k]
                    if v in self.links:
                        assert v % 2 != self.phase
                        sends[v].append(u)
                if not extra[u]:
                    live.remove(u)
            self.phase ^= 1
            for v, senders in sends.items():
                for u in sorted(senders, reverse=self.rev):
                    extra[v] += 1
                    awake[self.phase].add(v)
                    self.take(u, v)
        assert not any(extra.values())
        return [
            self.phase,
            [[u, w.hex()] for u, w in self.words.items() if w],
            [[u, m] for u, m in self.mask.items() if m],
            [[u, k, n] for u, p in self.pages.items() for k, n in sorted(p.items())],
            [[u, *p] for u, p in self.known.items() if any(p)],
            self.front,
            [self.direct, self.first, self.offer, self.ack],
        ]


def contrast(links):
    # At distance four, (L^(3/2))_iu has a positive order-four term.
    i = 1122
    paths = Counter({U: 1})
    for _ in range(4):
        assert i not in paths
        paths = Counter(v for u, n in paths.items() for v in links[u] for _ in range(n))
    assert paths[i] == 2 and links[i] == [1019, 1231, 1037]
    coefficient = Q(1)
    for k in range(1, 5):
        coefficient *= (k - 1 - Q(3, 2)) / k
    assert 2 * coefficient * Q(paths[i], 3**4) == Q(1, 864)


def check():
    raw = decompress((HERE / "shield.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    sources, trials = json.loads(raw)
    assert sources == [5260, 5240, 16, 4326, 1786]
    _, links, hand, _, _ = run_path(str(HERE / "radial.py"))["read"]()
    assert set(links[U]) == N and len(links) == 6426
    ring = {v for u in N for v in links[u]}
    assert ring == {1116, 1120, 1334, 1338, 1342, 1576, 1580}
    contrast(links)
    outside = set(links) - STAR
    for rev, (flag, cases) in zip((False, True), trials, strict=True):
        assert rev == flag and list(map(len, cases)) == [2, 2]
        a, b = (Replay(links, hand, sources, rev) for _ in range(2))
        for step, (cut_a, cut_b) in enumerate(zip(*cases, strict=True)):
            assert a.settle({U: 128 if step else 3}) == cut_a
            assert b.settle({U: 128} if step else dict.fromkeys(N, 1)) == cut_b
            assert a.phase == b.phase
            assert a.issues == b.issues + Counter({U: 3})
            assert a.ticks == b.ticks + Counter(N)
            assert a.mask == b.mask and a.known == b.known and a.front == b.front
            assert (a.direct, a.first, a.offer, a.ack) == (
                b.direct,
                b.first,
                b.offer,
                b.ack,
            )
            assert all(
                a.words[v] == b.words[v] and a.changes[v] == b.changes[v]
                for v in outside
            )
            if not step:
                assert a.pages == b.pages and sum(a.issues.values()) == 5298
                assert sum(bool(a.words[v]) for v in outside) == 779
                assert all(a.incoming[v] == b.incoming[v] for v in outside)
        diff = {
            (v, k)
            for v in links
            for k in range(10)
            if a.pages[v].get(k) != b.pages[v].get(k)
        }
        assert diff == {(v, 8) for v in N} and PAIRS[8] == 20
        for v in N:
            assert a.mask[v] == 20
            assert (a.pages[v][8] & 0xFFFFFFFF) == v + 1
            assert a.pages[v][8] - b.pages[v][8] == 1 << 32
        assert all(
            a.pages[v][8] == b.pages[v][8] and a.pages[v][8] % 2**32 == v + 1
            for v in ring
        )
        different = {v for v in outside if a.incoming[v] != b.incoming[v]}
        assert different == ring - {U}
        assert a.incoming[1116][:282] == b.incoming[1116][:282]
        for state, stamp in ((a, 346), (b, 345)):
            author, payload, _ = state.incoming[1116][282]
            assert author == 1225 and dict(payload)[8] == (stamp << 32) + 1226
            assert dict(state.changes[1116][282][0])[8] % 2**32 == 1117
        assert [a.ticks[v] for v in [1122, *links[1122]]] == [225, 240, 239, 194]
        print(
            "Reversed priority",
            rev,
            len(outside),
            "matching retained histories,",
            len(different),
            "with different incoming pages. Contrast exceeds 1/864.",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
