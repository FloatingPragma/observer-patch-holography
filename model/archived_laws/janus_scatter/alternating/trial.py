"""Run complete paired services before disclosing the path suffixes."""

from hashlib import sha256
import json
from multiprocessing import Pool
from random import Random
import sys

from .. import law, order, reader
from ..motion.chart import links


def first_tag(seed, address):
    """Only the opening draw for this one home. The marked y will be negative."""
    h, k = divmod(address, 3)
    rng = Random(f"Janus turn/{seed}/{h}")
    for _ in range(k+1):
        rng.randrange(12)
        verdict = rng.getrandbits(1)
        rng.getrandbits(1)
    return -1 if verdict else 1


def bookings(edges):
    for i, back in enumerate(edges):
        for b in (-1, 1):
            start = 44330000 + 100*(2*i + int(b > 0))
            seed = next(s for s in range(start, start+100) if first_tag(s, back) == b)
            yield seed, [back], ((i, b),)
    for i in range(len(edges)):
        seed = 44380000+i
        homes = sorted(i-i%3+(i+k) % 3 for k in (1, 2))
        yield seed, [edges[j] for j in homes], tuple(
            (j, first_tag(seed, edges[j])) for j in homes)


def read(book, r, row):
    """This receiver reads only the words it received directly on receipt r."""
    for k, (word, (_, slot)) in enumerate(zip(book[r][1], row, strict=True)):
        if reader.labels(word)[slot] < 0:
            b = reader.y(word[1+2*((slot+word[0]) % 3)]) if word[0] else (
                1 if word[1+slot] & 1 else -1)
            yield k, b


def advance(edges, frame, alternating):
    """Forward prediction from received addresses and tags."""
    crowd = len(frame) == 2 and frame[0][0]//3 == frame[1][0]//3
    following = []
    for address, tag in frame:
        shift = -1 if crowd else (tag if alternating else 1)
        out = address-address%3+(address+shift) % 3
        following.append((edges[out], -tag if alternating else 0))
    return tuple(sorted(following))


def batch(kernel, near, schedule, rule, pool):
    edges, wiring = links(near), reader.wiring(near)
    alternating = rule == "alternating"
    digest, start, paths = sha256(), sha256(), []
    args = [(seed, marks) for seed, marks, _ in schedule]
    for (seed, _, expected), (line, data) in zip(
            schedule, order.verified(kernel, rule, args, pool), strict=True):
        if near != data["near"] or any(len(book) != 13 for book in data["books"]):
            raise ValueError("Wrong chart")
        digest.update(line)
        for h, book in enumerate(data["books"]):
            start.update(bytes(book[0][0]))
            reader.check_votes(h, book, near, 11, routed=True)
        history = []
        for r in range(1, 13):
            frame = tuple((3*h+k, tag if alternating or r == 1 else 0)
                          for h, book in enumerate(data["books"])
                          for k, tag in read(book, r, wiring[h]))
            if frame != expected:
                raise ValueError(f"Different prediction at {seed=} {r=} {rule=}")
            history.append(frame)
            if r < 12:
                expected = advance(edges, frame, alternating)
        paths.append(history)
    return dict(rule=rule, count=len(paths), books=digest.hexdigest(),
                openings=start.hexdigest(), paths=paths)


def experiment(kernel):
    near = law.network.levels()[1][0].across.tolist()
    schedule = list(bookings(links(near)))
    with Pool(8) as pool:
        a = batch(kernel, near, schedule[:480], "alternating", pool)
        b = batch(kernel, near, schedule[:480], "routed", pool)
        if a["openings"] != b["openings"]:
            raise ValueError("Different opening digests")
        c = batch(kernel, near, schedule[480:], "alternating", pool)
    return [a, b, c]


if __name__ == "__main__":
    print(json.dumps(experiment(sys.argv[1]), separators=(",", ":")))
