"""Keep the input to the second ordinary comparison as the axis of the last."""
from collections import Counter
from contextlib import contextmanager
from functools import partial
from hashlib import sha256
import json
from math import fsum, log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import arrival, early, loops, measure, rate, relay, service
from .. import law, return_net
from ...janus import network


def answer(own, incoming, origin, q, pole, hand, *, control):
    if not own:
        return law.reports(origin, q, pole, hand, None)
    u = incoming if incoming is not None else own[0]
    if len(own) == 1:
        return law.reports(return_net.signed(u), q, pole, hand, None)
    # Reuse the local turn on the retained first page and the middle page.
    axis = own[0] if control else u
    return service.service([axis, own[1]], None, origin, q, pole, hand)


def settle(level, seed, control):
    pages, books, _ = return_net.settle(level, seed, 1, seed % 3,
                                       service=partial(answer, control=control))
    if books[0][-1] != books[-1][-1]:
        raise ValueError("Different collections")
    return network.digest(pages, books), books[0][-1]


def independent(args, *, control):
    level, seed = args
    digest, seal = settle(level, seed, control)
    return [seed, digest, [[[p.q, p.w, p.x, p.y] for p in seal[h][0]] for h in range(len(seal))]]


@contextmanager
def install(root, *, control):
    with service.install(root) as script:
        module = script.parent/"service.mjs"
        text = module.read_text()
        start = text.index("const dot =")
        stop = text.index("function compare(")
        axis = "first" if control else "incoming || first"
        module.write_text(text[:start]+"""
export function prepare(first, incoming) {
  return axis("""+axis+""");
}

export function service(k, current, pole, reader) {
  if (k < 2) return answerNormal(current,pole,-1,1,0);
  return compare(reader,current,pole);
}

"""+text[stop:])
        yield script


def verified(root, pool, level, first, n, control):
    return measure.verified(root, pool, level, first, n, partial(install, control=control),
                            partial(independent, control=control))


def train(root, pool, level, first):
    n = 20*4**level
    possible = [set(range(n)) for _ in range(n)]
    seals = []
    digest = sha256()
    stream = verified(root, pool, level, first, 256, False)
    for seed, (line, book) in zip(range(first, first+256), stream, strict=True):
        if json.loads(line)[0] != seed:
            raise ValueError("Unexpected calibration")
        digest.update(line+b"\n")
        if seed < first+12:
            sig, seal = settle(level, seed, False)
            if sig != json.loads(line)[1]:
                raise ValueError("Different calibration")
            seals.append(seal)
        authors = [loops.signed(page[0]) for page in book]
        for j, page in enumerate(book):
            opposite = network.opp[loops.signed(page[1])]
            possible[j] = {i for i in possible[j] if authors[i] != opposite}
    if any(len(x) != 1 for x in possible):
        raise ValueError("Missing or ambiguous source")
    sources = [next(iter(x)) for x in possible]
    links = [(i, j) for j, i in enumerate(sources) if i != j]
    relay.contacts(relay.chart(seals), links)
    if links != early.links(arrival.records()[level]["flags"]):
        raise ValueError("Changed public chart")
    return sources, digest.hexdigest()


def read(book, twin, sources, homes, raw):
    authors = [loops.signed(page[0]) for page in book]
    for j, (page, other) in enumerate(zip(book, twin, strict=True)):
        if page[:2] != other[:2] or page[2][::3] != other[2][::3]:
            raise ValueError("Changed preparation or final probe")
        i = sources[j]
        if i == j and page != other:
            raise ValueError("Changed local response")
        p, u, r, q = authors[j], authors[i], loops.signed(page[1]), page[2][0]
        if r == network.opp[u]:
            raise ValueError("Antipode on a new opening")
        key = rate.contrast(p, u, q)
        # Reveal the two pending verdicts only after the settings are fixed.
        w, z = page[2][1], other[2][1]
        scores = homes[j]
        for k, step in enumerate(rate.components(u, r, network.pole(q, w))):
            scores[k] += step
        scores[5] += network.side(u, r)
        scores[6] += w*network.side(u, q)
        scores[7] += w != z
        if i != j:
            raw[key, w, z] += 1


def trial(root, pool, level, *, count=None):
    if count is None:
        count = (4096, 8192)[level]
    first = 53200000+level*100000
    sources, training = train(root, pool, level, first)
    digest, paired = sha256(), sha256()
    homes = [[0]*8 for _ in sources]
    raw = Counter()
    streams = [verified(root, pool, level, first+256, count, c) for c in (False, True)]
    for seed, (line, book), (twin, other) in zip(range(first+256, first+256+count),
                                                 *streams, strict=True):
        if json.loads(line)[0] != seed or json.loads(twin)[0] != seed:
            raise ValueError("Unpaired openings")
        digest.update(line+b"\n")
        paired.update(twin+b"\n")
        read(book, other, sources, homes, raw)
    return dict(level=level, first=first, count=count, training=training,
                digest=digest.hexdigest(), control=paired.hexdigest(), sources=sources,
                homes=homes, raw=[[*key, w, z, n] for (key, w, z), n in sorted(raw.items())])


def interval(mean, width, n):
    delta = width*sqrt(log(16160)/(2*n))
    return mean, mean-delta, mean+delta


def individual(row):
    count = row["count"]
    for aligned, a, b, d, e, signed, terminal, _ in row["homes"]:
        n = count-aligned
        yield (interval((aligned+(signed-aligned)/rate.ROOT)/count, 2, count),
               interval(terminal/count, 2, count),
               interval(3*(a+b*rate.ROOT)/(4*n), 3*rate.ROOT, n),
               interval(15*(d*rate.VOLUMES[1]+e*rate.VOLUMES[2])/(4*n), 3*rate.ROOT, n))


def comparison(row):
    values, controls, targets = [], [], []
    n = 0
    for *key, w, z, count in row["raw"]:
        base, diff = rate.predictions(key)
        direction = (diff > 1e-10)-(diff < -1e-10)
        values.append(direction*count*(w-base))
        controls.append(direction*count*(z-base))
        targets.append(direction*count*diff)
        n += count
    return interval(fsum(values)/n, 2, n), interval(fsum(controls)/n, 2, n), fsum(targets)/n


def records():
    path = Path(__file__).with_name("retain.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for level in (0, 1):
                print(json.dumps(trial(sys.argv[1], pool, level), separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], record["digest"])
            for means in zip(*individual(record), strict=True):
                print(min(m[0] for m in means), max(m[0] for m in means),
                      max(m[1] for m in means), min(m[2] for m in means))
            print(comparison(record), sum(h[-1] for h in record["homes"]))
