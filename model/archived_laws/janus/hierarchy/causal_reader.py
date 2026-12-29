"""Recursive comparison of delivered Janus signs. New decoder only. Run as a module."""

import json
from functools import cache, reduce
from hashlib import sha256
from operator import xor
from pathlib import Path

from .. import law, network
from ..fields import causal, geometry, readings

HERE = law.RECORDS / "hierarchy"
DATA = HERE / "books"


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            p = x.bit_length()
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
    return len(pivots)


def ones(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


@cache
def inside(word, bits):
    """For S=1,...,2**bits-1 set bit S-1 iff word is nonzero and supported in S."""
    assert 0 <= word < 1 << bits and bits <= 7
    return sum(1 << (s - 1) for s in range(1, 1 << bits) if word and word & s == word)


def lift(words, past, bits):
    if bits <= 7:
        tests = [inside(w, bits) for w in words]
    else:
        # Exact rank and equality representation on observed types only.
        # Never represents all predicates on an unobserved alphabet.
        index = {w: 1 << i for i, w in enumerate(sorted(set(words) - {0}))}
        tests = [index.get(w, 0) for w in words]
    return [reduce(xor, (tests[i] for i in ids), 0) for ids in past]


def summary(rows, domains):
    out = {}
    for domain, ids in domains.items():
        vs = [[r[i] for i in ids] for r in rows]
        ranks = [rank(v) for v in vs]
        types = [len(set(v) - {0}) for v in vs]
        if domain != "ticks":
            assert ranks[1:] == types[:-1]
        out[domain] = dict(events=len(ids), ranks=ranks, nonzero_types=types)
    return out


def sequence(words, past):
    rs = [words]
    for n in (2, 3, 7, 127):
        rs.append(lift(rs[-1], past, n))
    return rs


def initial(seals, T, base=0, decision=False):
    words = [0] * (len(seals) * T)
    for h, (own, _) in enumerate(seals):
        for k, (x, q, y, w) in enumerate(own):
            assert x * y == w
            words[h * T + k] = (
                int(w < 0) if decision else (((int(x < 0) << 1) | int(y < 0)) ^ base)
            )
    return words


def closure(arcs, T, n):
    masks = [1 << i for i in range(T * n)]
    for i, j in sorted(arcs, key=lambda e: e[1] % T):
        assert i % T < j % T
        masks[j] |= masks[i]
    return masks


def record_audit(seals, arrivals, g, words, past, T):
    """Independent check using only actually delivered complete seals and prefixes."""
    for h, batches in enumerate(arrivals):
        pages = {}
        for r, batch in enumerate(batches):
            for i in batch:
                own, inbox = seals[i]
                for origin, records in [(i, own), *zip(g[i], inbox, strict=True)]:
                    for k, page in enumerate(records):
                        a = origin * T + k
                        assert pages.setdefault(a, page) == page
            ids = tuple(sorted(pages))
            e = h * T + 3 + r
            assert ids == tuple(a for a in past[e] if a % T < 3)
            assert all(
                words[a] == 2 * int(pages[a][0] < 0) + int(pages[a][2] < 0) for a in ids
            )


def grouped(seals, arrivals, h):
    codes = []
    for own, _ in seals:
        code = 0
        for x, q, y, w in own:
            t = 2 * int(x < 0) + int(y < 0)
            if t:
                code ^= 1 << (t - 1)
        codes.append(code)
    histories = []
    for batches in arrivals:
        value, row = 0, []
        for batch in batches:
            for i in batch:
                if codes[i]:
                    value ^= 1 << (codes[i] - 1)
            row.append(value)
        histories.append(row)
    return dict(
        total_types=len(set(sum(histories, []))),
        receiver=histories[h],
        rank=rank(histories[h]),
        full_homes=sum(rank(r) == 7 for r in histories),
    )


def first_rank(v, goal):
    return next((i for i in range(1, len(v) + 1) if rank(v[:i]) >= goal), None)


def analyze(seals, arrival, T, h):
    n = len(seals)
    g = readings.decode(seals)
    masks = closure(geometry.dependencies(g, T), T, n)
    past = [tuple(ones(m)) for m in masks]
    finals = masks[T - 1 :: T]
    common = reduce(int.__and__, finals)
    domains = dict(
        ticks=range(h * T, (h + 1) * T),
        past=past[(h + 1) * T - 1],
        common=tuple(ones(common)),
        full=range(n * T),
    )
    words = initial(seals, T)
    record_audit(seals, arrival, g, words, past, T)
    rows = sequence(words, past)
    stats = summary(rows, domains)
    own = [[r[i] for i in domains["ticks"]] for r in rows[:3]]
    # Every linear question on the seven recorded coordinates, evaluated over the home history.
    traces = [
        sum((((w & m).bit_count()) & 1) << i for i, w in enumerate(own[2]))
        for m in range(128)
    ]
    assert len(set(traces)) == 1 << stats["ticks"]["ranks"][2]
    full_at = [first_rank(rows[2][a * T : (a + 1) * T], 7) for a in range(n)]
    full_homes = [a for a, t in enumerate(full_at) if t is not None]

    def observed(mask):
        return len({rows[2][a] for a in ones(mask)} - {0})

    scores = [observed(f) for f in finals]
    pooled = [
        i for i, f in enumerate(finals) if i != h and observed(f | finals[h]) == 127
    ]
    controls = {}
    for key, other in [("decision", initial(seals, T, decision=True))] + [
        (f"base{b}", initial(seals, T, base=b)) for b in range(1, 4)
    ]:
        sr = summary(sequence(other, past), domains)
        controls[key] = {k: v["ranks"] for k, v in sr.items()}
    controls["erase_order"] = summary(
        sequence(words, [(i,) for i in range(n * T)]), domains
    )["full"]["ranks"]
    return dict(
        scopes=stats,
        receiver_words=own,
        distinct_nonzero_traces=len(set(traces) - {0}),
        rank7_at=full_at[h],
        rank7_homes=len(full_homes),
        best_past=max(scores),
        full_pasts=scores.count(127),
        pooled_with=pooled,
        controls=controls,
        grouped=grouped(seals, arrival, h),
    )


def run(n, seed, archive):
    level, h = int(n == 80), n - 1
    start = law.opening(n, seed)
    pages, books, _, clocks = law.run(level, start, order=2)
    seals = [books[h][-1][i] for i in range(n)]
    T = clocks[h][-1]
    digest = network.digest(pages, books)
    arrivals = []
    for history in books:
        seen = set()
        row = []
        for book in history:
            row.append(sorted(set(book) - seen))
            seen.update(book)
        arrivals.append(row)
    if archive:
        assert digest == archive["digest"]
        assert json.loads(json.dumps(seals)) == archive["seals"]
        assert sorted_arrivals(archive["arrivals"]) == arrivals
    case = dict(
        n=n,
        seed=seed,
        receiver=h,
        version=T,
        schedule=2,
        digest=digest,
        archive=bool(archive),
    )
    if not archive:
        DATA.mkdir(exist_ok=True)
        (DATA / f"{n}-{seed}.json").write_text(
            json.dumps(
                dict(**case, seals=seals, arrivals=arrivals), separators=(",", ":")
            )
            + "\n"
        )
    try:
        derived = causal.reconstruct(seals, h, T)
    except ValueError as ex:
        return dict(**case, failure=str(ex))
    causal.verify_collections(derived, seals, books, clocks)
    assert derived["arrivals"] == arrivals
    result = analyze(seals, derived["arrivals"], T, h)
    assert result["scopes"]["past"]["events"] == derived["scopes"]["receiver"]["events"]
    return dict(**case, **result)


def sorted_arrivals(rows):
    return [[sorted(batch) for batch in row] for row in rows]


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    archive = json.loads((law.RECORDS / "books.json").read_text())["runs"]
    plan = [(r["n"], r["seed"], r) for r in archive] + [
        (80, s, None) for s in range(20261225, 20261230)
    ]
    results = []
    for args in plan:
        case = run(*args)
        results.append(case)
        print(
            *args[:2],
            case.get("failure") or [v["ranks"] for v in case["scopes"].values()],
            flush=True,
        )
    paths = [
        law.__file__,
        network.__file__,
        causal.__file__,
        readings.__file__,
        geometry.__file__,
        network.native.__file__,
        network.native.actuator.__file__,
        law.RECORDS / "books.json",
    ]
    files = {Path(p).name: sha256(Path(p).read_bytes()).hexdigest() for p in paths}
    (HERE / "results.json").write_text(
        json.dumps(dict(sha256=files, runs=results), indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
