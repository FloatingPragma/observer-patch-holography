"""Two unrestricted one-grant flights on complete standard settlements."""

from collections import deque
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def capture(level, late=False, controls=False, amounts=False):
    base = Settlement(prepare(level)).advance()
    sink = base.a.sink
    assert all(int(n) == i for i, n in enumerate(base.a.names))
    homes = [i for i in range(sink) if base.a.active[i]]
    assert all(int(base.stock[i]) == 1 for i in homes)
    # A never-admitted reservation leaves room for a local withdrawal into
    # the collector. Both preparations make precisely that same withdrawal.
    a = int(base.a.sources[0])
    chart = {
        h: [list(map(int, base.near[h])), list(map(int, base.priority[h]))]
        for h in homes
    }

    def fresh(old, new):
        return {
            str(h): new.words(h)[int(old.credit[h] + old.debit[h]) :].tobytes().hex()
            for h in homes
            if old.credit[h] != new.credit[h] or old.debit[h] != new.debit[h]
        }

    def release(old, h, n=1):
        grants = {h: n}
        run = reserve(old, grants)
        advance_reserved(run, grants)
        assert run.settled
        return run, fresh(old, run)

    def trajectory(h, words):
        positions = {}
        while h != sink:
            tape = bytes.fromhex(words.get(str(h), ""))
            pos = positions.get(h, 0)
            while pos < len(tape) and tape[pos] % 8 >= 3:
                pos += 1
            if pos == len(tape):
                break
            yield h
            positions[h] = pos + 1
            h = chart[h][0][tape[pos] % 8]
        yield h

    def distance(h):
        rows = {h: 0}
        q = deque(rows)
        while q:
            u = q.popleft()
            for v in chart[u][0]:
                if v != sink and v not in rows:
                    rows[v] = rows[u] + 1
                    q.append(v)
        assert len(rows) == len(homes)
        return rows

    _, training = release(base, a)
    choices = list(trajectory(a, training))
    assert choices[-1] == sink
    depths = distance(a)
    radius = min(5, max(depths[h] for h in choices[:-1]))
    assert radius > 0
    target = next(h for h in choices[:-1] if depths[h] == radius)
    if late:
        target = list(dict.fromkeys(choices[:-1]))[-1]
    blank = reserve(base, [a])
    blank.stock[target] -= 1
    blank.stock[sink] += 1
    direct, put = release(blank, target)
    assert not put
    formed, wake = release(blank, a)
    assert (direct.stock == formed.stock).all() and formed.stock[target] == 1
    assert tuple(trajectory(a, wake)) == tuple(choices[: choices.index(target) + 1])

    def bids(old):
        offers = []
        for n in range(3):
            trial, words = release(old, target, n)
            tape = bytes.fromhex(words.get(str(target), ""))
            paid = next((b for b in tape if b % 8 < 3), None)
            if paid is None:
                assert not words
                offers.append([])
            else:
                v = chart[target][0][paid % 8]
                assert v != sink
                at = bytes.fromhex(words[str(v)])[0]
                assert (
                    at % 8 >= 3
                    and chart[v][1][at % 8 - 3] == target
                    and paid // 8 == at // 8
                )
                offers.append([target, paid, v, at])
                return offers
        raise AssertionError("Missing bid")

    def survey(old, dose=3):
        measurement = []
        for lane in (0, 1):
            grants = {h: dose for h in homes if h % 2 == lane}
            run = reserve(old, grants)
            advance_reserved(run, grants, limit=0)
            while all(run.debit[h] == old.debit[h] for h in grants):
                run.advance(limit=1)
            assert all(run.debit[h] - old.debit[h] == 3 for h in grants)
            assert all(run.debit[h] == old.debit[h] for h in homes if h % 2 != lane)
            measurement.append(fresh(old, run))
        return measurement

    if amounts:
        trials = []
        for count in range(4):
            for caller in map(int, base.a.sources[:2]):
                result, pages = release(blank, caller, count)
                trials.append(
                    dict(
                        caller=caller,
                        count=count,
                        clearance=pages,
                        surveys=[survey(blank, 4), survey(result, 4)],
                    )
                )
        return dict(vacancy=target, trials=trials)

    if controls:
        trials = {}
        # Each prelude is a genuine unit flight to a collector. The next
        # specimen starts from its returned doors and a single vacancy at D.
        for prior_emitter in map(int, base.a.sources[1:]):
            primed, prior_words = release(base, prior_emitter)
            empty = reserve(primed, [a])
            empty.stock[target] -= 1
            empty.stock[sink] += 1
            result, flight_words = release(empty, a)
            trials[str(prior_emitter)] = dict(
                prelude=prior_words,
                flight=flight_words,
                surveys=[survey(empty, 4), survey(result, 4)],
            )
        return dict(source=a, target=target, runs=trials)

    ds = distance(target)
    launchers = {a, target, *map(int, base.a.sources)}
    for k in set(ds.values()):
        shell = [h for h in homes if ds[h] == k]
        launchers.update((min(shell), max(shell)))
    probes = {}
    for h in sorted(launchers):
        probes[h] = [release(old, h)[1] for old in (direct, formed)]
    return dict(
        sink=sink,
        source=a,
        target=target,
        chart=chart,
        standardSources=list(map(int, base.a.sources)),
        opening={h: [int(base.debit[h]), int(base.credit[h])] for h in homes},
        training=training,
        formation=wake,
        bids=[bids(x) for x in (blank, direct, formed)],
        survey=[survey(direct), survey(formed)],
        probes=probes,
    )


if __name__ == "__main__":
    options = set(sys.argv[1:])
    if not __debug__ or options - {"--record", "--late"}:
        raise SystemExit("Enable assertions.")
    data = {}
    for level in (1, 2):
        data[str(level)] = capture(level, late="--late" in options)
        print("Whole level", level, "paid source and held flights checked.", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("late.json.gz" if "--late" in options else "books.json.gz")
    if "--record" in options:
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
