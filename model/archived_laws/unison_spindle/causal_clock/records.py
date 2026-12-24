"""Native meetings and retraced charges. No alternative history supplies a reading."""

from collections import Counter, defaultdict
from pathlib import Path
import json
import numpy as np

from ...chime import sphere
from ...unison import versions
from ...unison_loom import balance, reader
from .. import clock_trial, trial_booking as booking

HERE = Path(__file__).parent
PINS = {
    "spindle": [
        booking.ARCHIVE["spindle"],
        "e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c",
    ],
    "loom": [
        booking.ARCHIVE["loom"],
        "bac10280c2c4290091d6b02abd11de17a8baa23c5f7947859ebbd31c15674378",
    ],
}


def receipts():
    for k, sub in enumerate(("", "clock_replica")):
        books = {}
        for name, root in clock_trial.ROOTS.items():
            path = root / sub / "manifest.json"
            if booking.digest(path) != PINS[name][k]:
                raise ValueError("changed manifest")
            books[name] = json.loads(path.read_bytes())
        if books["spindle"].keys() != books["loom"].keys():
            raise ValueError("unpaired")
        for key in books["spindle"]:
            if not key.startswith("L2-"):
                continue
            runs = {}
            for name, root in clock_trial.ROOTS.items():
                base = root / sub
                folder = base / "records" / key
                info, tape, signs = clock_trial.read(base, key, books[name][key])
                with (
                    np.load(folder / "versions.npz") as f,
                    np.load(folder / "pass.npz") as g,
                ):
                    versions.audit(
                        json.loads((folder / "home.json").read_bytes()),
                        dict(g),
                        dict(f),
                    )
                runs[name] = info, tape, signs
            (i, y, h), (j, z, g) = runs["spindle"], runs["loom"]
            if (
                i != j
                or y.keys() != z.keys()
                or any(not np.array_equal(y[c], z[c]) for c in y)
            ):
                raise ValueError("Loom and Spindle transactions or fields differ")
            if not np.array_equal(h != 0, g != 0):
                raise ValueError("trigger mismatch")
            yield key, i, y, h, int(np.count_nonzero(h != g))


def words(info, mesh):
    code = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    a, b = mesh.pair.T
    i, j = mesh.slot.T
    left, right = code[a, :, i].T, code[b, :, j].T
    u, v, x, y = left // 27, left // 9 % 3, left // 3 % 3, left % 3
    if not np.array_equal(27 * v + 9 * u + 3 * y + x, right):
        raise ValueError("endpoint mismatch")
    return np.stack((u, v, x, y), axis=2)


def trace(mesh, table):
    """List uninterrupted sequences of signed moves. A like meeting ends identity."""
    stories = [[] for _ in range(mesh.n)]
    ended = []
    for t, write in enumerate(table, 1):
        for group in mesh.visits:
            for e in group:
                u, v, x, y = write[e]
                if u == v == 1:
                    continue
                a, b = map(int, mesh.pair[e])
                if u != 1 and v != 1:
                    for home in (a, b):
                        if stories[home]:
                            ended.append(stories[home])
                            stories[home] = []
                    continue
                if u == x:
                    continue
                if u == 1:
                    a, b = b, a
                if stories[b] or (u, v) != (y, x):
                    raise ValueError("not an isolated move")
                stories[a].append((t, int(e), a, b, int(u + v - 2)))
                stories[b], stories[a] = stories[a], []
    return ended + [s for s in stories if s]


def retraces(stories, partners):
    """Keep the largest simple exact reversal for each marked turnaround."""
    for moves in stories:
        for cut in range(1, len(moves)):
            seen = {moves[cut][2]}
            n = 0
            while cut > n and cut + n < len(moves):
                a, b = moves[cut - n - 1], moves[cut + n]
                if (a[1], a[2], a[3]) != (b[1], b[3], b[2]) or a[2] in seen:
                    break
                seen.add(a[2])
                n += 1
            if not n:
                continue
            trip = moves[cut - n : cut + n]
            wait = 0
            for a, b in zip(trip, trip[1:]):
                h = a[3]
                if h != b[2] or a[4] != b[4]:
                    raise ValueError("changed source")
                first = int(partners[h].index(b[3]) <= partners[h].index(a[2]))
                extra = b[0] - a[0] - first
                if extra < 0:
                    raise ValueError("negative dwell")
                wait += extra
            if trip[-1][0] - trip[0][0] != n + wait:
                raise ValueError("wrong return label")
            yield dict(depth=n, extra=wait, moves=trip)


def meter(table, trips, info, tape):
    """Use independent averages, closes and loop quadratures. Combine before variance."""
    D = balance.design(info)[0]
    B = balance.loops(info, D)
    B *= 2 / abs(B).sum(axis=0)
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    observed = tape["close"] - (tape["lo"] + tape["hi"]) / 2 + z @ B.T
    gains = table[:, :, 2] - table[:, :, 0]
    out = {}
    for name in ("all", "out", "back", "turn", "long"):
        w = np.zeros_like(observed)
        for trip in trips:
            n = trip["depth"]
            for k, (t, e, a, b, q) in enumerate(trip["moves"]):
                if (
                    name == "out"
                    and k >= n
                    or name == "back"
                    and k < n
                    or name == "turn"
                    and k != n
                    or name == "long"
                    and n < 2
                ):
                    continue
                sign = q * (1 if b < a else -1)
                if gains[t - 1, e] != sign:
                    raise ValueError("signed impulse")
                w[t - 1, e] = sign

        def read(u):
            return dict(
                dot=float((u * observed).sum()),
                variance=float(6 * (u * u).sum() + 39 / 25 * ((u @ B) ** 2).sum()),
                predicted=int((u * gains).sum()),
            )

        # Compare same events, excluding the last active write from both arms.
        early = w.copy()
        early[-1] = 0
        late = np.roll(early, 1, axis=0)
        out[name] = dict(
            count=int(np.count_nonzero(w)), gain=read(w), lead=read(early - late)
        )
    return out


def witnesses(stories):
    """Oppositely directed transmissions across one contact, no source identity assumed between them."""
    history = defaultdict(list)
    for moves in stories:
        for t, e, i, j, q in moves:
            history[i, j, q].append(t)
    rows = []
    for (i, j, q), ts in history.items():
        if (j, i, q) in history:
            a, b = max(ts), min(history[j, i, q])
            if a - b > 1:
                rows.append((a - b, i, j, q, a, b))
    return sorted(rows, reverse=True)


def record(info, tape):
    mesh = reader.layout(info)
    table = words(info, mesh)
    stories = trace(mesh, table)
    trips = list(retraces(stories, info["partners"]))
    rows = witnesses(stories)
    repeats = Counter((s[0][2], s[0][3], s[0][4]) for s in [r["moves"] for r in trips])
    return dict(
        writes=info["passes"],
        moves=sum(map(len, stories)),
        count=len(trips),
        depths=dict(Counter(t["depth"] for t in trips)),
        extra=sum(t["extra"] for t in trips),
        repeated=sum(v > 1 for v in repeats.values()),
        opposite_pairs=len(rows),
        witness=rows[0] if rows else None,
        meters=meter(table, trips, info, tape),
        trips=trips,
    )


def total(rows):
    out = {}
    for name in ("all", "out", "back", "turn", "long"):
        out[name] = {}
        for reading in ("gain", "lead"):
            a, b, v = [
                sum(r["meters"][name][reading][k] for r in rows)
                for k in ("predicted", "dot", "variance")
            ]
            out[name][reading] = dict(
                prediction=a, reading=b, se=np.sqrt(v), z=b / np.sqrt(v)
            )
    return out


def report():
    cases = {}
    for key, info, tape, signs, diff in receipts():
        print(key, flush=True)
        cases[key] = dict(hand_differences=diff, **record(info, tape))
    return dict(manifests=PINS, cases=cases, summary=total(cases.values()))


if __name__ == "__main__":
    (HERE / "records.json").write_text(
        json.dumps(report(), allow_nan=False, separators=(",", ":")) + "\n"
    )
