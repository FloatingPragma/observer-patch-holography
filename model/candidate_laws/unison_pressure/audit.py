"""An instrument reader for Unison Pressure."""

from pathlib import Path
import sys
import json
from hashlib import sha256
from collections import Counter
from fractions import Fraction as F
import numpy as np
from ..unison_tally.meters import MARK, OTHER, CLOSE, OPEN, FROM_ZERO, require
from ..unison_tally.observe import observe
from ..unison_tally.scale import weigh, classical
from ..unison_loom.circuit_work.release import load, PIN
from ..unison.candidate import appointments
from ..unison import observer
from .mechanics import evidence
from .material import EXIT, WIDTH
from .release import bookings, PANELS


def decode(info, tab):
    lab = tab["lab"]
    rows, n, _ = lab.shape
    log = lab[:, :, 4 + n :].reshape(rows, n, -1, WIDTH)
    basic = np.concatenate(
        [lab[:, :, : 4 + n], log[:, :, :, :7].reshape(rows, n, -1)], axis=-1
    )
    movement = observe(info, basic, impact=False)
    if movement is None:
        return
    adj, d, events, flights, starts, end = movement
    gain = basic[:, :, OTHER].max(0).astype(np.int64) - basic[:, :, OPEN].max(0)
    zero = basic[:, :, FROM_ZERO].max(0) - gain * d[0]
    closures = (basic[:, :, CLOSE] - zero) // gain
    require(
        (closures == closures[:, 0, None]).all()
        and (np.diff(closures[:, 0]) > 0).all(),
        "closure alignment",
    )
    visits, order, slot, _, _ = appointments(info)
    index = {p: k for p, k in zip(map(tuple, order), slot)}
    ports = np.array(
        [[index[min(h, j), max(h, j)] for j in v] for h, v in enumerate(adj)]
    )
    costs = tab["close"][:, ports] * np.where(
        np.array(adj) > np.arange(n)[:, None], 1, -1
    )
    w = {}
    for r, h, k in zip(*np.where(log[:, :, :, EXIT] != 0)):
        rec = log[r, h, k]
        t, rem = divmod(int(rec[MARK] - zero[h]), int(gain[h]))
        require(not rem and (t, h) not in w, "duplicate bank")
        q = int(np.searchsorted(closures[:, h], t)) - 1
        require(q >= 0 and closures[q, h] < t, "future field")
        w[t, h] = (tuple(map(int, rec[EXIT:])), costs[q, h])
    x, y = np.array(order).T
    diff = np.array(info["initial_loads"])[x] - np.array(info["initial_loads"])[y]
    challenge = int(diff @ diff), float(diff @ tab["close"][0, slot])
    return movement, w, challenge


def predict(a, b, bank, s):
    if s == 0:
        return 0, 0
    x, y = (a, b) if s > 0 else (b, a)
    # From all possible widths consider the smallest greater one first.
    m = x * y
    for z in range(x + 1, y + bank + x):
        if not m % z:
            price = z - x
            refund = y - m // z
            if price - refund <= bank:
                return s * price, refund
            return 0, 0
    return 0, 0


def two(receipts):
    # Only signed payments and refunds. No clock marks or field readings.
    (a, b), (c, d) = receipts
    w, p = abs(a) - b, a + (b if a > 0 else -b)
    u, k = w + abs(c) - d, p + c + (d if c > 0 else -d)
    den = p * u - k * w
    if not den:
        return
    one, two = (p * p - w * w) // 2, (k * k - u * u) // 2
    e, x = divmod(p * two - k * one, den)
    q, y = divmod(w * two - u * one, den)
    require(not (x or y) and e > abs(q), "recoil")
    return e, q, e * e - q * q


def infer(track, counts):
    legs = track["legs"]
    if not legs:
        return
    counts["cycle"] += 1
    counts["repeat"] += int(len(legs) > 1)
    counts["period_change"] += int(len({i + j for i, j, *_ in legs}) > 1)
    counts["motion"] += int(any(i != j for i, j, *_ in legs))
    counts["saw_rest"] += int(
        any(i == j for i, j, *_ in legs) and any(i != j for i, j, *_ in legs)
    )
    contacts = []
    successful = False
    for idx, (a, b, r, f, g, s, bank) in enumerate(legs):
        require(r <= abs(a - b), "echo too long")
        if r != abs(a - b):
            counts["shortcuts"] += 1
        if not f:
            continue
        contacts.append((f, g))
        if len(contacts) == 1:
            counts["impulse"] += 1
            if g != abs(f):
                counts["first_work"] += 1
        if len(contacts) == 2:
            est = two(contacts)
            if est:
                x, y = legs[0][:2]
                require(est == (x + y, x - y, 4 * x * y), "mechanical reading")
                counts["two"] += 1
                if idx + 1 < len(legs):
                    counts["two_followed"] += 1
        if idx + 1 == len(legs):
            continue
        x, y, d = legs[idx + 1][:3]
        u, v = F(r, a + b), F(d, x + y)
        states = weigh(abs(f), g, u, v)
        if not states:
            counts["incompatible"] += 1
            require(r != abs(a - b) or d != abs(x - y), "direct failure")
            continue
        require(len(states) == 1, "ambiguity")
        e, p, sq = states.pop()
        if (e, p, sq) != (a + b, (a - b) * (1 if f > 0 else -1), 4 * a * b):
            counts["incorrect"] += 1
            continue
        if not successful:
            counts["one"] += 1
            successful = True
        if not classical(abs(f), g, u, v):
            track["distinct"] = True
    if track.get("distinct"):
        counts["distinct"] += 1


def route(adj, h, plus, minus, a, b):
    # The first measured incoming port and the other aperture orient the line.
    l = [h, adj[h][plus]]
    r = [h, adj[h][minus]]
    for path in (l, r):
        delta = ((minus - plus) % 3) if path is l else ((plus - minus) % 3)
        for k in range(1, max(a, b)):
            v = adj[path[-1]]
            path.append(v[(v.index(path[-2]) + delta) % 3])
            delta = 3 - delta
    return iter(
        l[1 : a + 1] + [l[k] if k >= 0 else r[-k] for k in range(a - 1, a - 1 - b, -1)]
    )


def trace(data, on):
    (adj, d, events, flights, starts, end), bank, challenge = data
    totals = Counter()
    traces = {}
    for t, x in starts:
        totals["born"] += 1
        if events[t, x][0] != 1:
            totals["birth_cut"] += 1
            continue
        h = x
        track = dict(path=[x], legs=[])
        traces[t, x] = track
        prev = t, x
        lead = None
        expect = None
        for tm in range(t, end):
            choices = flights.get((tm, h), {})
            require(sum(choices.values()) == 1, "lost charge")
            z = next(iter(choices))
            if flights.get((tm, z), {}).get(h):
                totals["crossed"] += 1
                break
            j, h = h, z
            count, short, full = events[tm + 1, h]
            if count != 1:
                totals["cut"] += 1
                break
            track["path"].append(h)
            if expect:
                require(next(forecast) == h, "wrong next address")
                totals["addresses"] += 1
                gap = tm + 1 - prev[0]
                require(
                    (short, full) == (gap == expect[0], gap == sum(expect)),
                    "blink forecast",
                )
            if short:
                require(lead is None, "second reversal")
                lead = tm + 1 - prev[0]
            if not full:
                continue
            require(lead and tm + 1 > prev[0] + lead, "invalid tick")
            a, b = lead, tm + 1 - prev[0] - lead
            if expect:
                totals["next_period"] += 1
                require(expect == (a, b), "cycle")
            r = int(d[prev[1], h])
            prev = tm + 1, h
            lead = None
            (minus, before, after, paid, refund), field = bank[prev]
            plus = adj[h].index(j)
            require(plus != minus - 1, "folded port")
            s = 1 if field[plus] > field[minus - 1] else -1
            prediction = predict(a, b, before, s if on else 0)
            rival = predict(a, b, before, -s)
            require(
                prediction == (paid, refund) and after == before - abs(paid) + refund,
                "bank",
            )
            totals["compared"] += 1
            totals["silent_loss"] += int(bool(paid))
            totals["reverse_loss"] += int(rival != prediction)
            track["legs"].append((a, b, r, paid, refund, s, before))
            expect = (a + paid, b - refund) if paid >= 0 else (a - refund, b - paid)
            forecast = route(adj, h, plus, minus - 1, *expect)
        else:
            totals["stop"] += 1
        infer(track, totals)
        totals.update(evidence(track))
    return dict(counts=totals, traces=traces, probe=challenge, starts=starts)


def compare(low, high, active):
    out = Counter()
    n, x = low["probe"]
    m, y = high["probe"]
    require(n == m and n > 0 and abs(y - x - 2 * n) < 1e-7, "source strength")
    require(low["starts"] == high["starts"], "different sources")
    if not active:
        # A silent control can report different fields. Paths and inventories
        # must coincide throughout every matched trace, including partial ones.
        for key, track in low["traces"].items():
            other = high["traces"][key]
            require(
                track["path"] == other["path"]
                and [l[:5] + l[6:] for l in track["legs"]]
                == [l[:5] + l[6:] for l in other["legs"]],
                "silent response",
            )
    out["starts"] = len(low["starts"])
    shared = low["traces"].keys() & high["traces"].keys()
    out["ambiguous_birth"] = len(low["starts"]) - len(shared)
    if not active:
        require(low["traces"].keys() == high["traces"].keys(), "silent birth change")
    examples = []
    for key in sorted(shared):
        u = low["traces"][key]
        v = high["traces"][key]
        d = next(
            (k for k, (a, b) in enumerate(zip(u["path"], v["path"])) if a != b), None
        )
        pairs = list(zip(u["legs"], v["legs"]))
        rate = next(
            (k for k, (a, b) in enumerate(pairs) if sum(a[:2]) != sum(b[:2])), None
        )
        effect = next((k for k, (a, b) in enumerate(pairs) if a[3:5] != b[3:5]), None)
        if not pairs:
            out["missing_first"] += 1
            if not active:
                require(d is None, "silent change")
            continue
        if pairs[0][0][:3] != pairs[0][1][:3]:
            require(active, "changed silent birth length")
            out["different_first"] += 1
            continue
        out["both_first"] += 1
        if effect is not None:
            out["changed_exchange"] += 1
            x0, x1 = pairs[effect]
            require(x0[:3] == x1[:3] and x0[5:] != x1[5:], "unexplained")
            out["changed_sign"] += int(x0[5] != x1[5])
            out["same_bank"] += int(x0[6] == x1[6])
        if d is not None or rate is not None:
            require(active and effect is not None, "motion before transaction")
            elapsed = sum(sum(i[:2]) for i, j in pairs[: effect + 1])
            require(
                (d is None or d > elapsed) and (rate is None or rate > effect),
                "premature motion",
            )
            if d is not None:
                out["different_home"] += 1
            if rate is not None:
                out["different_period"] += 1
            if d is not None and rate is not None:
                out["both"] += 1
                if x0[6] == x1[6] and x0[5] != x1[5] and rate == effect + 1:
                    out["direct"] += 1
                    examples.append([key, effect, d, rate, pairs[effect], pairs[rate]])
    return out, examples


def audit(root, panel):
    prior = None
    for hand in ("spindle", "loom"):
        dest = root / hand
        payload = (dest / "manifest.json").read_bytes()
        manifest = json.loads(payload)
        require(
            manifest["kernel"] == PIN
            and manifest["hand"] == hand
            and manifest["law"] == "Unison Pressure",
            "manifest",
        )
        rows = {}
        print(hand, sha256(payload).hexdigest())
        for (name, (level, seed, drive, active)), entry in zip(
            bookings(panel), manifest["releases"], strict=True
        ):
            path = dest / name
            require(
                entry["name"] == name
                and entry["files"]
                == {p.name: sha256(p.read_bytes()).hexdigest() for p in path.iterdir()},
                "archive",
            )
            sample = load(path)
            last = len(sample[0]["faces"]) - 1
            receiver = 0 if hand == "spindle" else last
            info, tab, _, receipt = observer.delivered(
                *sample, who=receiver, corner_bundle=True
            )
            require(
                receipt == entry["receipts"][int(receiver != 0)]
                and sample[0]["seed"] == seed
                and level == sample[0]["level"],
                "wrong receipt",
            )
            record = trace(decode(info, tab), active)
            print(
                name,
                record["counts"]["cycle"],
                record["counts"]["period_change"],
                record["counts"]["one"],
                flush=True,
            )
            rows[seed, drive, active] = record
            del sample, info, tab
        if prior is not None:
            require(prior == rows, "hands")
        prior = rows
    results = {}
    for drive, active in [(0, True), (-1, True), (1, True), (-1, False), (1, False)]:
        counts = Counter()
        for level, seed in PANELS[panel]:
            counts.update(rows[seed, drive, active]["counts"])
        results[f"{drive}_{int(active)}"] = counts
        print(drive, active, dict(counts))
    for on in (True, False):
        total = Counter()
        for level, seed in PANELS[panel]:
            counts, examples = compare(rows[seed, -1, on], rows[seed, 1, on], on)
            print(seed, on, dict(counts), examples[:1])
            total.update(counts)
            results[f"intervention_{seed}_{int(on)}"] = (counts, examples)
            results[f"probe_{seed}_{int(on)}"] = [
                rows[seed, s, on]["probe"] for s in (-1, 1)
            ]
        print(on, total)
    (root / "summary.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    print("Unison Pressure. The final law remains open.")
    audit(Path(sys.argv[1]), sys.argv[2])
