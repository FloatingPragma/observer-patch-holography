"""Read the two clocks independently, then audit the conditional sign screens.

    python -m model.candidate_laws.unison_thread.paired_clock.audit ../runs/thread-clock-161

No synthetic detector outcomes. The two seed streams are used only to
audit custody, never to select a measured answer or predict its odds.
"""

from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

from ...chime import sphere, ports
from ...unison_loom import connection as field, reader
from ...unison_spindle import law as spindle
from .. import law, run

HERE = Path(__file__).parent
LEVELS = (2, 3)
ARMS = ("pp", "pm")
END = 67
RATES = np.array([1.0, 0.0, 0.8, 2.0, np.sqrt(2)])
ANGLES = np.pi / 6
PAD = 1e-7
LIMIT = np.log(3200)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def received(root, key, meta):
    dest = root / key
    if meta["files"] != {f: digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("broken archive")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as fp, np.load(dest / "versions.npz") as fb:
        stream, book = dict(fp), dict(fb)
    level = int(key[1])
    if (log["level"], log["seed"], log["passes"], log["strict_repairs"]) != (
        level,
        1610001 + 1000 * level,
        meta["writes"],
        meta["strict"],
    ) or log["passes"] <= END:
        raise ValueError("incomplete repair")
    law.audit(log, stream, book)
    for h, ref in zip((0, len(log["faces"]) - 1, 3, 2), meta["seals"], strict=True):
        data = law.deliver(log, stream, book, h)
        info, tape, signs, receipt = data
        if receipt != ref or receipt["receiver"] != h or "seed" in info:
            raise ValueError("unexpected delivery")
        if h == 0:
            master = data
            continue
        if info != master[0]:
            raise ValueError("different journals")
        np.testing.assert_array_equal(signs, master[2], strict=True)
        for col in tape:
            np.testing.assert_array_equal(tape[col], master[1][col], strict=True)
    return master[:3]


def configuration(level, arm, mesh):
    # Build both cuts as a parity test on the ancestors of the two homes.
    n = mesh.n
    old = sphere.sphere(0)
    face = old[np.arange(n) // 4**level]
    peers = [set() for _ in range(n)]
    cuts = np.zeros(n, dtype=int)
    inside = set()
    outside = set()
    for i, j in mesh.pair:
        peers[i].add(j)
        peers[j].add(i)
        for pole, sgn in zip((0, 3), (1, 1 if arm == "pp" else -1)):
            if (pole in face[i]) == (pole in face[j]):
                continue
            x, y = (i, j) if pole in face[i] else (j, i)
            inside.add(x)
            outside.add(y)
            cuts[x], cuts[y] = sgn, -sgn
    classes = [outside, inside]
    blocked = set()

    def use(h):
        blocked.add(h)
        blocked.update(peers[h])

    for h in inside | outside:
        use(h)
    vacancy = max(set(range(n)) - blocked)
    use(vacancy)
    paths = []
    for h in [3, *range(n)]:
        choices = sorted(peers[h] - blocked)
        if h in blocked or len(choices) < 2:
            continue
        a, b = choices[:2] if paths else (0, 2)
        if not {a, b} <= set(choices):
            raise ValueError("ineligible launch")
        if a in peers[b]:
            raise ValueError("unexpected direct contact")
        paths.append((a, h, b))
        for j in paths[-1]:
            use(j)
    if paths[0] != (0, 3, 2):
        raise ValueError("wrong first trip")
    initial = 1 - cuts
    initial[vacancy] = 0
    for a, _, _ in paths:
        initial[a] = 2
    return classes, vacancy, initial, paths


def observed(words, lab, paths, vacancy, initial):
    # Identify *every* exchange by literal paired ternary words, with
    # no load change permitted between the two ends of a hold.
    np.testing.assert_array_equal(words[0, :, 0] // 27, initial)
    if not np.all(words[:END, vacancy, :] == 10):
        raise ValueError("vacancy moved")
    rows = []
    for i, (a, m, b) in enumerate(paths):
        hops = []
        for h in (a, m, b):
            for t, pos in np.argwhere(words[:END, h, :] == 68):
                k = int(lab[t, h, pos])
                if k not in (a, m, b):
                    raise ValueError("lost path")
                at = lab[t, k].tolist().index(h)
                if words[t, k, at] != 52:
                    raise ValueError("not a double")
                hops.append((int(t) + 1, h, k))
        if len(hops) != 32:
            raise ValueError("different number of transfers")
        timeline = sorted(hops)
        if timeline[0][0] != 2 or timeline[-1][0] != 67:
            raise ValueError("incomplete panel")
        previous = 1
        for trip in range(8):
            block = timeline[4 * trip : 4 * trip + 4]
            if [(j, k) for _, j, k in block] != [(a, m), (m, b), (b, m), (m, a)]:
                raise ValueError("ambiguous direction")
            d, r, s, u = [x[0] for x in block]
            lag, wait = r - d, s - r
            code = (trip + i) % 8
            if (d, lag, u - s, wait) != (
                previous + 1,
                1 + code // 4,
                1 + code // 4,
                (1, 3, 5, 8)[code % 4],
            ):
                raise ValueError("different observed delays")
            previous = u
            for role, (j, k, t0, t1) in enumerate(((a, m, d, u), (m, b, r, s))):
                start = lab[t0 - 1, j].tolist().index(k)
                end = lab[t1 - 1, j].tolist().index(k)
                receive = lab[t1 - 1, k].tolist().index(j)
                if (
                    words[t0 - 1, j, start] != 68
                    or words[t1 - 1, j, end] != 52
                    or words[t1 - 1, k, receive] != 68
                ):
                    raise ValueError("wrong hand motion")
                # Across the whole path all other neighbors are single.
                # From release to crossing only 40 is legal at the sender,
                # except for seeing a stationary double on the other end.
                c = words[:, j].ravel()[3 * (t0 - 1) + start + 1 : 3 * (t1 - 1) + end]
                after = words[t1 - 1, k, receive + 1 :]
                if not np.isin(c, [40, 50]).all() or not np.isin(after, [40, 50]).all():
                    raise ValueError("intervening exchange")
                rows.append([role, i, j, k, t0, t1, lag, wait])
    if len({(r[3], r[5]) for r in rows}) != len(rows):
        raise ValueError("repeated answer")
    return np.array(rows)


def slots(lab, pairs):
    # Recover a legal layering from the endpoint schedules alone.
    a, b = pairs.T
    i = (lab[a] == b[:, None]).argmax(1)
    j = (lab[b] == a[:, None]).argmax(1)
    p = np.zeros(len(lab), int)
    while np.any(p < 3):
        e = np.flatnonzero((p[a] == i) & (p[b] == j))
        if not len(e):
            raise ValueError("cyclic contact order")
        yield e, a[e], b[e], i[e]
        p[pairs[e].ravel()] += 1


def direct(info, tape, words, layout):
    # Compute *all* marked readings jointly by evolving all measured
    # contacts and applying the actual reset mask, with no path rows.
    mesh = field.Mesh(info)
    np.testing.assert_array_equal(layout.pair, mesh.ends)
    n = len(info["faces"])
    hand = np.zeros((n, len(RATES), 5, 1), complex)
    init = np.array([1, 0, 0, 1, 0], complex)[:, None] / np.sqrt(2)
    hand[:] = init
    step = np.stack([expm(-1j * ANGLES * rate * spindle.G) for rate in RATES])
    links = None
    values = {}
    a, b = mesh.ends.T
    for t in range(END):
        w, lab = words[t], tape["lab"][t]
        angle = (tape["lo"][t] - tape["hi"][t]) / np.sqrt(12)
        pulse = reader.pulses(ports.H[layout.port], angle)
        if links is None:
            links = pulse
            costs = np.zeros_like(pulse)
        hand = step @ hand
        for e, i, j, k in slots(lab, mesh.ends):
            x = pulse[e, None] @ hand[i]
            y = field.adj(pulse[e, None]) @ hand[j]
            swap = np.isin(w[i, k], (12, 28, 52, 68))
            hand[i], hand[j] = x, y
            z = links[e[swap], None]
            hand[i[swap]] = field.adj(z) @ y[swap]
            hand[j[swap]] = z @ x[swap]
        # Read every changed single in ascending home order.
        ask = ((w // 27 != w // 3 % 3).any(1)) & (w[:, 2] // 3 % 3 == 1)
        for h in np.flatnonzero(ask):
            values[t + 1, h] = (
                hand[h, :, [0, 3], 0].T
                * np.array([1, -1j if h % 2 else 1])
                / np.sqrt(2)
            )
        hand[ask] = init
        upper = w[b, (lab[b] == a[:, None]).argmax(1)]
        flux = upper // 27 - upper // 3 % 3
        links, costs = mesh.step(links, costs, flux)
    return values


def programmed(paths, vacancy, mesh):
    # Generate the held location of every double after each write.
    holder = np.zeros((END, mesh.n), bool)
    for i, (a, m, b) in enumerate(paths):
        itinerary = [a]
        for j in range(8):
            cycle = (i + j) % 8
            leg = 1 + cycle // 4
            wait = (1, 3, 5, 8)[cycle % 4]
            itinerary += [m] * leg + [b] * wait + [m] * leg + [a]
        holder[np.arange(END), itinerary] = True
    a, b = mesh.pair.T
    prior = np.vstack((holder[:1], holder[:-1]))
    aimed = np.zeros((END, len(a)), int)
    # Post-contact holder wins against a departing holder.
    for h in (prior, holder):
        aimed[h[:, a]] = 1
        aimed[h[:, b]] = -1
    aimed[:, a == vacancy] = -1
    aimed[:, b == vacancy] = 1
    return aimed


def custody(level, classes, layout, paths, vacancy, info, tape, words):
    g = np.random.default_rng(1610001 + 1000 * level)
    g.integers(7, size=layout.n)
    random = g.permutation(layout.n)
    rank = sorted(
        range(layout.n),
        key=lambda h: (
            2 if h in classes[0] else 1 if h in classes[1] else 0,
            random[h],
        ),
    )
    np.testing.assert_array_equal(np.argsort(info["ballots"]), rank)
    orders = programmed(paths, vacancy, layout)
    extra = 0
    last = np.zeros(len(layout.pair))
    a, b = layout.pair.T
    error = 0.0
    for t in range(info["passes"]):
        draw = g.normal(size=(2, len(a))) * np.sqrt(6)
        g.normal(size=(layout.corners, 4))
        noise = g.normal(size=len(a)) * np.sqrt(3)
        if t < END:
            aim = orders[t]
            e = np.flatnonzero(aim)
            high = np.maximum(*draw[:, e])
            low = np.minimum(*draw[:, e])
            draw[:, e] = np.where(aim[e] > 0, [high, low], [low, high])
            w = words[t, a, (tape["lab"][t, a] == b[:, None]).argmax(1)]
            extra += int(np.count_nonzero(w[e] == 40))
        observed = np.array([tape[k][t] for k in ("lo", "hi")])
        error = max(error, float(np.max(abs(observed - last - draw))))
        last = tape["close"][t] - noise
    if error > 1e-10:
        raise ValueError("wrong common error or assigned pulse")
    return dict(
        sorted_pairs=int(np.count_nonzero(orders)),
        including_single_single=extra,
        max_offer_error=error,
    )


def signs_at(level, signs, words, records, rows):
    mask = law.trigger(words[:END])
    np.testing.assert_array_equal(signs[:END] != 0, mask)
    draws = np.zeros(mask.shape)
    draws[mask] = np.random.default_rng([1610001 + 1000 * level, 638]).random(
        mask.sum()
    )
    margins = []
    for t, h in np.argwhere(mask):
        prob = abs(records[t + 1, h][0].sum()) ** 2
        margins.append(abs(prob - draws[t, h]))
        if (prob > draws[t, h]) != (signs[t, h] > 0):
            raise ValueError("native answer differs", t, h)
    return int(mask.sum()), float(min(margins)), draws[rows[:, 5] - 1, rows[:, 3]]


def parts(coeff, n, rate):
    z = np.exp(-1j * ANGLES * np.broadcast_to(rate, (len(n),)))
    left = np.polynomial.polynomial.polyval(z, coeff[:, :-1].T, tensor=False)
    right = coeff[:, -1] * np.exp(-1j * ANGLES * spindle.RATIO * n * rate)
    return np.column_stack((left, right))


def one(root, key, book, recorded, lock):
    info, tape, signs = received(root, key, book)
    level = info["level"]
    layout = reader.layout(info)
    classes, vacancy, initial, paths = configuration(level, key[-2:], layout)
    w = sphere._codes(info).reshape(layout.n, -1, 3).transpose(1, 0, 2).astype(int)
    rows = observed(w, tape["lab"], paths, vacancy, initial)
    guard = custody(level, classes, layout, paths, vacancy, info, tape, w)
    values = direct(info, tape, w, layout)
    recorded_phase = np.stack([values[u, h] for h, u in rows[:, [3, 5]]])
    path = HERE / "forecast" / (key + ".npz")
    if (
        digest(path) != lock["file"]
        or lock["answers"] != len(rows)
        or lock["error"] > PAD
    ):
        raise ValueError("forecast lock")
    with np.load(path) as files:
        np.testing.assert_array_equal(rows, files["rows"])
        coeff = files["coeff"]
    n = rows[:, 5] - rows[:, 4]
    model = np.stack([parts(coeff, n, r) for r in RATES], axis=1)
    delta = np.max(2 * np.sum(abs(recorded_phase - model), axis=-1))
    if not np.isfinite(delta) or delta > PAD:
        raise ValueError("different calibration", delta)
    events, margin, draws = signs_at(level, signs, w, values, rows)
    y = signs[rows[:, 5] - 1, rows[:, 3]]
    if "".join("+" if h > 0 else "-" for h in y) != recorded:
        raise ValueError("answer changed")
    first = rows[:2]
    out = dict(
        whole_writes=info["passes"],
        routes=len(paths),
        detectors=len(rows),
        draws_checked=events,
        minimum_draw_gap=margin,
        first_drsu=[
            int(first[0, 4]),
            int(first[1, 4]),
            int(first[1, 5]),
            int(first[0, 5]),
        ],
        max_phase_uniform_error=float(delta),
        **guard,
    )
    return out, (rows, coeff, y, draws, recorded_phase)


def likelihood(p, y, direction):
    x = np.where(y > 0, p, 1 - p)
    return float(np.log(x + direction * PAD).sum())


def phase(c, n, y, rate):
    # Search every sampled local maximum of the scalar periodic profile.
    # This checks attainable values, not the original arc bound by itself.
    a, b = parts(c, n, rate).T

    def f(phi):
        return likelihood(abs(a + b * np.exp(1j * phi)) ** 2, y, 1)

    m = 4096
    step = 2 * np.pi / m
    grid = np.array([f(i * step) for i in range(m)])
    peaks = np.flatnonzero((grid >= np.roll(grid, 1)) & (grid >= np.roll(grid, -1)))
    return max(
        -minimize_scalar(
            lambda x: -f(x),
            bounds=((i - 1) * step, (i + 1) * step),
            method="bounded",
            options={"xatol": 1e-12},
        ).fun
        for i in peaks
    )


def envelope(c, n, y, limit, duration):
    """Bound p''/2 using every frequency difference, including both endpoints."""
    m = 4000
    half = limit / (2 * m)
    grid = (np.arange(m) * 2 + 1) * half
    nominal = likelihood(abs(parts(c, n, 1).sum(1)) ** 2, y, -1)
    bound = np.zeros(m)
    for d in np.unique(n):
        inds = np.flatnonzero(n == d)
        freq = ANGLES * np.r_[np.arange(d + 1), spindle.RATIO * d]
        if duration:
            freq /= d
        # On any cell, the Taylor remainder after linear order is at
        # most h^2 times sum_{j<k} |c_j c_k| (omega_j-omega_k)^2.
        delta = np.triu((freq[:, None] - freq[None, :]) ** 2, 1)
        basis = np.exp(-1j * grid[:, None] * freq)
        for j in range(0, len(inds), 64):
            s = inds[j : j + 64]
            sub = c[s][:, np.r_[0 : d + 1, -1]]
            if np.any(c[s, d + 1 : -1] != 0):
                raise ValueError("wrong polynomial support")
            cap = ((abs(sub) @ delta) * abs(sub)).sum(1)
            value = basis @ sub.T
            gradient = (basis @ (-1j * freq[:, None] * sub.T)) * value.conj()
            p = abs(value) ** 2
            obs = np.where(y[s] > 0, p, 1 - p)
            upper = obs + PAD + 2 * half * abs(gradient.real) + half**2 * cap
            bound += np.log(np.minimum(upper, 1.0)).sum(1)
    return grid, nominal - bound - 1e-7


def profile(items, ref):
    rows, c, y, draws, values = items
    result = {}
    for role, r in enumerate(("A", "M")):
        take = rows[:, 0] == role
        n = rows[take, 5] - rows[take, 4]
        z = c[take]
        signs = y[take]
        observed = ref[r]
        p = abs(values[take, 0].sum(1)) ** 2
        if int(sum(signs == 1)) != observed["positive"] or len(p) != observed["total"]:
            raise ValueError("wrong totals")
        np.testing.assert_allclose(sum(p), observed["expect"], rtol=0, atol=1e-6)
        base = likelihood(abs(parts(z, n, 1).sum(1)) ** 2, signs, -1)
        grid, lower = envelope(z, n, signs, 2, False)
        outside = np.ones(len(grid), bool)
        for i, j in observed["rate"]:
            outside &= (grid < i) | (grid > j)
        if lower[outside].min() <= LIMIT:
            raise ValueError("unverified rate exclusion")
        phi = {}
        for rate in (0.0, 0.8):
            attained = base - phase(z, n, signs, rate)
            reported = observed["phase_log"][str(rate)]
            if not reported - 1e-8 <= attained <= reported + 1.1e-5:
                raise ValueError("phase profile", attained, reported)
            phi[str(rate)] = float(attained)
        result[r] = dict(
            min_log_outside_reported=float(lower[outside].min()),
            phase_log_witnesses=phi,
        )
        if role == 0:
            checks = []
            for w in (1, 3, 5, 8):
                group = rows[take, 7] == w
                _, bound = envelope(z[group], n[group], signs[group], 2 * (w + 4), True)
                checks.append(float(bound.min()))
            if sum(checks) < ref["common_duration"]["log_lower"] - 1e-6 or (
                sum(checks) > LIMIT
            ) != (ref["common_duration"]["log_lower"] > LIMIT):
                raise ValueError("unconfirmed common duration")
            result["common_log_lower"] = sum(checks)
    return result


def report(root):
    fp = HERE / "forecast"
    manifest = json.loads((root / "manifest.json").read_bytes())
    lock = json.loads((fp / "lock.json").read_bytes())
    signs = json.loads((HERE / "signs.json").read_bytes())
    results = json.loads((HERE / "results.json").read_bytes())
    if (
        digest(root / "manifest.json") != lock["manifest"]
        or digest(fp / "manifest.json") != lock["manifest"]
        or digest(HERE / "PLAN.md") != manifest["plan"]
        or manifest["kernel"] != run.KERNEL_HASH
        or manifest["collider"] != run.booking.KERNEL
        or signs["lock"] != digest(fp / "lock.json")
        or results["answers"] != digest(HERE / "signs.json")
        or abs(results["cut"] - LIMIT) > 1e-12
    ):
        raise ValueError("different calibration")
    summaries = {}
    shared = {}
    for level in LEVELS:
        records = []
        for arm in ARMS:
            key = f"L{level}-{arm}"
            stats, items = one(
                root,
                key,
                manifest["cases"][key],
                signs["signs"][key],
                lock["cases"][key],
            )
            records.append(items)
            summaries[key] = dict(**stats, **profile(items, results["panels"][key]))
        a, b = records
        for k in (0, 2, 3):
            np.testing.assert_array_equal(a[k], b[k])
        shared[f"L{level}"] = dict(
            same_draw_addresses_and_answers=len(a[0]),
            max_probability_difference=float(
                np.max(abs(abs(a[4][:, 0].sum(1)) ** 2 - abs(b[4][:, 0].sum(1)) ** 2))
            ),
        )
    return dict(
        manifest=lock["manifest"],
        results=digest(HERE / "results.json"),
        rates=RATES.tolist(),
        panels=summaries,
        paired=shared,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1, allow_nan=False))
