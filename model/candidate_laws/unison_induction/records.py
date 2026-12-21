"""Verify the journal and the dynamic visit order before prediction."""

from hashlib import sha256
import numpy as np
from ..chime import delivery, sphere, memory
from ..unison import candidate, observer, versions
from .forecast import predict
from .slot import Induction


def require(test, description):
    if not test:
        raise ValueError(description)


def mask(code):
    return (code[..., -1] // 3 % 3 == 1) & (code // 27 != code // 3 % 3).any(axis=-1)


def inspect(inbox, carry=False, protocol=None):
    items = sorted(inbox, key=lambda p: p["home"])
    n = len(items)

    def col(k):
        return [p[k] for p in items]

    require(col("home") == list(range(n)) and n >= 20, "missing or duplicate homes")
    level = 0
    while 20 * 4**level < n:
        level += 1
    require(20 * 4**level == n, "wrong sphere size")
    times = items[0]["consent"]
    require(all(f == times for f in col("consent")), "consent")
    T = len(times) - 1
    require(T >= 0 and np.isin(col("opening"), [0, 1, 2]).all(), "invalid opening")
    log = dict(
        initial_loads=col("opening"),
        level=level,
        neighbors=col("neighbors"),
        ballots=col("ballot"),
        faces=col("face"),
        partners=col("peers"),
        passes=T,
    )
    require(log["faces"] == sphere.sphere(log["level"]).tolist(), "wrong sphere")
    require(log["neighbors"] == sphere.adjacency(log["faces"]), "adjacency")
    require(sorted(log["ballots"]) == list(range(n)), "ballots")
    tickets = log["ballots"]
    require(
        log["partners"]
        == [sorted(row, key=tickets.__getitem__, reverse=True) for row in log["neighbors"]],
        "opening visit order",
    )
    edges, areas, slot, _ = memory.chart(log)
    series = {k: np.full((T, len(edges)), np.nan) for k in ("lo", "hi", "close")}
    series["rate"] = np.full((T, len(areas), 4), np.nan)
    for i, p in enumerate(items):
        for k, x in series.items():
            pos = p["face"] if k == "rate" else slot[i]
            require(p[k].shape == x[:, pos].shape and np.isfinite(p[k]).all(), "meter dimensions")
            require(((x[:, pos] == p[k]) | np.isnan(x[:, pos])).all(), "overlap disagreement")
            x[:, pos] = p[k]
    require(all(np.isfinite(x).all() for x in series.values()), "absent meter")
    lab = np.stack(col("lab"), axis=1)
    width = 9 if carry else 6
    visits = log["partners"]
    if protocol is not None:
        width += protocol.columns
        visits = protocol.order(log, candidate.appointments(log))[0]
    require(lab.shape == (T, n, width) and lab.dtype == np.dtype("<i4"), "apparatus columns")
    raw = np.stack(col("codes"))
    require(raw.dtype == np.uint8 and raw.shape == (n, 3 * T), "contact dimensions")
    code = raw.reshape(n, T, 3).transpose(1, 0, 2).astype(int)
    hands = np.stack(col("hand"), axis=1)
    require(hands.dtype == np.dtype("i1") and hands.shape == (T, n), "hand dimensions")
    require(np.sum(hands > 0) <= int(lab[0, :, 4].sum() if T else 0), "extra capture")
    replay = versions.Versions(log, times[0], hands)
    charges = [np.array(log["initial_loads"], int)]
    n_changed = 0
    gains = []
    for t, m in enumerate(lab):
        opening = charges[-1]
        require(np.all((opening >= 0) & (opening <= 2)), "invalid opening")
        require(set([0, 2]) <= set(opening), "service after consent")
        old, partner, new, other = (code[t] // j % 3 for j in (27, 9, 3, 1))
        require((code[t] <= 80).all(), "contact word")
        require(np.array_equal(old[:, 0], opening), "initial charge")
        require(np.array_equal(new[:, :-1], old[:, 1:]), "charge discontinuity")
        require(np.all(new + other == old + partner), "conservation")
        require(np.isin(m[:, 3], [0, 1]).all(), "arrival flag")
        require(np.array_equal(mask(code[t]), hands[t] != 0), "missing measurement")
        require(np.isin(hands[t], [-1, 0, 1]).all(), "invalid hand")
        require(np.isin(m[:, 4], [0, 1] if not t else [-1]).all(), "source setting")
        require(
            np.isin(m[:, 5], [0, 1]).all() and np.array_equal(m[:, 5], lab[0, :, 5]), "gate setting"
        )
        require(np.array_equal(mask(code[t]), m[:, 3] != 0), "trigger")
        if not t:
            require(
                m[:, 4].sum() <= 1 and not np.any((m[:, 4] == 1) & (opening == 1)), "invalid source"
            )

        def request(i, j):
            return bool(
                t
                and m[i, 5]
                and lab[t - 1, i, 1] == j
                and code[t - 1, i, 0] // 27 == 1
                and (code[t - 1, i] // 3 % 3 == 2).all()
            )

        def fast(i, j):
            return (
                request(i, j)
                or request(j, i)
                or bool(
                    t and opening[i] != opening[j] and (hands[t - 1, i] > 0 or hands[t - 1, j] > 0)
                )
            )

        flux = np.zeros(len(edges), int)
        for i, row in enumerate(m[:, :3].tolist()):
            base = visits[i]
            expected = sorted(base, key=lambda j: not fast(i, j))
            if row != expected:
                raise ValueError("priority")
            n_changed += int(row != base)
            for s, j in enumerate(row):
                r = m[j, :3].tolist().index(i)
                if carry:
                    require(
                        m[i, 6 + s] in (-3, 0, 3) and m[i, 6 + s] == -m[j, 6 + r], "carry mismatch"
                    )
                require([old[i, s], new[i, s]] == [partner[j, r], other[j, r]], "mirror record")
                e = slot[i, log["neighbors"][i].index(j)]
                a, b = (series[k][t, e] for k in ("lo", "hi"))
                require(a != b, "tied offers")
                total = old[i, s] + partner[i, s]
                require(new[i, s] == total // 2 + total % 2 * ((a > b) == (i < j)), "comparator")
                if i < j:
                    flux[e] = new[i, s] - old[i, s]
        gains.append(flux)
        charges.append(new[:, -1].copy())
        replay.repair(
            code[t].astype("u1"),
            *(series[k][t] for k in ("lo", "hi", "rate", "close")),
            times[t + 1],
            m
        )
    require(
        [int(0 in v) + 2 * int(2 in v) for v in charges] == times and times[-1] != 3, "stop word"
    )
    require(np.array_equal(replay.root, np.stack(col("root"))), "active commitment")
    return sha256(replay.root.tobytes()).hexdigest(), dict(
        log=log,
        loads=np.array(charges),
        lab=lab,
        changed=n_changed,
        gains=np.array(gains),
        series=series,
        hands=hands,
        codes=code,
    )


def receive(sample, arm, homes=(0, 6)):
    return verify_delivery(sample, Induction, arm, homes)


def verify_delivery(sample, carrier, arm, homes, *, protocol=None):
    """Verify delivered packets given the declared law and experimental arm.

    The label is archive metadata. The seals cover the measurements, so
    identical packets alone cannot distinguish laws with identical readings.
    """
    require(bool(homes), "no receivers")
    log, tape, book = sample
    label = carrier.law + "_" + arm
    require(log["law"] == label and log["schedules_checked"] == 2, "archive parameters")
    require(arm in carrier.charges, "unknown arm")
    packets = list(observer.packets(log, tape, book))
    # All deliveries contain exactly the same addressed packets. Replay
    # their common contents once, then verify each private seal.
    inboxes = [delivery.receive(log, packets, h) for h in homes]
    for inbox, _ in inboxes:
        require(
            [id(p) for p in sorted(inbox, key=lambda p: p["home"])] == list(map(id, packets)),
            "different packets",
        )
    with versions.active_reads(mask):
        active, result = inspect(inboxes[0][0], bool(carrier.carry_columns), protocol)
    T = result["log"]["passes"]
    for h, (inbox, routes) in zip(homes, inboxes, strict=True):
        require(inbox[0]["home"] == h, "recipient address")
        end = T + routes[-1][1]
        require(book["seal"][h] == end + 1 and book["hand"][end, h] == -1, "seal")
        require(np.all(book["hand"][T:end, h] == 0), "delivery sign")
        versions.check_seal(routes, T, h, inbox[0]["root"], active, -1, book["local_root"][h])
    return result


def require_pair(record, *, source=0, vacancy=11, levels=(0,)):
    """Check the one-pair preparation before using the named source's cut or target."""
    opening = record["loads"][0]
    expected = np.ones_like(opening)
    expected[source], expected[vacancy] = 2, 0
    lab = record["lab"]
    require(
        record["log"]["level"] in levels
        and np.array_equal(opening, expected)
        and len(lab)
        and lab[0, source, 4] == 1
        and not lab[:, :, 5].any(),
        "wrong one-pair launch",
    )


def forecast(record, k, q):
    # Bound the forecasting function's input in both directions. No
    # recorded outcomes after the opening of the last comparison.
    graph = {
        key: record["log"][key] for key in ("neighbors", "faces", "level", "partners", "ballots")
    }
    history = record["series"]
    return predict(
        graph,
        record["codes"][:k].copy(),
        record["lab"][:k, :, :3].copy(),
        history["lo"][: k + 1].copy(),
        history["hi"][: k + 1].copy(),
        history["close"][:k].copy(),
        q,
    )


def cut0(sample):
    # Just the launch home's own first two records. No remote readings.
    p = next(observer.packets(*sample))
    require(p["home"] == 0, "requested home")
    delta = int(p["codes"][2] // 3 % 3) - p["opening"]
    return delta - float((p["close"][0] / 2 + (p["lo"][1] + p["hi"][1]) / 4).sum())
