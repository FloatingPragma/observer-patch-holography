"""Time each request at A before comparing it with the independent B journal."""

import json
from math import log
import numpy as np

from . import run as r


def check(test, name):
    if not test:
        raise ValueError(name)


def inputs(a, i, stop):
    # Only local records. Reorder each triple into comparison order.
    labels = a["lab"][:stop, (r.A, r.B)[i]]
    order = (labels[:, :, None] == np.asarray(r.PEERS[i])).argmax(-1)

    def local(name):
        return np.take_along_axis(a[name][:stop, i], order, axis=-1)

    return labels, a["word"][:stop, (r.A, r.B)[i]], local("lo"), local("hi")


def marks(labels, words, lo, hi, peers):
    """Observe local signed transfers and the order of two pulse magnitudes."""
    for t, (lab, word, x, y) in enumerate(zip(labels, words, lo, hi, strict=True), 1):
        before, after = word // 27, word // 3 % 3
        pos = np.flatnonzero(before != after)
        check(len(pos) <= 1 and set(lab) == set(peers), "local slots")
        magnitude = dict(zip(lab, abs(x - y), strict=True))
        u, v = magnitude[peers[0]], magnitude[peers[1]]
        check(u != v, "key tie")
        enter = exit_peer = None
        if len(pos):
            j = pos[0]
            if before[j] == 1:
                enter = int(lab[j])
            else:
                exit_peer = int(lab[j])
        yield t, 1 if u > v else -1, enter, exit_peer


def sender(local, threshold):
    """No addressing outside the home, no B markers, no future decisions."""
    pending = None
    x = None
    reports = []
    retry = False
    for t, bit, arrival, departure in marks(*local, r.PEERS[0]):
        if t == 2:
            x = bit
        if departure is not None:
            check(departure == (16 if x == 1 else 3), "wrong launch")
            if pending is None:
                pending = dict(start=t, x=x, retries=0)
            else:
                check(retry, "already in flight")
                pending["retries"] += 1
            retry = False
        if arrival is not None:
            check(pending is not None, "unsolicited")
            if arrival != 4:
                check(arrival == (16 if x == 1 else 3), "wrong reflection")
                retry = True
                continue
            elapsed = t - pending["start"]
            reports.append(
                dict(
                    **pending,
                    stop=t,
                    duration=elapsed,
                    guess=x if elapsed <= threshold else -x,
                )
            )
            x = bit
            pending = None
    return reports, pending


def responder(local):
    records = []
    for t, bit, arrival, departure in marks(*local, r.PEERS[1]):
        if arrival is not None:
            if arrival == 7:
                records[-1]["retries"] += 1
            else:
                records.append(
                    dict(
                        receive=t,
                        x=1 if arrival == 9 else -1,
                        k=bit,
                        retries=0,
                        send=None,
                    )
                )
        if departure is not None:
            check(departure == 7 and records, "false response")
            if records[-1]["send"] is None:
                records[-1]["send"] = t
    return records


def verify(a, n, c, setting, *, source=0):
    mesh, ids, _, _, ends = r.chart()
    seed, q, mode = setting
    lab, word = a["lab"], a["word"].astype(int)
    check(
        lab.shape == word.shape == (n, 80, 3) and word.min() >= 0 and word.max() <= 80,
        "tape",
    )
    edge = ids[np.arange(80)[None, :, None], lab]
    check(edge.min() >= 0 and np.all(np.diff(np.sort(edge), axis=-1) > 0), "incidence")
    old, peer, new, other = [word // j % 3 for j in (27, 9, 3, 1)]
    initial = np.ones(80, int)
    initial[[r.A, r.R]] += [q, -q]
    initial[[8, 12]] += [-source, source]
    np.testing.assert_array_equal(old[0, :, 0], initial)
    np.testing.assert_array_equal(old[1:, :, 0], new[:-1, :, -1])
    np.testing.assert_array_equal(old[:, :, 1:], new[:, :, :-1])
    np.testing.assert_array_equal(old + peer, new + other)
    np.testing.assert_array_equal(abs(a["hand"]), r.s.law.trigger(word))
    low, high = mesh.pair.T

    def side(h, g):
        where = (lab[:, h] == g[:, None]).argmax(axis=-1)
        return word[np.arange(n)[:, None], h, where]

    f = side(low, high)
    x, y, z, w = [f // j % 3 for j in (27, 9, 3, 1)]
    np.testing.assert_array_equal(side(high, low), 27 * y + 9 * x + 3 * w + z)
    win = np.unpackbits(a["winner"], axis=-1).astype(bool)
    np.testing.assert_array_equal(z, (x + y + win) // 2)
    np.testing.assert_array_equal(win[:, ends], a["lo"] > a["hi"])
    check(
        np.all(np.isfinite(a["lo"] - a["hi"])) and np.all(a["lo"] != a["hi"]), "meter"
    )
    # Audit the substrate over each full write, including unobserved retries.
    positions = new[:c, :, -1] - 1
    check(
        np.all(positions[:, r.R] == -q)
        and np.all(np.count_nonzero(positions, axis=1) == 2),
        "isolation",
    )
    check(np.all(new[-1, :, -1] == 1), "unsettled")
    cancellations = (x[:c] != z[:c]) & ((x[:c] + y[:c]) % 2 == 0)
    expected = np.zeros_like(cancellations)
    expected[0, ids[8, 12]] = bool(source)
    np.testing.assert_array_equal(cancellations, expected)
    nodes = set(sum(r.ROUTES, ()))
    outside = list(set(range(80)) - nodes - {r.R})
    if source:
        np.testing.assert_array_equal(lab[0, [8, 12], 0], [12, 8])
    check(np.all(new[:c, outside] == 1), "escaped")
    flips = np.unpackbits(a["mask"], axis=-1).astype(bool)
    check(flips.shape == (c, 120), "mask")
    if mode not in ("forward", "guard"):
        check(not np.any(flips[:, list(r.chart()[3])]), "conditioned an interior")
    return (x[:c] != z[:c]).sum(axis=1)


def score(hit):
    return dict(
        correct=sum(hit), count=len(hit), log_e=sum(log(1.5 if v else 0.5) for v in hit)
    )


def spread(values):
    if not values:
        return None
    lo, hi = min(values), max(values)
    return dict(
        n=len(values),
        minimum=lo,
        median=float(np.median(values)),
        maximum=hi,
        error_after_two=max(0, (hi - lo) / 2 - 2),
    )


def one(a, c, n, setting):
    _, q, mode = setting
    wait, cap = r.limits(setting)
    # The sender's complete output is frozen before seeing a responder report.
    forecasts, tail = sender(inputs(a, 0, c), wait)
    actual = responder(inputs(a, 1, c))
    moves = verify(a, n, c, setting)
    check((c == cap or len(forecasts) == r.COUNT) and c < n, "stop")
    check(
        len(forecasts) <= len(actual) <= len(forecasts) + int(tail is not None),
        "missing response",
    )
    obs = []
    for i, (y, b) in enumerate(zip(forecasts, actual)):
        check(y["x"] == b["x"] and b["send"] is not None, "challenge")
        hold = b["send"] - b["receive"] - 1
        check(
            hold == (wait if y["x"] != b["k"] and mode != "prompt" else 0), "wrong hold"
        )
        start, stop = y["start"], y["stop"]
        check(
            start == (3 if i == 0 else forecasts[i - 1]["stop"] + 1)
            and start <= b["receive"] < b["send"] <= stop,
            "chronology",
        )
        adjusted = y["duration"] - hold
        steps = int(moves[start - 1 : stop].sum())
        check(adjusted >= 1 and steps >= 11 and steps % 2 == 1, "path")
        if mode == "forward":
            # Retain violations of the registered forecast. Check the corrected
            # accounting separately after reading the two endpoint retries.
            bounce = y["retries"] + b["retries"]
            check(
                steps == 11 + 2 * bounce and 1 <= adjusted - 2 * bounce <= 10,
                "retry accounting",
            )
        obs.append(
            dict(
                **y,
                reply=b,
                adjusted=adjusted,
                steps=steps,
                outward=b["receive"] - start,
                inward=stop - b["send"],
            )
        )
    check(mode != "forward" or len(obs) == r.COUNT, "incomplete forward")
    return dict(
        writes=n,
        controlled=c,
        charge=q,
        mode=mode,
        key=score([o["guess"] == o["reply"]["k"] for o in obs]),
        without_request=score(
            [(1 if o["duration"] <= wait else -1) == o["reply"]["k"] for o in obs]
        ),
        late_after_hold_subtraction=sum(o["adjusted"] > wait for o in obs),
        forward_control=(
            dict(
                over_ten=sum(o["adjusted"] > 10 for o in obs),
                wrong=sum(o["guess"] != o["reply"]["k"] for o in obs),
                without_retry_time=spread(
                    [
                        o["adjusted"] - 2 * (o["retries"] + o["reply"]["retries"])
                        for o in obs
                    ]
                ),
            )
            if mode == "forward"
            else None
        ),
        a_retries=sum(o["retries"] for o in obs),
        b_retries=sum(o["reply"]["retries"] for o in obs),
        timing={
            field: spread([o[field] for o in obs])
            for field in ("duration", "adjusted", "outward", "inward", "steps")
        },
        by_request={
            str(x): spread([o["adjusted"] for o in obs if o["x"] == x]) for x in (-1, 1)
        },
        pending=tail,
        late=actual[len(obs) :],
        cycles=obs,
    )


def packets(view, book=r.BOOK, pin=None):
    pin = r.pin() if pin is None else pin
    meta = json.loads((view / "manifest.json").read_bytes())
    check(
        list(meta["cases"]) == list(book)
        and all(meta[k] == v for k, v in pin.items() if k != "numpy"),
        "registration",
    )
    for key, setting in book.items():
        row = meta["cases"][key]
        stamps = row["seals"]
        path = view / (key + ".npz")
        check(
            tuple(row["setting"]) == setting
            and row["strict"] == 1
            and r.s.digest(path) == row["file"]
            and len(row["full"]) == 64
            and [x["receiver"] for x in stamps] == [0, 79, 6]
            and len({x["active_sha256"] for x in stamps}) == 1
            and all(x["last_repair"] == row["writes"] < x["seal"] for x in stamps),
            "receipts",
        )
        with np.load(path) as z:
            yield key, dict(z), row["controlled"], row["writes"], setting


def report(view=r.VIEW):
    return {k: one(*args) for k, *args in packets(view)}


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
