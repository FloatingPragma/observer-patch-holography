"""A placement control with one dipole launch and at most one causal reply."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import candidate, observer, versions
from . import geometry, law, transit

SEED = 4804
EMIT = 77
A = (166, 163)
RELAYS = {
    15: (415, 408),
    62: (589, 588),
    52: (357, 356),
    432: (359, 358),
    445: (633, 632),
}
OUT, BACK = 2**18, 2**20
THRESHOLD = 128
RETURN = 512
RESULT = Path(__file__).with_suffix(".json")


def drives(age, sites, magnitude):
    return ((age + 1, sites[0], magnitude), (age + 1, sites[1], -magnitude))


class Mirror(law.Arc):
    def __init__(self, home=None, send=True):
        launches = ((1, None, law.PULSE),)
        if send:
            launches += drives(EMIT, A, OUT)
        super().__init__(launches)
        self.home_id = home
        self.samples = []
        self.trigger = None

    def commit_rate(self, rate):
        if self.home_id is None or self.trigger is not None:
            return
        sites = RELAYS[self.home_id]
        self.samples.append(float(rate[sites[0]] - rate[sites[1]]))
        n = len(self.samples)
        if n < 3:
            return
        a, b, c = self.samples[-3:]
        if b >= THRESHOLD and b > a and b >= c:
            self.trigger = n
            self.launches += drives(n, sites, BACK)


def run(home=None, send=True):
    meter = Mirror(home, send)
    log, data, book = candidate.simulate(3, SEED, meter=meter)
    versions.audit(log, data, book)
    common, tape, _, receipt = observer.delivered(
        log, data, book, 0, corner_bundle=True
    )
    stamps = [receipt]
    if home is not None:
        relay = observer.delivered(log, data, book, home, corner_bundle=True)[3]
        if relay["active_sha256"] != receipt["active_sha256"]:
            raise ValueError("inconsistent active receipts")
        stamps.append(relay)
    x = tape["rate"]
    shots = [
        [int(i + 1), int(j), float(x[i, j, 3])]
        for i, j in zip(*np.nonzero(x[:, :, 3]), strict=True)
    ]
    sites = (
        list(A) + [site for pair in RELAYS.values() for site in pair]
        if home is None
        else list(A + RELAYS[home])
    )
    record = dict(
        receipts=stamps,
        passes=common["passes"],
        load_digest=common["records_sha256"],
        shots=shots,
        sites=sites,
        rates=x[:, sites, 1].T.tolist(),
    )
    return common["faces"], record


def difference(report, sites):
    ii = [report["sites"].index(i) for i in sites]
    return np.subtract(report["rates"][ii[0]], report["rates"][ii[1]])


def timing(signal, start, threshold):
    result = transit.mark(signal, threshold)
    if result is None:
        return None
    j, offset = result
    return dict(
        write=j,
        observed_by=j + 1,
        peak=float(signal[j - 1]),
        age=j - 0.5 + offset - start,
        half_threshold=transit.mark(signal, threshold / 2)[0],
        twice_threshold=(transit.mark(signal, 2 * threshold) or (None,))[0],
    )


def first_after(signal, start):
    # The previous sample belongs to the pre-turn path and may be used.
    event = transit.mark(signal[start - 1 :], RETURN)
    return event[0] + start - 1 if event else None


def angular(faces, home):
    surface = geometry.chart(faces)
    if not set(A) <= set(faces[0]) or not set(RELAYS[home]) <= set(faces[home]):
        raise ValueError("station mismatch")
    a, b = [surface.xyz[list(s)] for s in (A, RELAYS[home])]

    def unit(v):
        return v / np.linalg.norm(v)

    normal = unit(a[0] - a[1])
    np.testing.assert_allclose(
        b[0] - 2 * normal * (b[0] @ normal), b[1], atol=1e-12, rtol=0
    )

    def sep(x, y):
        return float(np.arccos(np.clip(x @ y, -1, 1)))

    return dict(
        midpoint=sep(unit(a.sum(0)), unit(b.sum(0))),
        aligned=sep(a[0], b[0]),
        crossed=sep(a[0], b[1]),
        sender_width=sep(*a),
        relay_width=sep(*b),
    )


def analyze(faces, home, live, disabled, silent):
    if len({r["load_digest"] for r in [live, disabled, silent]}) != 1:
        raise ValueError("unmatched allocation")
    pair = RELAYS[home]
    raw = difference(live, A)
    baseline = difference(disabled, A)
    receiver = difference(live, pair)
    outgoing = timing(receiver, EMIT, THRESHOLD)
    control = timing(difference(silent, pair), EMIT, THRESHOLD)
    turns = [
        t - 1 for t, site, force in live["shots"] if site == pair[0] and force == BACK
    ]
    expected = (
        []
        if outgoing is None or outgoing["observed_by"] >= live["passes"]
        else [outgoing["observed_by"]]
    )
    if turns != expected:
        raise ValueError("wrong trigger or late reply")
    stats = dict(
        home=home,
        angles=angular(faces, home),
        outbound=outgoing,
        silent_hit=control,
        return_marker=None,
        status="no reply" if not turns else "no return",
    )
    if not turns:
        return stats
    start = turns[0]
    np.testing.assert_array_equal(raw[:start], baseline[:start])
    np.testing.assert_array_equal(receiver[:start], difference(disabled, pair)[:start])
    # The same physical launch occurs in both paths. Difference only after
    # acquisition. The on-line relay never uses a counterfactual record.
    incoming = timing(raw - baseline, start, RETURN)
    # An independent check of the entire reciprocal response. These two
    # differences use the no-reply history for opposite purposes.
    outgoing_trace = difference(disabled, pair) - difference(silent, pair)
    right = (raw - baseline)[start:] / BACK
    left = outgoing_trace[EMIT : EMIT + len(right)] / OUT
    if len(left) == len(right) and len(left):
        stats["reciprocity"] = dict(
            lags=len(right),
            max_error=float(np.max(np.abs(right - left))),
            max_signal=float(np.max(np.abs(left))),
            reversed_error=float(np.max(np.abs(right + left))),
            outgoing_after_subtraction=timing(outgoing_trace, EMIT, THRESHOLD),
        )
    stats.update(
        return_marker=incoming,
        reply_after=start,
        processing=start - EMIT - outgoing["age"],
        uncorrected_home=timing(raw, EMIT, RETURN),
        no_reply_home=timing(baseline, EMIT, RETURN),
        live_after_turn=first_after(raw, start),
        disabled_after_turn=first_after(baseline, start),
    )
    if outgoing["age"] <= 0 or control is not None:
        stats["status"] = "false outbound control"
    elif incoming is not None:
        stats["status"] = "resolved" if incoming["age"] > 0 else "premature return"
        stats["travel"] = outgoing["age"] + incoming["age"]
        stats["elapsed"] = start - EMIT + incoming["age"]
        stats["leg_difference"] = outgoing["age"] - incoming["age"]
    return stats


def compare(rows, slope):
    ref = rows[0]
    if ref["status"] != "resolved":
        return None
    lag = ref["travel"] / 2
    scale = lag / ref["angles"]["midpoint"]
    outputs = {}
    for row in rows[1:]:
        if row["status"] != "resolved":
            continue
        g = row["angles"]
        y = row["travel"] / 2
        row["held_residuals"] = {
            "fixed": y - lag,
            "from_15": y - scale * g["midpoint"],
            **{key: y - slope * g[key] for key in ("midpoint", "aligned", "crossed")},
        }
        for name, value in row["held_residuals"].items():
            outputs.setdefault(name, []).append(value)
    return dict(
        reference=ref["home"],
        fixed=lag,
        from_15=scale,
        prior_scale=slope,
        held_resolved=sum(r["status"] == "resolved" for r in rows[1:]),
        rms={k: float(np.sqrt(np.mean(np.square(v)))) for k, v in outputs.items()},
    )


def audit():
    faces, silent = run(send=False)
    _, disabled = run()
    rows = []
    records = []
    for home in RELAYS:
        sites, live = run(home)
        if faces != sites:
            raise ValueError("changed enrollment")
        records.append(live)
        outcome = analyze(faces, home, live, disabled, silent)
        rows.append(outcome)
        print(home, outcome["status"], outcome.get("travel"), flush=True)
    old = transit.RESULT.read_bytes()
    slope = json.loads(old)["angular_slope"]
    return dict(
        seed=SEED,
        calibration_sha256=sha256(old).hexdigest(),
        scores=compare(rows, slope),
        timing=rows,
        silent=silent,
        disabled=disabled,
        live=records,
    )


if __name__ == "__main__":
    from ..diamonds.compare import verify

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = audit()
    if parser.parse_args().write:
        RESULT.write_text(
            json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n"
        )
    else:
        verify(json.loads(RESULT.read_text()), data)
    print(data["scores"])
