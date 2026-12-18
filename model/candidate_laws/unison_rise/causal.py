"""Orders on verified public Rise commitments and specific pulse services."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ..unison import observer
from ..unison.round_screen import geometry, radar
from . import exchange, probe, receive, trips

OUTPUT = Path(__file__).with_suffix(".json")


def _sha(a):
    return sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def _graph(neighbours):
    n = len(neighbours)
    cols = np.asarray(neighbours)
    if cols.shape != (n, 3) or any(len(set(row)) != 3 for row in neighbours):
        raise ValueError("expected three distinct neighbours")
    g = csr_matrix(
        (np.ones(cols.size), (np.repeat(np.arange(n), 3), cols.ravel())), shape=(n, n)
    )
    if np.any(g.diagonal()) or (g != g.T).nnz:
        raise ValueError("nonreciprocal prefix graph")
    return g


def distances(neighbours, flood=False):
    graph = _graph(neighbours)
    if not flood:
        d = shortest_path(graph, directed=False, unweighted=True, method="D")
        if not np.isfinite(d).all():
            raise ValueError("disconnected prefix graph")
        return d.astype("<i2")
    # Independent all-origin prefix recurrence, at most one link on each append.
    n = len(neighbours)
    d = np.full((n, n), n, dtype="<i2")
    np.fill_diagonal(d, 0)
    step = 0
    while d.max() == n:
        step += 1
        seen = graph @ (d < step) > 0
        new = (d == n) & seen
        if not new.any():
            raise ValueError("disconnected prefix graph")
        d[new] = step
    return d


def summary(d, passes, first=0):
    """Count strict comparable pairs once. first=1 omits the opening commits."""
    n, length = len(d), passes + 1 - first
    vertices = n * length
    all_pairs = vertices * (vertices - 1) // 2
    histogram = np.bincount(d.ravel()).astype(np.int64)
    windows = np.maximum(length - np.maximum(np.arange(len(histogram)), 1), 0)
    pairs = int(histogram @ (windows * (windows + 1) // 2))
    return {
        "vertices": vertices,
        "prefix_edges": 4 * n * (length - 1),
        "comparable": pairs,
        "incomparable": all_pairs - pairs,
        "all_pairs": all_pairs,
        "service_barrier_comparable": n**2 * length * (length - 1) // 2,
        "service_barrier_incomparable": length * n * (n - 1) // 2,
    }


def extra_pairs(d, passes, links):
    """Strict new pairs per shortcut, specific to four-hop endpoints and lag three."""
    if len(set(links)) != len(links):
        raise ValueError("repeated service")
    result = []
    for a, t, b, u in links:
        if {a, b} != {0, 15} or d[a, b] != 4 or u - t != 3 or not 0 <= t < u <= passes:
            raise ValueError("requires the measured four-to-three shortcut")
        before = d[:, a, None]
        after = d[None, b, :]
        new = (d == before + 4 + after) & (before <= t) & (u + after <= passes)
        result.append(int(new.sum()))
    return result


def _independent_relay(name):
    """Retain the relay's own delivered packets in addition to its checked digest."""
    folder = receive.ROOT / name
    base = receive.ROOT / ("quiet" if name == "panel" else "early")
    if name in exchange.CONFIG:
        base = folder
    with np.load(folder / "lab.npz", allow_pickle=False) as f:
        book = dict(f)
    with np.load(base / "field.npz", allow_pickle=False) as f:
        data = dict(f, lab=book.pop("lab"))
    log = json.loads((folder / "home.json").read_text())
    return observer.delivered(log, data, book, 15, corner_bundle=True)


def _compare(log, tape, hands, lab, other):
    record, field, signs, extra = other
    if record != log or set(field) != set(tape):
        raise ValueError("different delivered commitments")
    for x, y in [(hands, signs), (lab, extra), *((tape[k], field[k]) for k in tape)]:
        if x.shape != y.shape or x.dtype != y.dtype or x.tobytes() != y.tobytes():
            raise ValueError("different delivered columns")


def pulse_paths(log):
    """Response on the signed dipole at lag 1, 2, 3, with the Arc stencil."""
    face = log["faces"]
    a = face[0][1:]
    b = face[15][:2]
    surface = geometry.chart(face)
    stencil, _, _ = probe._stencil(surface)
    src = np.zeros(len(surface.area))
    src[a] = [1, -1]
    first = src
    second = stencil @ first - first
    third = stencil @ second - first
    legs = []
    for u in a:
        for v in b:
            left = set(stencil[u].indices)
            right = set(stencil[v].indices)
            common = sorted(map(int, left & right))
            if u == v or u in right or not common:
                raise ValueError("expected exactly two corner steps")
            for m in common:
                sign = 1 if a.index(u) == b.index(v) else -1
                legs.append([u, m, v, float(sign * stencil[v, m] * stencil[m, u])])
    fourth = stencil @ third - second
    kernel = [float(y[b[0]] - y[b[1]]) for y in (first, second, third, fourth)]
    if kernel[:2] != [0.0, 0.0] or not np.isclose(sum(x[3] for x in legs), kernel[2]):
        raise ValueError("path sum mismatch")
    return dict(source=a, relay=b, two_step_paths=legs, rate_response=kernel)


def signal_test(detection, controls, kernel):
    marks = trips.marks(detection)
    if [c["budget"] for c in controls] != list(range(5)):
        raise ValueError("need all five control prefixes")
    expected_out, expected_back = kernel * radar.OUT, kernel * radar.BACK
    prefix = []
    for (send, hit, back), ctrl in zip(marks.tolist(), controls, strict=True):
        muted = ctrl["detection"]["tx"]
        tx, rx = detection["tx"], detection["rx"]
        if (
            tx["launch"] != muted["launch"]
            or tx["input"][: back - 1] != muted["input"][: back - 1]
            or muted["hits"] != tx["hits"][: ctrl["budget"]]
        ):
            raise ValueError("control has a different past")
        high, low = tx["residual"][back - 1], muted["residual"][back - 1]
        out = rx["residual"][hit - 1]
        if not (
            abs(low) < radar.RETURN <= abs(high)
            and abs(out - expected_out) < radar.TRIGGER <= abs(out)
            and abs(high - low - expected_back) < 1e-7
        ):
            raise ValueError("unsupported signal comparison")
        prefix.append(
            dict(
                send=send,
                relay=hit,
                back=back,
                relay_residual=out,
                relay_minus_linear_signal=out - expected_out,
                home_residual=high,
                home_muted=low,
                measured_difference=high - low,
                control_active_sha256=ctrl["receipts"]["home"]["active_sha256"],
                muted_relay_hits=len(ctrl["detection"]["rx"]["hits"]),
            )
        )
    return dict(
        outbound_prediction=expected_out,
        reply_prediction=expected_back,
        comparisons=prefix,
    )


def public(name):
    log, tape, h, receipts, lab = receive.load(name)
    log15, tape15, h15, receipt15 = _independent_relay(name)
    lab15 = tape15.pop("lab")
    _compare(log, tape, h, lab, (log15, tape15, h15, lab15))
    if receipts["relay"] != receipt15:
        raise ValueError("relay receipt mismatch")
    d = distances(log["neighbors"])
    d15 = distances(log15["neighbors"], flood=True)
    if not np.array_equal(d, d15):
        raise ValueError("different predecessor orders")
    T = log["passes"]
    views = {}
    for i, receipt in ((0, receipts["home"]), (15, receipt15)):
        if T + int(d[i].max()) + 1 != receipt["seal"]:
            raise ValueError("wrong seal")
        views[str(i)] = dict(
            hop_histogram=np.bincount(d[i]).tolist(),
            receipt=receipt,
            all_prefix_rows_at_stop=int(np.maximum(T + 1 - d[i], 0).sum()),
        )
    metrics = dict(
        passes=T,
        allocation=log["records_sha256"],
        views=views,
        distance_sha256=_sha(d),
        hop_histogram=np.bincount(d.ravel()).tolist(),
        dual_hops=int(d[0, 15]),
        prefix=summary(d, T),
        repairs_only=summary(d, T, first=1),
        crossing_paths=pulse_paths(log),
    )
    if name in exchange.CONFIG:
        primary = exchange.replay(log, tape, lab)
        if primary != exchange.replay(log15, tape15, lab15):
            raise ValueError("different signed pulses")
    else:
        primary = trips.detect(log, tape)
        if primary != trips.detect(log15, tape15):
            raise ValueError("different detected events")
    return metrics, d, primary, (log, tape, h, lab)


def assess(name, baseline, control, archive):
    metrics, d, primary, (log, tape, h, lab) = public(name)
    other, field, signs, ref, common = receive.load(baseline)
    _compare(log, tape, h, lab[:, :, :14], (other, field, signs, common))
    if primary != trips.detect(other, field):
        raise ValueError("different detected events")
    if name == "panel":
        if any(x["hits"] or x["launch"] for x in primary.values()):
            raise ValueError("uncommanded panel hit")
    reference = archive["records"][control]
    if reference["allocation"] != log["records_sha256"]:
        raise ValueError("different load allocation")
    if name == "reach" and primary != reference["detection"]:
        raise ValueError("unmatched long control")
    for c in archive["truncated"][control]:
        if any(c[k] != reference[k] for k in ("allocation", "lab_sha256")):
            raise ValueError("unmatched muted control")
    tests = signal_test(
        reference["detection"],
        archive["truncated"][control],
        metrics["crossing_paths"]["rate_response"][2],
    )
    links = []
    if name == "reach":
        for s, r, t in trips.marks(primary).tolist():
            links.extend([(0, s, 15, r), (15, r, 0, t)])
    additions = extra_pairs(d, log["passes"], links)
    counts = metrics["prefix"]
    return dict(
        **metrics,
        baseline=baseline,
        matched_ordinary_receipts=ref,
        same_ordinary_columns=True,
        opening_to_hit=links,
        added_comparabilities=additions,
        service_links_comparable=counts["comparable"] + sum(additions),
        service_links_incomparable=counts["incomparable"] - sum(additions),
        detected_events=trips.marks(primary).tolist() if name == "reach" else [],
        control=control,
        controls=tests,
    )


def passive(stations):
    """First upward crossing of half threshold on unchanged local residuals."""
    hits = []
    for j, row in enumerate(stations):
        previous = 0
        for age, x in enumerate(row["residual"], 1):
            if abs(previous) < exchange.THRESHOLD / 2 <= abs(x):
                hits.append([age, 1 - j, 1 if x > 0 else -1])
            previous = x
    return sorted(hits)


def signed(name, archive):
    metrics, d, stations, (log, _, _, lab) = public(name)
    saved = archive[name]
    if (
        json.loads(json.dumps(stations)) != saved["stations"]
        or _sha(lab) != saved["lab_sha256"]
        or metrics["allocation"] != saved["loads"]
        or [x["receipt"] for x in metrics["views"].values()] != saved["receipts"]
    ):
        raise ValueError("different exchange receipts")
    delay = int(np.flatnonzero(lab[:, 0, 0] == 1)[0])
    hits = passive(stations)
    sent = sorted([n, j, s] for j, row in enumerate(stations) for n, s in row["sent"])
    received = sorted(
        [n, 1 - j, s] for j, row in enumerate(stations) for n, s in row["received"]
    )
    if sent != saved["sent"] or len(sent) != 8 or received != saved["detected"]:
        raise ValueError("different transmission table")
    edges, early = [], []
    prediction = exchange.STRENGTH * np.array(
        metrics["crossing_paths"]["rate_response"]
    )
    contrasts = []
    for k, (n, j, sign) in enumerate(sent):
        a, b = exchange.HOMES[j], exchange.HOMES[1 - j]
        t = n + delay
        if sign != 2 * (int(lab[t - 1, a, 1]) % 2) - 1:
            raise ValueError("wrong source parity")
        if (
            received[k] != [n + 4, j, sign]
            or hits[k] != [n + 3, j, sign]
            or d[a, b] != 4
        ):
            raise ValueError("different event links")
        edges.append([a, t, b, t + 4, sign])
        early.append((a, t, b, t + 3))
        if name == "pair":
            ctrl = archive["controls"][k]
            if (
                ctrl["limit"] != k
                or ctrl["sent"] != sent[:k]
                or ctrl["detected"] != received[:k]
                or passive(ctrl["stations"]) != hits[:k]
                or any(ctrl[p] != saved[p] for p in ("lab_sha256", "loads"))
            ):
                raise ValueError("unmatched signed intervention")
            direct = stations[1 - j]["residual"][n : n + 4]
            muted = ctrl["stations"][1 - j]["residual"][n : n + 4]
            contrast = sign * np.subtract(direct, muted)
            np.testing.assert_allclose(contrast, prediction, atol=1e-7, rtol=0)
            contrasts.append(contrast.tolist())
    if len(hits) != len(sent) or len(received) != len(sent):
        raise ValueError("unexpected extra event")
    return dict(
        **metrics,
        delay=delay,
        signed_links=edges,
        trigger_additions=0,
        passive_threshold=exchange.THRESHOLD / 2,
        passive_links=early,
        passive_added_comparabilities=extra_pairs(d, log["passes"], early),
        predicted_signed_contrast=prediction.tolist(),
        measured_signed_contrasts=contrasts,
    )


def run():
    archive = json.loads(trips.DATA.read_text())
    result = {
        key: assess(key, match, group, archive)
        for key, match, group in (
            ("panel", "quiet", "rise"),
            ("reach", "horizon", "late"),
        )
    }
    raw = json.loads(Path(exchange.__file__).with_suffix(".json").read_text())
    result.update({name: signed(name, raw) for name in ("pair", "duplex")})
    return json.loads(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    import sys

    data = run()
    if "--write" in sys.argv:
        OUTPUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        assert data == json.loads(OUTPUT.read_text())
    for name, row in data.items():
        print(
            name,
            row["prefix"],
            row.get("added_comparabilities", row.get("passive_added_comparabilities")),
        )
