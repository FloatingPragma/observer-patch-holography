"""Onsets across the five-sided rings on fresh full-law openings."""

from hashlib import sha256
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from . import turn_trial, byte_reader, surface_fit, front_reader
from .survey_trial import receipt


def run(level, control=False):
    s = Screen(level)
    root = (7, 12, 5)[level - 1]
    seed = 14130301 + level
    priority = np.arange(s.n_corners)[::-1] if level == 2 else None
    opening = law.opening(s, seed)
    digests = {}
    steps = 48 if level == 3 else 40

    def execute(setting, index=-1):
        if control:
            _, book, sha = prepared(s, setting, steps, root, priority)
        else:
            book, sha = release(s, setting, steps, root, priority)
        digests[index] = bytes.fromhex(sha)
        return book

    pilot = execute(opening)
    sums, _, lanes, _, _ = turn_trial.read(pilot, seed)
    rule = byte_reader.recover(sums[0][:, :, 0])
    sites = [
        [d // 3 for d in cycle]
        for cycle in surface_fit.surface(rule.mate)
        if len(cycle) == 5
    ]
    inside = set(sum(sites, []))
    if len(inside) != 60:
        raise ValueError("Need twelve disjoint rings")
    outside = sorted(set(range(s.n_homes)) - inside)
    baseline = receipt(pilot, lanes)
    reports = {}
    late = {}
    received = {}

    def ask(i):
        if i not in reports:
            flip = np.ones(s.n_homes, dtype=int)
            flip[lanes[sites[i], 0] // 3] = -1
            actual = execute(opening * flip[:, None] * flip[s.across], i)
            delta = receipt(actual, lanes) - baseline
            received[i] = delta[:, sites].sum(axis=-1)
            reports[i] = front_reader.onsets(delta, sites, i)
            if level < 3:
                late[i] = delta[8:12, outside].reshape(-1)
        return reports[i][0].copy()

    try:
        prediction, survey = front_reader.forecast(ask)
    except ValueError as exc:
        prediction = None
        survey = dict(failure=str(exc))
    order = list(reports)
    try:
        rounded, meta = front_reader.forecast(ask, True)
    except ValueError as exc:
        rounded = None
        meta = dict(failure=str(exc))
    full = np.stack([ask(i) for i in range(len(sites))])
    summed = np.stack([reports[i][1] for i in range(len(sites))])
    reference = front_reader.paths(rule.mate, sites)
    sequence = [-1] + order + [i for i in range(len(sites)) if i not in order]
    digest = sha256(b"".join(digests[i] for i in sequence))
    info = dict(
        level=level,
        seed=seed,
        control=control,
        root=root,
        reverse=level == 2,
        sha256=digest.hexdigest(),
        stations=sites,
        senders=order,
        chart=survey,
        counts=full.tolist(),
        graph_misses=int(np.count_nonzero(full != reference)),
        sum_misses=int(np.count_nonzero(full != summed)),
    )
    if prediction is not None:
        mask = np.ones((12, 12), dtype=bool)
        np.fill_diagonal(mask, False)
        mask[order] = False
        info.update(
            held=int(mask.sum()),
            misses=int(np.count_nonzero(prediction[mask] != full[mask])),
            errors=front_reader.errors(prediction, full),
        )
        if level < 3:
            info["late"] = front_reader.channel_test(
                prediction, survey["bins"], [late[i] for i in range(12)]
            )
    if rounded is not None:
        mask = np.ones((12, 12), dtype=bool)
        np.fill_diagonal(mask, False)
        mask[meta["anchors"]] = False
        diff = abs(rounded[mask] - full[mask])
        meta.update(
            errors=front_reader.errors(rounded, full),
            held=len(diff),
            misses=int(np.count_nonzero(diff)),
            beyond_one=int(np.count_nonzero(diff > 1)),
            graph_class_misses=int(
                np.count_nonzero(
                    np.unique(reference, return_inverse=True)[1].reshape(
                        reference.shape
                    )
                    != np.unique(rounded, return_inverse=True)[1].reshape(rounded.shape)
                )
            ),
        )
        if level < 3:
            meta["late"] = front_reader.channel_test(
                rounded, meta["bins"], [late[i] for i in range(12)]
            )
    info.update(relaxed=meta, steps=steps, distances=np.unique(reference).tolist())
    info["paths"] = front_reader.fronts(
        baseline, rule.mate, sites, reference, received, full
    )
    return info


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--last", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            [run(i, args.control) for i in ((3,) if args.last else (1, 2))], indent=2
        )
    )
