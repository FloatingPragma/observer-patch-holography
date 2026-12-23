"""What homes record while a sphere settles from an empty memory.

Run from the repository root:
  python -m model.archived_laws.double_check.histories RUN_DIRECTORY OUT.json

RUN_DIRECTORY holds, per run, the files that `settle` writes:
  <name>.json        the summary
  <name>.stats       three numbers per home on that home's own count of answers
  <name>.watch.<h>   every answer that home h took part in, in order

Everything here is read on a home's own count of the answers it took part in.
The run's index of activations is used only to tell which entries of two
homes are the same event.

Level 2a: the reader is a named home and its record is its own.
"""

import glob
import json
import math
import os
import sys

import numpy as np

KINDS = ("own check", "vote at a corner", "turn of a side", "agree across a side")


def entries(path):
    """(index, kind, slot, answer) for every answer in a watch file."""
    data = np.fromfile(path, dtype=np.uint8)
    out, i, index, n = [], 0, 0, len(data)
    while i < n:
        v = shift = 0
        while True:
            b = int(data[i])
            i += 1
            v |= (b & 0x7F) << shift
            shift += 7
            if b < 0x80:
                break
        index += v
        byte = int(data[i])
        i += 1
        out.append((index, byte >> 3, (byte >> 1) & 3, byte & 1))
    return out


def own_bins(top):
    """Edges of the quarter-octave bins of settle.c on a home's own count."""
    edges = [1, 2]
    octave = 2
    while edges[-1] <= top:
        for q in range(4):
            edges.append((4 + q) << (octave - 2))
        octave += 1
    edges.append((4) << (octave - 2))
    return sorted(set(edges))


def one_home(path):
    rows = entries(path)
    total = len(rows)
    kinds = [0, 0, 0, 0]
    failed_at = []
    # a visit: answers at one place (own check, or one corner) that fail one after another
    last_state = {}
    visits, visit_lengths, open_since = 0, [], {}
    hops_seen = 0
    for tick, (index, kind, slot, answer) in enumerate(rows, 1):
        kinds[kind] += 1
        if kind in (0, 1):
            place = (kind, slot)
            if answer:
                failed_at.append(tick)
                if not last_state.get(place):
                    visits += 1
                    open_since[place] = tick
            elif last_state.get(place):
                visit_lengths.append(tick - open_since.pop(place))
            last_state[place] = answer
    # a hop inside the home's own triangle: a reversed vote at one corner, a turn of a side of
    # this home, then the vote at the other end of that side reversed while the first passes
    for a, b, c in zip(rows, rows[1:], rows[2:]):
        if a[1] == 1 and a[3] == 1 and b[1] == 2 and b[0] == a[0]:
            hops_seen += 1
    last = failed_at[-1] if failed_at else 0
    marks = {}
    for frac in (0.001, 0.01, 0.1, 0.5):
        cut = int(total * frac)
        marks[str(frac)] = sum(1 for t in failed_at if t <= cut)
    return dict(
        answers_taken_part_in=total,
        by_kind=dict(zip(KINDS, kinds)),
        failed_checks_recorded=len(failed_at),
        own_count_at_last_failed_check=last,
        share_of_its_record_after_the_last_failed_check=round(1 - last / total, 4) if total else None,
        visits_of_a_failed_check=visits,
        median_visit_length_in_own_answers=float(np.median(visit_lengths)) if visit_lengths else None,
        turns_of_its_own_sides_after_a_reversed_vote=hops_seen,
        failed_checks_within_first_share_of_its_record=marks,
        first_20_failed_checks_at_own_count=failed_at[:20],
        last_5_failed_checks_at_own_count=failed_at[-5:],
    )


def all_homes(stats_path, summary):
    st = np.fromfile(stats_path, dtype="<u4").reshape(-1, 3).astype(np.float64)
    total, last, fails = st[:, 0], st[:, 1], st[:, 2]
    hist = np.array(summary["failed_checks_taken_part_in_by_quarter_octave_of_own_count"], float)
    # how many answers all homes took part in, per bin of own count
    edges = own_bins(int(total.max()))
    exposure, rate, centre = [], [], []
    for b in range(len(hist)):
        lo, hi = edges[b], edges[b + 1]
        exp_b = float(np.clip(np.minimum(total, hi - 1) - lo + 1, 0, None).sum())
        exposure.append(exp_b)
        if exp_b > 0:
            rate.append(hist[b] / exp_b)
            centre.append(math.sqrt(lo * (hi - 1)) if hi - 1 >= lo else lo)
    rate, centre = np.array(rate), np.array(centre)
    # fit rate ~ t^-p over the middle of the record, and rate ~ ln(t / t0) / t
    keep = (centre > 30) & (centre < 0.2 * np.median(total)) & (rate > 0)
    power = None
    log_form = None
    if keep.sum() >= 6:
        power = float(np.polyfit(np.log(centre[keep]), np.log(rate[keep]), 1)[0])
        # rate * t = a * ln t + b
        a, b = np.polyfit(np.log(centre[keep]), rate[keep] * centre[keep], 1)
        fit = (a * np.log(centre[keep]) + b) / centre[keep]
        log_form = dict(a=float(a), b=float(b),
                        largest_relative_miss=float(np.max(np.abs(fit / rate[keep] - 1))))
        pfit = np.exp(np.polyval(np.polyfit(np.log(centre[keep]), np.log(rate[keep]), 1), np.log(centre[keep])))
        power_miss = float(np.max(np.abs(pfit / rate[keep] - 1)))
    else:
        power_miss = None
    quiet = 1 - last / total
    return dict(
        homes=int(len(st)),
        answers_taken_part_in=dict(mean=float(total.mean()), smallest=int(total.min()), largest=int(total.max())),
        failed_checks_taken_part_in=dict(mean=float(fails.mean()), median=float(np.median(fails)),
                                         smallest=int(fails.min()), largest=int(fails.max())),
        share_of_record_after_the_last_failed_check=dict(
            median=float(np.median(quiet)), tenth=float(np.quantile(quiet, 0.1)), ninetieth=float(np.quantile(quiet, 0.9)),
            homes_quiet_for_more_than_half_their_record=float((quiet > 0.5).mean()),
            homes_with_a_failed_check_in_the_last_tenth=float((quiet < 0.1).mean())),
        failed_share_of_answers_by_own_count=[[round(float(c), 1), float(r)] for c, r in zip(centre, rate)],
        fit_between_own_counts=[30, float(0.2 * np.median(total))],
        power_law_exponent=power, power_law_largest_relative_miss=power_miss,
        log_over_count_form=log_form,
    )


def main(directory, out_path):
    out = {}
    for summary_path in sorted(glob.glob(os.path.join(directory, "*.json"))):
        name = os.path.basename(summary_path)[:-5]
        summary = json.load(open(summary_path))
        row = dict(homes=summary["homes"], seed=summary["seed"], settled=summary["settled"],
                   sweeps=summary["sweeps"], activations=summary["activations"])
        stats = os.path.join(directory, name + ".stats")
        if os.path.exists(stats):
            row["all homes"] = all_homes(stats, summary)
        named = {}
        for w in sorted(glob.glob(os.path.join(directory, name + ".watch.*")), key=lambda p: int(p.rsplit(".", 1)[1])):
            named["home " + w.rsplit(".", 1)[1]] = one_home(w)
        if named:
            row["named homes"] = named
        out[name] = row
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", out_path, len(out), "runs")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
