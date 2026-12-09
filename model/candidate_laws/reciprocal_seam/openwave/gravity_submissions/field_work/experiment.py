"""Read the leapfrog field work of the booked 203 contact locally and at 249."""

import argparse
from collections import Counter
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

from ....electric import ElectricField, swap_term
from ..receiver_ports import experiment as ports
from ...row_27.tagged_clock_survey.material_scattering import experiment as scatter

HERE = Path(__file__).resolve().parent
CONTACT = (203, 200)
H = Q(1, 3)


class IncidenceEnergy:
    """Independent whole-aperture field update and staggered energy evaluation."""

    def __init__(self, raw, faces):
        self.e = dict(raw)
        self.b = [0] * len(faces)
        self.boundaries = [
            [
                (tuple(sorted((a, b))), 1 if a < b else -1)
                for a, b in zip(f, f[1:] + f[:1])
            ]
            for f in faces
        ]

    def kick(self, left, right, j):
        self.e[min(left, right), max(left, right)] += j if left < right else -j

    def curls(self):
        return [
            sum(sign * self.e[edge] for edge, sign in boundary)
            for boundary in self.boundaries
        ]

    def total(self):
        # E=F/3, B=b/3; the scale is fixed by the electric energy F²/18.
        mixed = sum(b * c for b, c in zip(self.b, self.curls(), strict=True))
        return (
            sum(f * f for f in self.e.values()) + sum(b * b for b in self.b) - H * mixed
        ) / 18

    def step(self):
        before = self.total()
        for i, curl in enumerate(self.curls()):
            self.b[i] -= H * curl
        for b, boundary in zip(self.b, self.boundaries, strict=True):
            for edge, sign in boundary:
                self.e[edge] += H * sign * b
        assert self.total() == before


def local(raw, faces, case, tag):
    native = ElectricField(raw, raw, faces=faces)
    independent = IncidenceEnergy(raw, faces)

    def move(a, b, p, q):
        term = swap_term(p, q, native.read(a, b))
        independent.kick(a, b, term.flux - term.prior_flux)
        native.apply_term(a, b, term)

    if case == "echo":
        move(249, 251, 1, 4)
        if tag:
            move(53, 42, 0, 5)
    elif tag:
        move(248, 251, 1, 4)
    readings = []
    for n in range(3 if case == "echo" else 2):
        if n == 1 and case == "echo" and tag:
            move(53, 42, 5, 0)
        native.step()
        independent.step()
        readings.append(native.read(*CONTACT))
        assert all(native.read(*edge) == value for edge, value in independent.e.items())
    previous, now = readings[-2:]
    before = independent.total()
    parked = deepcopy(independent)
    parked.step()
    assert parked.total() == before
    move(203, 200, 5, 1)
    deposited = independent.total() - before
    assert deposited == (4 * (previous + now) + 16) / 18
    independent.step()
    assert independent.total() == before + deposited
    return previous, now, deposited


def infer_work(tag, first, after):
    if not scatter.decode(first, after, tag):
        return Q(0)
    return (4 * (Q(tag, 9) - first) + 16) / 18


def outward(v):
    return [floor(v[0] * 1e10) / 1e10, ceil(v[1] * 1e10) / 1e10]


def remote_counts(record, bounds):
    # Six reported comparisons. Hoeffding is applied directly to the independent
    # weighted sum of sample means; the range on every bank includes a refusal of zero.
    result = {}
    for dwell, trial in record["held"].items():
        n = record["copies_per_bank"]
        means = {}
        for tag, key in [(0, "blank"), (1, "tag")]:
            samples = [
                infer_work(tag, *map(Q, p)) for p in trial["flux_pairs_" + str(tag)]
            ]
            for arm in ("higher", "reference"):
                counts = trial[arm + "_" + key]
                assert len(counts) == len(samples) and sum(counts) == n
                means[arm, tag] = (
                    sum(w * c for w, c in zip(samples, counts, strict=True)) / n
                )
        output = {}
        for label, settings in (
            ("blank", [(0, 1)]),
            ("tag", [(1, 1)]),
            ("tag_minus_blank", [(1, 1), (0, -1)]),
        ):
            estimate = sum(
                sign * (means["higher", tag] - means["reference", tag])
                for tag, sign in settings
            )
            ranges = [
                max(Q(0), bounds[tag][1]) - min(Q(0), bounds[tag][0])
                for tag, _ in settings
            ]
            radius = sqrt(
                log(2 * 6 / 0.01) * sum(2 * float(r) ** 2 for r in ranges) / (2 * n)
            )
            # Published dwell tolerance 1e-6, |p'|<=1/2. TV error <=1e-7 per arm.
            radius += sum(2 * float(r) * (0.5e-6 + 1e-7) for r in ranges)
            output[label] = {
                "count_estimate": float(estimate),
                "joint_99_interval": outward(
                    [float(estimate) - radius, float(estimate) + radius]
                ),
            }
        result[dwell] = output
    return result


def run(archive):
    chart, nodes, chamber_edges, words, operator, _, selectors = scatter.meter.chamber(
        archive
    )
    stored = json.loads((ports.HERE / "three_incident_faces.json").read_bytes())
    if archive is not None:
        assert (
            ports.acquire(archive / chart["release"] / "observations" / chart["run"])
            == stored
        )
    extra, _, four = ports.bench(stored, chart)
    three = {(a, b): v for a, b, v in chart["electric"]}
    held, equal, energy, *_ = scatter.source_mixtures(operator, selectors)
    old_table, _ = scatter.read_table(chart, nodes, chamber_edges, words)
    receipt = scatter.HERE / "result.json"
    old = json.loads(receipt.read_bytes())
    result = {}
    for case, base, faces, dwells in (
        ("scattered_tag", three, chart["faces"], [120, 540]),
        ("echo", four, chart["faces"] + [extra[0]], [120]),
    ):
        trials = {0: [], 1: []}
        for i, (_, values) in enumerate(words):
            raw = base.copy()
            for (u, v), value in zip(chamber_edges, values, strict=True):
                a, b = nodes[u], nodes[v]
                raw[min(a, b), max(a, b)] = value if a < b else -value
            for tag in (0, 1):
                previous, now, work = local(raw, faces, case, tag)
                if case == "scattered_tag":
                    assert previous == Q(tag, 9)
                    for stock in (0, 1):
                        first, pre, _, post = old_table[i][tag, stock]
                        assert first == -previous and pre == -now
                        assert infer_work(tag, pre, post) == stock * work
                trials[tag].append((previous, now, work))
        bounds = {
            t: (min(x[2] for x in bank), max(x[2] for x in bank))
            for t, bank in trials.items()
        }
        event_values = {
            str(t): [
                [str(a), str(b), str(w), count]
                for (a, b, w), count in sorted(Counter(bank).items())
            ]
            for t, bank in trials.items()
        }
        by_dwell = {}
        forced = {}
        for key, arms in (("weighed", held), ("equal_energy", equal)):
            contrast = arms[0] - arms[1]
            forced[key] = {
                str(t): str(
                    sum(Q(c) * w for c, (_, _, w) in zip(contrast, bank, strict=True))
                )
                for t, bank in trials.items()
            }
            for dwell in dwells:
                comparisons = []
                for tag in (0, 1):
                    value = sum(
                        scatter.interval(weight)
                        * scatter.interval(work)
                        * scatter.prob(now, dwell)
                        for weight, (_, now, work) in zip(
                            contrast, trials[tag], strict=True
                        )
                    )
                    comparisons.append(value)
                by_dwell.setdefault(str(dwell), {})[key] = {
                    "blank": scatter.enclosure(comparisons[0]),
                    "tag": scatter.enclosure(comparisons[1]),
                    "tag_minus_blank": scatter.enclosure(
                        comparisons[1] - comparisons[0]
                    ),
                }
        result[case] = dict(
            active_faces=len(faces),
            source_words=len(words),
            exchanged_work_ranges={
                str(t): list(map(str, r)) for t, r in bounds.items()
            },
            event_columns=[
                "previous_flux",
                "current_flux",
                "work_if_exchanged",
                "source_word_count",
            ],
            events=event_values,
            parked_work="0",
            forced_source_contrasts=forced,
            predicted_work_contrasts=by_dwell,
        )
        if case == "scattered_tag":
            counts = remote_counts(old, bounds)
            for t, comparisons in counts.items():
                for key, data in comparisons.items():
                    a, b = data["joint_99_interval"]
                    lo, hi = by_dwell[t]["weighed"][key]
                    assert a <= lo <= hi <= b
            result[case]["remote_count_source_contrasts"] = counts
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        release=chart["release"],
        run=chart["run"],
        scatter_counts_sha256=sha256(receipt.read_bytes()).hexdigest(),
        field_step=str(H),
        unit="Native contact units, electric term F²/18 when F is in charge-thirds",
        remote_copies_per_bank=old["copies_per_bank"],
        source_energy_difference=float(energy),
        cases=result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable scientific assertions")
    result = run(args.archive)
    path = HERE / "result.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_bytes())
        print(
            "Verified local flux work, direct total-energy balance and the 249 count intervals."
        )
