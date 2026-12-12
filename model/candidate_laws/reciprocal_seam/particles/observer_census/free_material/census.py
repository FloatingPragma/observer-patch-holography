"""Exact sharp-load responses to local changes on the primary Level 202 pass."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
DEFAULT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
    / RUN
)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        while block := f.read(2**22):
            h.update(block)
    return h.hexdigest()


def check(folder, manifest):
    require(digest(manifest) == PIN, "Wrong native cut")
    m = json.loads(manifest.read_bytes())
    require((m["run"], m["release"]) == (RUN, RELEASE), "Wrong acquisition")
    require(
        digest(RS / "coupled/coupled_run.cpp") == m["native_kernel_sha256"],
        "Changed primary rule",
    )
    for name in [
        "geometry.json",
        "boundary.json",
        "rows.u8",
        "neighbors.u32",
        "keys.u64",
        "ports.u8",
        "reverse.u8",
        "core-mask.u8",
    ]:
        require(
            digest(folder / name) == m["files"][RUN + "/material/" + name]["sha256"],
            "Bad input " + name,
        )
    require(
        json.loads((folder / "boundary.json").read_bytes())["core_certified"],
        "No core certificate",
    )
    return m


class History:
    """Replay all possible descendants of one preparation plus their complete past."""

    def __init__(self, folder, n):
        def load(name, kind, width=1):
            return np.memmap(
                folder / name,
                dtype=kind,
                mode="r",
                shape=(n, width) if width > 1 else n,
            )

        self.row = load("rows.u8", "u1", 48)
        self.peer = load("neighbors.u32", "<u4", 3)
        self.back = load("reverse.u8", "u1", 3)
        self.port = load("ports.u8", "u1", 3)
        self.key = load("keys.u64", "<u8")
        self.core = load("core-mask.u8", "u1")

    def endpoints(self, a, s):
        b = int(self.peer[a, s])
        t = int(self.back[a, s])
        return dict(
            owners=[int(self.key[a]), int(self.key[b])],
            slots=[s, t],
            ports=[int(self.port[a, s]), int(self.port[b, t])],
        )

    def incident(self, a):
        for s in range(3):
            h = int.from_bytes(self.row[a, 8 + 2 * s : 10 + 2 * s], "little")
            if int(self.row[a, 4 + s]) >> 4 not in (0, 1):
                continue
            b = int(self.peer[a, s])
            t = int(self.back[a, s])
            yield (h, a, b, s, t) if a < b else (h, b, a, t, s)

    def schedule(self, source):
        future = set()
        q = list(self.incident(source))
        for event in q:
            if event in future:
                continue
            future.add(event)
            for site in event[1:3]:
                q.extend(e for e in self.incident(site) if e[0] > event[0])
        past = set()
        q = list(future)
        for event in q:
            if event in past:
                continue
            past.add(event)
            for site in event[1:3]:
                q.extend(e for e in self.incident(site) if e[0] < event[0])
        return sorted(past)

    def trace(self, source, sign):
        events = self.schedule(source)
        sites = {source} | {x for e in events for x in e[1:3]}
        ref = {x: int(self.row[x, 0]) for x in sites}
        altered = dict(ref)
        altered[source] += sign
        trial_start = altered[source]
        steps = []
        path = [int(self.key[source])]

        def serve(data, x, y):
            if abs(data[x] - data[y]) == 2:
                data[x] = (data[x] + data[y]) // 2
                data[y] = data[x]

        current = source
        observed = False
        for rank, x, y, s, t in events:
            before = [ref[x], ref[y]]
            other = [altered[x], altered[y]]
            require(
                before == [int(self.row[x, 4 + s]) & 3, int(self.row[y, 4 + t]) & 3],
                "Sham replay",
            )
            serve(ref, x, y)
            serve(altered, x, y)
            if before == other:
                continue
            diff = [altered[x] - ref[x], altered[y] - ref[y]]
            require(sorted(diff) == sorted([0, sign]), "Changed unit count")
            recipient = (x, y)[diff.index(sign)]
            if recipient != current:
                path.append(int(self.key[recipient]))
                observed = False
            elif self.core[x] and self.core[y]:
                observed = True
            current = recipient
            steps.append(
                dict(
                    rank=rank,
                    **self.endpoints(x, s),
                    sham=[before, [ref[x], ref[y]]],
                    trial=[other, [altered[x], altered[y]]],
                    difference_now=int(self.key[current]),
                )
            )
        require({x for x in sites if altered[x] != ref[x]} == {current}, "Final unit")
        require(ref[current] == self.row[current, 1], "Final contact missing")
        require(all(self.core[x] for x in sites), "Witness needs buffer")
        if trial_start == 1:
            require(
                altered[source] == 1
                and all(
                    1 in e["trial"][0] and e["trial"][0] == e["trial"][1]
                    for e in steps
                    if int(self.key[source]) in e["owners"]
                ),
                "Held single disturbed",
            )
        return dict(
            sign=sign,
            sham_start=int(self.row[source, 0]),
            trial_start=trial_start,
            path=path,
            transfers=len(path) - 1,
            later_internal_contact=observed,
            contacts=steps,
            sham_terminal_at_destination=ref[current],
            trial_terminal_at_destination=altered[current],
            causal_comparisons=len(events),
        )


def controls(witnesses, post):
    """Exact response and identity discriminators in their stated preparations."""

    def repair(x, y):
        return (1, 1) if abs(x - y) == 2 else (x, y)

    checked = 0
    for a in range(3):
        for b in range(3):
            u, v = repair(a, b)
            require(abs(u - v) <= 1, "Unbalanced output")
            for x in {u, 1}:
                for y in {v, 1}:
                    require(repair(x, y) == (x, y), "Possible reactivation")
            for sign in (-1, 1):
                if a + sign not in range(3):
                    continue
                x, y = repair(a + sign, b)
                require((x - u, y - v) in ((0, sign), (sign, 0)), "Marker split")
                if (a, b) == (u, v) and y != v:
                    require(
                        x == y == 1 and u == 1 and v != 1, "Second transfer possible"
                    )
                checked += 1
    a = witnesses["1_to_2"]["longest"]["contacts"]
    b = witnesses["0_to_1"]["longest"]["contacts"]
    require(
        a[0]["owners"] == b[0]["owners"]
        and a[0]["rank"] == b[0]["rank"]
        and a[0]["sham"] == b[0]["sham"] == [[1, 0], [1, 0]]
        and a[0]["trial"] == [[2, 0], [1, 1]]
        and b[0]["trial"] == [[1, 1], [1, 1]]
        and a[1:] == b[1:],
        "Different downstream sharp records",
    )
    changed = [x - y for x, y in zip(reversed(a[0]["trial"][0]), a[0]["sham"][1])]
    require(changed == [-1, 2], "Changed rule should split the marker")
    control = witnesses["0_to_1"]["stationary"]
    require(
        control["transfers"] == 0 and control["later_internal_contact"],
        "Stationary control",
    )
    ref = witnesses["2_to_1"]["longest_with_later_read"]
    require(
        ref["path"][0] != ref["path"][-1]
        and ref["trial_start"] == ref["trial_terminal_at_destination"] == 1
        and ref["sham_terminal_at_destination"] != 1,
        "Reference control",
    )
    # Bell projector on reference x receiver, receiver singles in positions 1..5.
    # Use integer coefficients, with one common factor of 1/5 per density or projector.
    phi = np.zeros((5, 7), dtype=int)
    phi[:, 1:6] = np.eye(5, dtype=int)
    projector = np.outer(phi, phi)
    effect = np.trace(projector.reshape(5, 7, 5, 7), axis1=0, axis2=2)
    require(
        np.array_equal(effect, np.diag([0, 1, 1, 1, 1, 1, 0]))
        and np.trace(projector @ projector) == 25,
        "Bell calibration",
    )
    return dict(
        local_signed_cases=checked,
        changed_exchange_difference=changed,
        common_sharp_tail_contacts=len(a) - 1,
        source_reference_prediction=dict(
            source=ref["path"][0],
            receiver=ref["path"][-1],
            acceptance_denominator=25,
            original_pair_numerator=25,
            unrelated_receiver_numerators=effect.diagonal().tolist(),
        ),
        conditional_post_settlement_perturbations=sum(a + b for _, a, b in post),
        conditional_perturbations_with_one_transfer_if_all_reapplied=sum(
            a + b for d, a, b in post if d
        ),
    )


def read(folder, m):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "flight"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", HERE / "flight.cpp", "-o", exe], check=True
        )
        output = subprocess.check_output([exe, folder, str(m["owners"])], text=True)
    hist = {}
    counters = {}
    witnesses = {}
    post = []
    all_lengths = Counter()
    data = History(folder, m["owners"])
    for line in output.splitlines():
        label, *row = line.split()
        row = list(map(int, row))
        if label == "A":
            (
                n,
                empty,
                single,
                doubled,
                strict,
                quiet,
                declined,
                one_sided,
                enabled,
                x,
                s,
            ) = row
            require(
                n == m["reporting_owners"] == empty + single + doubled
                and 3 * n == 2 * (strict + quiet + declined) + one_sided,
                "Missing observers",
            )
            y = data.peer[x, s]
            require(
                {data.row[x, 1], data.row[y, 1]} == {0, 2}
                and data.row[x, 4 + s] >> 4 == 3,
                "Invalid positive control",
            )
            base = dict(
                reporting=n,
                initial_loads=[empty, single, doubled],
                strict=strict,
                quiet=quiet,
                abstained=declined,
                boundary_slots=one_sided,
                enabled_after_pass_enrolled=0,
                enabled_after_pass_declined=enabled,
                first_declined_opposites=dict(
                    **data.endpoints(x, s),
                    settled=[int(data.row[i, 1]) for i in (x, y)],
                ),
            )
            continue
        if label == "P":
            post.append(row)
            continue
        sign, initial, *v = row
        k = f"{initial}_to_{initial + sign}"
        if label == "H":
            length, completed, censored, confirmed = v
            hist.setdefault(k, []).append(
                dict(
                    transfers=length,
                    completed=completed,
                    first_exit=censored,
                    later_internal_read=confirmed,
                )
            )
            all_lengths[length] += completed
        elif label == "C":
            counters[k] = dict(
                zip(
                    [
                        "returned_to_origin_after_motion",
                        "moved_to_trial_single",
                        "moved_to_trial_single_with_later_read",
                        "moved_to_sham_unformed",
                        "touched_boundary_slot",
                    ],
                    v,
                    strict=True,
                )
            )
        else:
            origin, length = v
            r = data.trace(origin, sign)
            require(
                r["transfers"] == length and initial == r["sham_start"],
                "Independent release disagrees",
            )
            if label == "W":
                require(r["later_internal_contact"], "Missing late receiver")
            witnesses.setdefault(k, {})[
                dict(S="stationary", W="longest_with_later_read", M="longest")[label]
            ] = r
    rows = [r for a in hist.values() for r in a]
    count = sum(r["completed"] + r["first_exit"] for r in rows)
    boundary_strict = json.loads((HERE.parent / "observer-census.json").read_text())[
        "one_reporting_end"
    ]["strict_slots"]
    require(
        count == n + single
        and sum(a + b for _, a, b in post) == count + 2 * strict + boundary_strict,
        "Release inventory",
    )
    return dict(
        run=RUN,
        release=RELEASE,
        manifest_sha256=PIN,
        native_kernel_sha256=m["native_kernel_sha256"],
        base=base,
        one_unit_interventions=count,
        completed_by_transfers=[all_lengths[i] for i in range(max(all_lengths) + 1)],
        stopped_at_first_exit=sum(r["first_exit"] for r in rows),
        completed_and_moved=sum(all_lengths.values()) - all_lengths[0],
        completed_and_moved_with_later_read=sum(r["later_internal_read"] for r in rows),
        controls=controls(witnesses, post),
        histograms=hist,
        counters=counters,
        witnesses=witnesses,
        conditional_repeated_service_degree_minus_plus=post,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--material", type=Path, default=DEFAULT / "material")
    p.add_argument("--manifest", type=Path, default=DEFAULT / "manifest.json")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    m = check(args.material, args.manifest)
    print("Acquisition hashes checked", flush=True)
    result = read(args.material, m)
    target = HERE / "readings.json"
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.verify:
        require(target.read_text() == text, "Receipt differs")
    else:
        target.write_text(text)
    print(
        result["completed_by_transfers"],
        result["conditional_repeated_service_degree_minus_plus"],
    )
