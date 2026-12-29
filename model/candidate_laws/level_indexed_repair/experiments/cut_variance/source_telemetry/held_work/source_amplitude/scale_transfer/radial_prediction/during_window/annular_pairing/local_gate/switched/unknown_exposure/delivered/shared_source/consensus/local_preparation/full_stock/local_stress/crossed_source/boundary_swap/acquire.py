"""Remount the forty-catcher survey at the local source gate's report cut."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
paired = run_path(str(HERE.parent / "common_books.py"))
zero, two, rig, radial, crossed = (
    paired[k] for k in ("zero", "two", "rig", "radial", "crossed")
)
CONSENSUS = HERE.parents[4]
aperture = run_path(str(CONSENSUS / "boundary_survey/acquire.py"))
DOSE = aperture["DOSE"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def book(bank, home, start):
    assert home not in (0, bank.a.bea) and not hasattr(bank, "instrument")
    tape = bytes(bank.words(home))
    funds = [
        [v, list(a)]
        for (h, v), a in sorted(bank.funding_log.items())
        if h == home and v >= start
    ]
    return [start, int(bank.credit[home]), tape[start:].hex(), funds]


def counters(bank, ref):
    versions = rig["point"](bank)
    return {
        "startCredits": {h: int(bank.credit[int(h)]) for h in ref["startCredits"]},
        "startVersions": {h: int(versions[int(h)]) for h in ref["startVersions"]},
        "startOrdinals": {
            h: list(map(int, bank.sent[int(h)])) for h in ref["startOrdinals"]
        },
    }


def survey(bank, region, caller, shutter):
    size = DOSE if caller in region else 3 * DOSE
    child = radial["reserve"](bank, {caller: 2 * size})
    readings = []
    for _ in range(2):
        begin = rig["point"](child)
        rig["take"](child, {caller: size}, limit=0)
        assert child.funding_log[caller, int(begin[caller])][-1] == size
        aperture["move"](child, {caller: size}, stop=shutter, ring=region)
        readings.append(rig["since"](child, begin))
    return readings


def compare_frames(banks, basestart, gates, region, mask, accepted, ref):
    source0, source2 = banks
    rows = []
    for donor, bank in enumerate(banks):
        measured = counters(bank, ref)
        changes = {
            k: {h: v for h, v in block.items() if ref[k][h] != v}
            for k, block in measured.items()
        }
        if accepted:
            assert all(not differences for differences in changes.values())
        homes = {str(h): book(bank, h, int(basestart[h])) for h in gates}
        calls = {}
        menu = list(ref["calls"]) if accepted else ["91/open", "207/open"]
        for key in menu:
            station, stop = key.split("/")
            windows = survey(
                bank, region, int(station), None if stop == "open" else int(stop)
            )
            # A null pointer means the two complete paid windows are exactly
            # the originals, including all off-route payments of their callers.
            if windows == ref["calls"][key]:
                windows = None
            elif accepted:
                raise AssertionError(f"Admitted caller {key} changed on donor {donor}")
            calls[key] = windows
        rows.append(dict(homes=homes, counterChanges=changes, calls=calls))
    if accepted:
        for h in gates:
            assert bytes(source0.words(h)) == bytes(source2.words(h))
            assert rows[0]["homes"][str(h)] == rows[1]["homes"][str(h)]
            if mask == 0:
                assert list(source0.journal(h)) == list(source2.journal(h))
        assert rows[0] == rows[1]
    return {"0": rows[0], "2": None if rows[0] == rows[1] else rows[1]}


def run(read_frame=compare_frames):
    references = load(zero["DELIVERED"] / "reports.json.gz")
    boundary = load(CONSENSUS / "boundary_survey/books.json.gz")
    enrolled = load(HERE.parent / "receipts.json.gz")
    cold = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    start = rig["point"](cold)
    results = {}
    for key, sites, cuts, gates, placement, _, raw in rig["cases"]():
        if key not in boundary:
            continue
        seed, m, arm = key.split("/")
        assert seed == "1500" and len(gates) == 40
        mask = int(m)
        region = cuts[8][0]
        base = radial["settle"](
            cold,
            [pair[(mask >> j) & 1] for j, pair in enumerate(radial["switches"](cold))],
        )
        assert rig["since"](base, start) == placement
        basepoint = rig["point"](base)
        early, late = (rig["funding"](raw[k]) for k in ("early", "late"))
        wired, ref = rig["wiring"](sites, gates), references[key]["before"]
        prior = bytes(base.words(2)[start[2] :])
        reading = {}
        for accepted in (True, False):
            banks = []

            def save(bank, report):
                width = report["receiverCredits"][1] - report["receiverCredits"][0]
                assert width == (526 if arm == "baseline" else 527) - int(not accepted)
                # Freeze the actual bank at this reporting cut. The source
                # and its paid herald finish on the undisturbed parent.
                banks.append(radial["reserve"](bank, {}))

            choose0 = next(
                g
                for g in crossed["GATES"]
                if enrolled[f"{arm}/{m}/{g}"]["immediate"] == accepted
            )
            active2 = two["classify"](prior)
            choose2 = (
                active2
                if accepted
                else next(g for g in ("twelve", "thirteen") if g != active2)
            )
            bins = {4: {}, 43: {}}
            left = zero["trial"](
                base,
                int(start[0]),
                int(cold.credit[0]),
                region,
                gates,
                early,
                late,
                wired,
                choose0,
                ref,
                raw,
                bins,
                526 if arm == "baseline" else 527,
                admit=lambda policy, words, sixth: crossed["choose"](words, sixth)
                == policy,
                observe_report=save,
            )
            right = two["trial"](
                base,
                prior,
                region,
                gates,
                wired,
                early,
                late,
                choose2,
                arm,
                raw,
                ref,
                bins,
                observe_report=save,
            )
            assert left["immediate"] == accepted and right["extraHeld"] == int(
                not accepted
            )
            assert (
                left["herald"]["sourcesAt4"]
                == right["herald"]["sourcesAt4"]
                == [13] * (1 + int(accepted)) + [15]
            )
            if accepted:
                assert left["prefixClasses"] == right["prefixClasses"]
            name = "early" if accepted else "deferred"
            reading[name] = read_frame(
                banks, basepoint, gates, region, mask, accepted, boundary[key]
            )
        results[key] = reading
    assert len(results) == 32
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    output = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if args.record:
        dst.write_bytes(gzip.compress(output, mtime=0))
    assert output == gzip.decompress(dst.read_bytes())
    print(
        "Verified both donor remounts on 32 settings, including their deferred controls."
    )
