"""Send 153's reading to 93 and return their joint verdict to 153 on the same bank."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = HERE.parents[5] / "boundary_survey"
mount = run_path(str(SURVEY / "acquire.py"))
rig = mount["rig"]
SHORT = (153, 118, 87, 60, 39, 22, 41, 64, 93)
LONG = (153, 118, 87, 58, 37, 20, 39, 22, 41, 64, 93)
STATIONS = sorted(set(SHORT) | set(LONG))
WITNESS = (60, 87, 118, 153)


def receipts(bank, home, since, senders, sites):
    doors = {3 + sites[home]["priority"].index(s) for s in senders}
    return sum((b & 7) in doors for b in bank.words(home)[since[home] :])


def fund(bank, grants):
    versions = rig["point"](bank)
    keys = [(h, int(versions[h])) for h in grants]
    before = {k: tuple(bank.funding_log.get(k, ())) for k in keys}
    rig["take"](bank, grants, limit=0)
    for h, version in keys:
        assert tuple(bank.funding_log[h, version]) == before[h, version] + (grants[h],)
    return versions


def transmit(bank, sites, path, symbol):
    """Each station hears its predecessor, then spends three ordinary issues per count."""
    endpoints = (path[0], path[-1])
    words, marks, observed = [], [], []
    for grant, value in [(10, symbol), (2, 3 - symbol)]:
        start = fund(bank, {h: grant for h in STATIONS})
        marks.append(
            {h: [int(start[h]), int(bank.credit[h]), grant] for h in endpoints}
        )
        for j, home in enumerate(path):
            if j:
                value = receipts(bank, home, start, [path[j - 1]], sites)
            if home != path[-1]:
                rig["pay"](bank, array("i", [home]) * (3 * value))
        observed.append(value)
        words.append(rig["since"](bank, start))
    end = fund(bank, dict.fromkeys(endpoints, 1))
    marks.append({h: [int(end[h]), int(bank.credit[h]), 1] for h in endpoints})
    assert observed == [symbol, 3 - symbol]
    return dict(words=words, marks=marks), observed[0]


def run():
    with gzip.open(SURVEY / "books.json.gz", "rt") as f:
        science = json.load(f)
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    entered = (93, 153)
    rows = {}
    for arm, mask, bank, _, _, gates, _, sites in mount["prefix"]["prepared_frames"]():
        if arm != "annulus":
            continue
        assert set(entered) <= set(gates)
        for route in (SHORT, LONG, WITNESS):
            assert all(v in sites[u]["near"] for u, v in zip(route, route[1:]))
        # Catchers never send during the aperture. Their marks give each one
        # a local way to delimit the science words, even with zero arrivals.
        trial = mount["radial"]["reserve"](bank, {229: 288, 93: 4, 153: 4})
        first = rig["point"](trial)
        marks = {h: [] for h in entered}
        for j in range(2):
            start = fund(trial, {229: 144, 93: 1, 153: 1})
            for h in entered:
                marks[h].append([int(start[h]), int(trial.credit[h]), 1])
            mount["move"](trial, {229: 144}, ring=region)
            assert (
                rig["since"](trial, start)
                == science[f"1500/{mask}/annulus"]["calls"]["229/open"][j]
            )
        stop = fund(trial, {93: 2, 153: 2})
        for h in entered:
            marks[h].append([int(stop[h]), int(trial.credit[h]), 2])
        local = {
            h: receipts(trial, h, first, set(sites[h]["near"]) & region, sites)
            for h in entered
        }
        assert max(local.values()) <= 1
        row = dict(scienceMarks=marks)
        for name, route in (("short", SHORT), ("long", LONG)):
            row[name] = {}
            for mode, symbol in (("report", 1 + local[153]), ("constant", 1)):
                continued = mount["radial"]["reserve"](trial, {h: 42 for h in STATIONS})
                left = fund(continued, {60: 1})
                first60 = [int(left[60]), int(continued.credit[60])]
                forward, at93 = transmit(continued, sites, route, symbol)
                verdict = int(bool(local[93] or at93 == 2))
                backward, at153 = transmit(continued, sites, route[::-1], 1 + verdict)
                assert at153 == 1 + verdict
                right = fund(continued, {60: 2})
                last60 = [int(right[60]), int(continued.credit[60])]
                my_issues = sum(
                    (w & 7) < 3 for w in continued.words(60)[left[60] : right[60]]
                )
                witness, at153 = transmit(
                    continued, sites, WITNESS, 1 + int(my_issues > 0)
                )
                assert at153 == 1 + int(my_issues > 0)
                row[name][mode] = dict(
                    forward=forward,
                    backward=backward,
                    witnessMarks60=[first60, last60],
                    witness=witness,
                )
        rows[mask] = row
    assert set(rows) == set(range(16))
    return rows


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Enable assertions for the acquisition.")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "relay-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(path.read_bytes())
    print(
        "Verified 16 continuing 229 surveys and 64 marked round trips over two relay paths."
    )
