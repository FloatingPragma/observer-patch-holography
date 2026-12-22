"""Independent counts and finite witnesses for the OW-04 and OW-05 review."""
import cmath
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path


OW = Path(__file__).resolve().parents[2]


def bank(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def binding(directory):
    entries = sorted(p for p in directory.rglob("*") if p.is_file()
                     and not any(s.startswith(".") or s == "__pycache__"
                                 for s in p.relative_to(directory).parts))
    text = "".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(directory).as_posix()}\n"
                   for p in entries)
    return hashlib.sha256(text.encode()).hexdigest()


def stability(directory):
    historical = bank(directory / "history.json.gz")
    n = historical["swaps_per_port_and_clicks_per_meter"]
    width = historical["simultaneous_terminal_probability_radius"]
    counts = []
    for lab in historical["labs"]:
        final = dict.fromkeys(("native", "quarter_exchange", "sector_erasure"), 0)
        seen = set()
        for lot in lab["flights"]:
            a, b = lot["unsealed_source_edge"]
            assert (a, b) not in seen
            seen.add((a, b))
            for window in lot["panels"]:
                for arm, reader in window["readers"].items():
                    x = reader["swap_plus"]
                    assert len(x) == 12 and all(0 <= v <= n for v in x)
                    found = (x[a] / n - width > 5/6
                             and all(y / n + width < 5/6 for j, y in enumerate(x) if j != a))
                    if arm == "native":
                        assert found
                    if window["visits"] == 150:
                        final[arm] += found
        assert len(seen) == 60 and tuple(final.values()) == (60, 0, 0)
        counts.append(final)
    assert len(counts) == 2
    pilots = bank(directory / "pilots.json.gz")
    inspected = 0
    for trial in pilots["settings"]:
        for basis in ("Z", "F"):
            for station in trial["arms"]["native"][basis]["stations"]:
                for endpoint in station:
                    assert len(endpoint) == 3 and all(x == 2**36 for x in endpoint)
                    inspected += len(endpoint)
        for estimates in trial["arms"]["smooth"]["overlapping"]["probabilities"]:
            witness = (2 + (1 - 2/3)**2) / 3 if trial["active"] else 1.
            assert all(abs(v - witness) < 1e-9 for v in estimates)
    assert inspected == 2880
    miss = -math.expm1(math.log(0.01/inspected)/2**36)
    allowance = 2*150*9*math.sqrt(4*miss)
    assert 1 - allowance > 5/6 > 2/3 + allowance
    return counts, 1 - allowance, 2/3 + allowance


def transfer_theory():
    # Native ++ projects each disjoint cross wire onto its symmetric part.
    # A fixed receiving-site order reverses the two occupied far wire labels.
    z = cmath.exp(2j * math.pi/3)
    readings = []
    for h in (1, -1):
        initial = [z**(-h*j) / math.sqrt(3) for j in range(3)]
        remote = [0j, initial[1]/2, initial[0]/2]
        cycle = sum(remote[(j+1)%3].conjugate()*remote[j] for j in range(3))
        readings.append(2*cycle.imag/math.sqrt(3))
    assert abs(readings[0] - readings[1] + 1/6) < 1e-13
    # Check F C F = C^-1 on every three-qutrit basis string.
    for word in itertools.product(range(3), repeat=3):
        for a, b in ((0, 1), (0, 2), (1, 2)):
            def swap(string):
                changed = list(string)
                changed[a], changed[b] = changed[b], changed[a]
                return tuple(changed)
            t = swap(word)
            assert swap(t[2:]+t[:2]) == word[1:]+word[:1]
    return readings[0] - readings[1]


def contrast(raw, schedule, station, strict=False, arm="native"):
    meter = int(strict)
    counts = raw[f"{arm}/{schedule}/{station}/{meter}"]
    assert sum(counts) == 2**24 and all(n >= 0 for n in counts)
    cells = 2 if strict else 3
    block = (len(counts)-1)//3
    words, rem = divmod(block, 3*cells)
    assert rem == 0 and words & (words - 1) == 0 and len(counts) == 1 + 3*block
    scores = []
    radii = []
    for hand in (1, 2):
        row = counts[1+hand*block:1+(hand+1)*block]
        signed, total = 0, 0
        for k, n in enumerate(row):
            end, reach = divmod(k % (3*cells), 3)
            if strict and end != 0:
                continue
            signed += (0, 1, -1)[reach]*n
            total += n
        scores.append(signed/total)
        radii.append(math.sqrt(2*math.log(2*4096/.01)/total))
    return scores[0]-scores[1], sum(radii)


def field(directory):
    raw = bank(directory / "counts.json.gz")
    assert len(raw) == 96 and all(sum(v) == 2**24 for v in raw.values())
    expected = transfer_theory()
    rows = []
    for lab in (0, 1):
        for schedule, strict, arm, prediction in (
                ("boundary_2", False, "native", expected), ("boundary_2", True, "native", 0),
                ("boundary_then_source", False, "native", expected),
                ("boundary_then_receiver", False, "native", 0), ("boundary_2", False, "phase_erased", 0)):
            reading, radius = contrast(raw, schedule, lab, strict, arm)
            assert abs(reading - prediction) <= radius
            rows.append((lab, schedule, strict, arm, round(reading, 7), round(radius, 7)))
    return rows


if __name__ == "__main__":
    for row, check in (("04", stability), ("05", field)):
        folder = OW / ("row_" + row) / "submission"
        if folder.is_dir():
            print("OW-" + row, binding(folder), check(folder))
