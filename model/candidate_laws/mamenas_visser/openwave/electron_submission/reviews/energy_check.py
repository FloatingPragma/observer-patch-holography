"""Independent arithmetic on two public simulated observer count tables."""
import cmath
import gzip
import hashlib
import json
import math
from pathlib import Path
import re

OW = Path(__file__).resolve().parents[2]
RER = OW.parents[3]


def fingerprint(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hashed_files(file):
    return {name: checksum for checksum, name in
            (line.split("  ", 1) for line in file.read_text().splitlines())}


def custody(folder):
    names = sorted(str(p.relative_to(folder)) for p in folder.rglob("*")
                   if p.is_file() and not any(x.startswith(".") or x == "__pycache__"
                                              for x in p.relative_to(folder).parts))
    local = hashed_files(folder / "MANIFEST.sha256")
    assert set(names) == set(local) | {"MANIFEST.sha256"}
    assert all(fingerprint(folder / n) == h for n, h in local.items())
    source = hashed_files(folder / "SOURCE_FILES.sha256")
    assert all(fingerprint(RER / n) == h for n, h in source.items())
    assert set(json.loads((folder / "SOURCES.json").read_text())) == set(source)
    receipt = json.loads((folder / "RECEIPT.json").read_text())
    assert all(fingerprint(folder / n) == h for n, h in receipt["source_sha256"].items())
    assert fingerprint(folder / "SOURCE_FILES.sha256") == receipt["source_files_manifest_sha256"]
    texts = (folder / "CHECKLIST.md").read_text()
    expected = {f"{a}{j}" for a, count in zip("ABCDEF", (7, 6, 7, 6, 6, 4), strict=True)
                for j in range(1, count + 1)}
    assert set(re.findall(r'^### ([A-F][1-7])\.', texts, re.M)) == expected
    words = len((folder / "CELL.md").read_text().split())
    assert words <= 65
    lines = "".join(f"{fingerprint(folder / n)}  {n}\n" for n in names)
    return {"dossier_sha256": hashlib.sha256(lines.encode()).hexdigest(), "files": len(names),
            "scientific_sources": len(source), "checklist_items": len(expected), "cell_words": words}


def bank(folder, name="COUNTS.json.gz"):
    with gzip.open(folder / name, "rt") as stream:
        return json.load(stream)


def receipt_energy(folder):
    payload = json.loads((folder / "INPUTS.json").read_bytes())
    n = payload["shots"]
    halfwidth = 8 * math.sqrt(math.log(2 * 216 / 0.01) / (2 * n))
    witness, resolved, parked_max = [], [], 0
    for lab in bank(folder)["labs"]:
        nresolved = 0
        for port, directions in lab.items():
            for direction, arms in directions.items():
                for arm, loads in arms.items():
                    means = {}
                    for load, table in loads.items():
                        values = [sum(col[k] for first in table for col in first) for k in range(3)]
                        assert sum(values) == n and min(values) >= 0
                        means[load] = (values[1] + 2 * values[2]) / n
                    mixed = sum((1 if load in ("00", "11") else -1) * value
                                for load, value in means.items())
                    if arm == "native":
                        nresolved += int(abs(mixed) > halfwidth)
                        if (port, direction) == ("4", "reverse"):
                            witness.append(mixed)
                    elif arm == "parked_turn":
                        parked_max = max(parked_max, abs(mixed))
        resolved.append(nresolved)
    assert resolved == [6, 6] and max(witness) < -0.048 and parked_max < halfwidth
    parked_starts, recipient, excess = 0, [], []
    samples = 2**20
    total_bound = 6 * math.sqrt(math.log(2*768/0.01) / (2*samples))
    for station in bank(folder, "BALANCE_COUNTS.json.gz")["labs"]:
        for port, arms in station.items():
            prep = payload["ports"][port]
            ray = [complex(*z) for z in prep["raw"]]
            means = [abs(sum(complex(*x).conjugate()*y for x, y in zip(axis, ray, strict=True)))**2
                     for axis in prep["level_vectors_cold_axial_upper"]]
            incoming = sum(k*p for k, p in enumerate(means))
            assert abs(incoming-1) < 5e-12
            for tag, loads in arms.items():
                for load, words in loads.items():
                    middle = total = starts = 0
                    for index, count in words:
                        route, dial_word = divmod(index, 27)
                        donor1, rest = divmod(dial_word, 9)
                        receiver, donor2 = divmod(rest, 3)
                        levels = donor1 + receiver + donor2
                        assert 0 <= route < 64 and count > 0
                        starts += count
                        middle += receiver * count
                        total += levels * count
                        if tag.endswith("parked_turn") and load.isdecimal():
                            assert levels == sum(map(int, load))
                            parked_starts += count
                    assert starts == samples
                    if port == "4" and tag.endswith("parked_turn") and load in ("02", "11", "20"):
                        first, second = map(int, load if tag.startswith("forward") else reversed(load))
                        expected = first/4 + second/2
                        assert abs(middle/starts - expected) < total_bound / 3
                        recipient.append((tag, load, middle/starts))
                    if port == "4" and tag.endswith("native") and load == "LL":
                        delta = total/starts - 2*incoming
                        excess.append((tag, delta))
                        assert delta > total_bound
    assert parked_starts == 150994944 and len(recipient) == 12 and len(excess) == 4
    return {"resolved": resolved, "port4_reverse_connected": witness, "connected_radius": halfwidth,
            "max_parked_abs_connected": parked_max, "sharp_parked_starts": parked_starts,
            "parked_port4_standards": recipient, "native_total_excess": excess,
            "joint_total_radius": total_bound}


def receipt_clock(folder):
    payload = json.loads((folder / "INPUTS.json").read_bytes())
    period, n = len(payload["word"]), payload["shots"]
    assert period == 84
    bins = [[cmath.exp(2j*math.pi*((t*k) % period)/period) for t in range(period)]
            for k in range(period)]
    radius = math.sqrt(4*math.log(2*10880/0.01)/n)
    weak, competitor, endpoint, hand_count = 1., 0., 0., 0
    winners = {}
    for lab in bank(folder)["labs"]:
        for settings in lab.values():
            for arm, stops in settings.items():
                decoded = []
                for labels in ((2,), (0, 1)):
                    deltas = []
                    for stop in stops:
                        xy = []
                        for hist in stop:
                            assert sum(map(sum, hist)) == n
                            xy.append(sum(hist[0][j] - hist[1][j] for j in labels)/n)
                        deltas.append(complex(*xy))
                    assert len(deltas) == period+1
                    endpoint = max(endpoint, abs(deltas[-1] - deltas[0]))
                    spec = sorted(((abs(sum(z*a for z, a in zip(deltas[:-1], fs, strict=True)))/period, k)
                                   for k, fs in enumerate(bins)), reverse=True)
                    biggest, k = spec[0]
                    next_peak = spec[1][0]
                    assert biggest-next_peak > 2*radius
                    decoded.append(k)
                    weak = min(weak, biggest)
                    competitor = max(competitor, next_peak)
                    hand_count += 1
                winners.setdefault(arm, set()).add(tuple(decoded))
    expect = {"native": (0, 0), "one_warm": (1, 1), "pair_warm": (0, 1),
              "every_booking_pair": (0, 0)}
    assert all(winners[arm] == {pair} for arm, pair in expect.items())
    assert hand_count == 64 and endpoint < 2*radius
    assert all((84*t) % period == 0 for t in range(period+1))
    return {"hands": hand_count, "cold_warm_bins": expect, "weakest_winner": weak,
            "strongest_competitor": competitor, "simultaneous_radius": radius,
            "endpoint_max_observed_drift": endpoint}


def challenge(dossier, row):
    """Retain each original-start denominator while altering the claimed observable."""
    import shutil
    import subprocess
    import sys
    import tempfile

    filename = "BALANCE_COUNTS.json.gz" if row == 2 else "COUNTS.json.gz"
    with tempfile.TemporaryDirectory() as temporary:
        sandbox = Path(temporary)
        for name in ("INPUTS.json", "COUNTS.json.gz", "headline.py"):
            shutil.copy2(dossier / name, sandbox / name)
        data = bank(dossier, filename)
        if row == 2:
            target = data["labs"][0]["4"]["forward/parked_turn"]["11"]
            counts = dict(target)
            index = next(i for i in counts if i // 3 % 3 < 2)
            counts[index] -= 1
            counts[index + 3] = counts.get(index + 3, 0) + 1
            target[:] = [[i, v] for i, v in sorted(counts.items()) if v > 0]
        else:
            cohorts = data["labs"][0]["4"]
            cohorts["one_warm"] = cohorts["native"]
        (sandbox / filename).write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
        try:
            (receipt_energy if row == 2 else receipt_clock)(sandbox)
        except AssertionError:
            pass
        else:
            raise RuntimeError("Independent arithmetic accepted the changed bank")
        result = subprocess.run([sys.executable, "-I", "-B", str(sandbox/"headline.py")],
                                capture_output=True, text=True, timeout=60)
        if result.returncode == 0 or "ValueError" not in result.stderr:
            raise RuntimeError("Author replay failed to detect the scientific change")
        return result.stderr.splitlines()[-1]


if __name__ == "__main__":
    work, clock = (OW / f"row_{n:02d}" / "submission" for n in (2, 3))
    print(json.dumps({"OW-02": custody(work) | receipt_energy(work) | {"mutation": challenge(work, 2)},
                      "OW-03": custody(clock) | receipt_clock(clock) | {"mutation": challenge(clock, 3)}}, indent=2))
