"""Bound every original clock cut and the complete two-switch science visit."""

from bisect import bisect_left
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "support/read.py"))
GUARD = PRIOR["extent"]
GEOMETRY = PRIOR["G"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def bound(row, original, sites, archive, science):
    prefix = row["prefix"]
    length = len(bytes.fromhex(prefix["62737"]))
    lengths = original["lengths"]
    layer = bisect_left(lengths["62737"], length)
    assert lengths["62737"][layer] == length > lengths["62737"][layer - 1]
    assert layer % 2 == 1
    last = layer + int(science)
    for name in lengths.keys() & prefix.keys():
        beginning = bytes.fromhex(prefix[name])
        ending = bytes.fromhex(row["untouched"][name]) if science else b""
        assert len(beginning) == lengths[name][layer]
        assert len(beginning + ending) == lengths[name][last]
        assert bytes.fromhex(original["words"][name]).startswith(beginning + ending)
    source = {65180, 65183}
    assert original["paid"] == archive["early"]
    for ticket in original["paid"]:
        source.update(map(int, ticket[:2]))
    controlled = max(GUARD(u, original["gate"]) for u in source)
    assert controlled <= 11
    sensors = max(GUARD(u, last) for u in (62832, 63112))
    all_sites = max(GUARD(u, last) for u in sites)
    return layer, max(controlled, sensors), max(controlled, all_sites)


def main():
    area = HERE.parent / "support"
    assert GEOMETRY["signature"](GEOMETRY["expected"]()) == json.loads(
        (area / "geometry.json").read_text())
    data = load(HERE / "switches.json.gz")
    original = load(area / "layers.json.gz")
    wide = load(HERE.parent / "wider.json.gz")
    sites = tuple(map(int, data["chart"]))
    maxima = {}
    for key, rows in data["science"].items():
        reverse, delay, arm = key.split("/")
        source = wide[f"202/44/{reverse}/{delay}"][arm]
        earlier = original[f"0/{delay}/{arm}/0"]
        assert earlier["gate"] == 4 * int(delay)
        for tick, row in rows.items():
            result = bound(row, earlier, sites, source, True)
            assert result[-1] <= 44
            assert maxima.setdefault((delay, tick), result) == result
    assert maxima["0", "7"] == (25, 38, 40)
    assert maxima["1", "8"] == (29, 42, 44)
    calibration = bound(data["commissioning"]["cut"], original["0/0/blank/0"], sites,
                        wide["202/44/0/0"]["blank"], False)
    assert calibration[-1] <= 44
    print("Source delay and receiver tick; layer before science, two-sensor radius, full-panel radius")
    for key in sorted(maxima):
        print(key, maxima[key])
    print("Independent injected-dose calibration cut:", calibration)


if __name__ == "__main__":
    assert __debug__
    main()
