"""Verify the remote two-cut words and held intervals independently of propagation."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
earlier = json.loads((HERE.parents[3] / "energy_closure/readings.json").read_bytes())
arms = data["arms"]
for trial in arms.values():
    for phase in trial["phases"].values():
        sent, rx = Counter(), Counter()
        for owner, page in phase.items():
            u = int(owner)
            for word in bytes.fromhex(page["words"]):
                op, mask = word % 8, word // 8
                if op < 3:
                    sent[u, page["near"][op], mask] += 1
                else:
                    rx[page["priority"][op - 3], u, mask] += 1
        assert sent == rx

for i, side in enumerate(("left", "right")):
    trial = arms[f"{side}/1/coupled"]
    transport = trial["remoteHeld"]
    bits = []
    for j in transport["slotBits"]:
        local = transport["issuedPages"][j]
        received = [
            local["priority"][w % 8 - 3]
            for w in bytes.fromhex(local["words"])
            if w % 8 >= 3
        ]
        bits.append({(2766, 2764, 3108): 1, (2764, 2766, 3108): 0}[tuple(received)])
    words = [
        sum(b << k for k, b in enumerate(bits[q : q + 24]))
        for q in range(0, len(bits), 24)
    ]
    assert words == transport["decoded"] == trial["words"]["56/1"]
    for j, cut in enumerate(("32", "64")):
        previous = earlier["arms"]["original"]["apertures"][cut]["populations"]
        for k, mag in enumerate((8, 64)):
            assert (
                trial["words"][f"{mag}/1"][2 * j : 2 * j + 2]
                == previous[4 * k + 2 * i : 4 * k + 2 * i + 2]
            )
    for muted in (0, 1):
        row = arms[f"{side}/{muted}/clamp"]
        assert row["meter"] == arms[f"left/{muted}/clamp"]["meter"]
        assert row["words"] == arms[f"left/{muted}/clamp"]["words"]
assert arms["local/1/clamp"]["words"] == arms["left/1/clamp"]["words"]
assert all(not any(l) for l in arms["sham/1/clamp"]["words"].values())
predicted = json.loads((HERE / "forecast.json").read_bytes())
gain = 2**23 - 1
for wiring in ("coupled", "reverse", "clamp", "off"):
    for divisor in (1, 2):
        dwell = Fraction(1, 16384 * divisor)
        error = (
            1024 * (2048 * dwell) ** 4 / 288
            + Fraction(3, 2 * gain) / dwell
            + Fraction(1, 10**6)
        )
        plus, minus = (
            arms[f"{side}/1/{wiring}"]["words"][f"56/{divisor}"]
            for side in ("left", "right")
        )
        for i, cut in enumerate(("32", "64")):
            n = 2 * i
            measured = Fraction(
                8 * (plus[n + 1] - minus[n + 1]) - (plus[n] - minus[n]),
                6 * gain * dwell,
            )
            interval = [float(measured - error), float(measured + error)]
            assert interval == data["results"][wiring][f"56/{divisor}"][cut]
            if wiring == "coupled":
                lo, hi = predicted["currents"][cut]
                assert max(lo, interval[0]) <= min(hi, interval[1])
print(
    "The remote reader recovered all 192 enrolled bits. All sixteen earlier cut-8/64 words match."
)
