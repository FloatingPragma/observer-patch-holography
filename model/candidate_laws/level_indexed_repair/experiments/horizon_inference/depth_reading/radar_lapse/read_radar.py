"""Read local beacon journals and predict pulse spacing from the first echo."""

import argparse
from fractions import Fraction
import gzip
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import first, read

PIXEL_AREA = Fraction(1631, 1000)


def load_archive(name):
    return json.loads(gzip.decompress(name.read_bytes()))


def endpoint(row, which):
    ep = dict(row[which])
    for field in ("near", "priority"):
        ep[field] = [int(i) for i in ep[field]]
    return int(ep["station"]), read(ep)


def date_intervals(row):
    caller, caller_book = endpoint(row, "caller")
    beacon, beacon_book = endpoint(row, "responder")
    dates = {}
    for bit in (2, 4, 8, 16):
        sender, receiver = (caller, beacon) if bit < 8 else (beacon, caller)
        src, dst = (caller_book, beacon_book) if bit < 8 else (beacon_book, caller_book)
        path = row["chains"][str(bit)]
        assert path and int(path[0][0]) == sender and int(path[-1][1]) == receiver
        for i, hop in enumerate(path):
            assert hop[-1] & bit and hop[8] > 0
            if i:
                prev = path[i-1]
                assert int(prev[1]) == int(hop[0]) and prev[6] < hop[3] and prev[7] <= hop[4]
        h = path[0]
        issue = src[h[3]-1]
        assert issue == [h[3], h[4], False, h[2], int(h[1]), h[8], h[9]]
        # Several first issues at one credit can carry the same pulse.
        assert first(src, bit, False)[1] == issue[1]
        h = path[-1]
        hit = first(dst, bit, True)
        assert hit == [h[6], h[7], True, h[5], int(h[0]), h[8], h[9]]
        dates[bit] = (issue[1], hit[1])
    (send, hear), (send2, hear2), (answer, back), (answer2, back2) = dates.values()
    assert 0 <= answer - hear == answer2 - hear2 and back - send == back2 - send2
    assert send2 > send and hear2 > hear
    return dict(caller=caller, responder=beacon, callerPeriod=send2-send,
                beaconPeriod=hear2-hear, firstEcho=back-send, beaconWait=answer-hear,
                callerBack1MinusSend2=back-send2, beaconHear2MinusAnswer1=hear2-answer)


def forecast(level, echo, dwell):
    # Work in central Planck times. x = c times half the light-only trip / R.
    # The relative lapse is sech(x); the remote dwell costs dwell*cosh(x) at 0.
    diameter = math.sqrt(20 * 4**level * float(PIXEL_AREA) / math.pi)
    lo, hi = 0.0, echo / diameter
    if dwell > echo or dwell < 0:
        raise ValueError("Impossible recorded dwell under this static model")
    for _ in range(100):
        mid = (lo + hi) / 2
        if diameter * mid + dwell * math.cosh(mid) > echo:
            hi = mid
        else:
            lo = mid
    x = (lo + hi) / 2
    # This gives the tiny positive Level 202 deficit without subtracting near-equals.
    return 1 / math.cosh(x), 2 * math.sinh(x / 2)**2 / math.cosh(x)


def scan(row):
    level = row["level"]
    d = date_intervals(row)
    T, b = d["firstEcho"], d["beaconWait"]
    sent, heard = d["callerPeriod"], d["beaconPeriod"]
    lapse, deficit = forecast(level, T, b)

    # If every event can fall anywhere in [credit,credit+1], a difference
    # of two event dates can move by one tick. Try the smallest allowed
    # remote/caller rate. Every larger rate makes the maximum dwell shorter.
    lower = Fraction(heard-1, sent+1)
    assert 0 < lower <= 1
    echo_bound = T - 1 - Fraction(b + 1, 1) / lower
    # Cross the second outward pulse with the first reply. In caller ticks,
    # total light transit = (back1-send2) + (hear2-answer1)/lapse.
    local_gap = d["beaconHear2MinusAnswer1"] - 1
    remote_in_caller_ticks = local_gap if local_gap >= 0 else local_gap / lower
    crossed_bound = d["callerBack1MinusSend2"] - 1 + remote_in_caller_ticks
    transit = max(0, echo_bound, crossed_bound)
    # cosh x >= 1+x²/2; pi>3 supplies an exact rational upper bound.
    x2 = 3 * transit**2 / (20 * 4**level * PIXEL_AREA)
    upper = 1 / (1 + x2 / 2)
    return dict(level=level, condition=row["condition"], **d,
                forecastBeaconPeriod=round(sent*lapse, 5),
                forecastFractionalShortfall=format(deficit, ".7g"),
                firstEchoTransitLowerBound=str(max(0, echo_bound)),
                crossedTransitLowerBound=str(max(0, crossed_bound)),
                minimumAllowedLapse=str(lower), staticUpperIfAllowed=str(upper),
                excludedWithOneCreditWindows=(upper < lower))


def main():
    near = load_archive(HERE / "near.json.gz")
    original = load_archive(HERE.parent / "tickets.json.gz")
    far = [r for r in original if r["condition"] in ("prompt", "wait")]
    local = json.loads((HERE.parent / "local-202.json").read_text())["runs"]["prompt"]
    rows = []
    for mount, source in (("near", near), ("corner", far), ("local", [local])):
        for row in source:
            rows.append(dict(mount=mount, **scan(row)))
    def mechanics(row):
        return bytes(word & 7 for word in bytes.fromhex(row["caller"]["words"]))
    for r in near:
        partner = next(row for row in far if (row["level"], row["condition"]) == (r["level"], r["condition"]))
        assert mechanics(r) == mechanics(partner)
    assert all(r["callerPeriod"] == r["beaconPeriod"] == 6 for r in rows)
    for r in rows:
        if r["condition"] == "wait":
            prompt = next(p for p in rows if p["mount"] == r["mount"] and p["level"] == r["level"]
                          and p["condition"] == "prompt")
            assert r["firstEcho"] - prompt["firstEcho"] == r["beaconWait"] - prompt["beaconWait"] == 3
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions must be enabled")
    results = main()
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(results, indent=2) + "\n")
    else:
        assert results == json.loads(path.read_bytes())
    for r in results:
        print(r["level"], r["mount"], r["condition"], r["firstEcho"], r["beaconWait"],
              r["forecastBeaconPeriod"], r["forecastFractionalShortfall"],
              r["excludedWithOneCreditWindows"])
