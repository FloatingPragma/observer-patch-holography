"""Read the four contrasts from signed reports and phase pairs alone, without the Collider."""

from copy import deepcopy
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path


def read(book):
    owners = book["home_owners"]
    panels = {p["host"]: p["ports"] for p in book["panels"].values()}
    floor = book["trigger_divisions"]
    duration = {}

    def phase(host, event):
        seq = book["hand_calibrations"][str(host)]["signed_divisions"]
        points = zip(seq, seq[1:])
        matches = [
            n
            for n, (x, y) in enumerate(points, 1)
            if max(abs(event["pair"][0] - x), abs(event["pair"][1] - y)) <= 2
        ]
        assert len(matches) == 1
        return matches[0]

    def delay(host):
        return max(len(p["relay_path"]) for p in panels[host])

    def reception(host, reading, sign):
        ports = panels[host]
        rows = reading["signed_endpoint_rows"]
        assert rows
        for n, samples in enumerate(rows, 1):
            oriented = sum(
                port["boundary_orientation"] * v
                for port, v in zip(ports, samples, strict=True)
            )
            impulse = -sign * oriented
            if n < len(rows):
                assert impulse + len(ports) < floor
            else:
                assert impulse - len(ports) > floor
        return len(rows) + delay(host) - 1

    for rec in book["records"]:
        i, j = rec["home"], rec["reflector"]
        times = []
        assert (i, j) not in duration
        orders = [(1, 0, True), (1, delay(j), True), (-1, 0, True), (1, 0, False)]
        for trial, (sign, wait, reply) in zip(rec["trials"], orders, strict=True):
            assert (
                trial["sign"],
                trial["extra_remote_wait"],
                trial["reply_enabled"],
            ) == (sign, wait, reply)
            capture = trial["phase"]
            elapsed = phase(i, capture["return_or_stop"]) - phase(i, capture["launch"])
            remote = reception(j, trial["far"], sign)
            if reply:
                assert capture["echo"]
                back = reception(i, trial["home"], sign)
                assert remote + wait + back == elapsed
                times.append(elapsed)
            else:
                assert (
                    not capture["echo"] and "home" not in trial and elapsed > max(times)
                )
        fast, slow, reverse = times
        assert fast == reverse and slow > fast
        duration[i, j] = 2 * fast - slow - delay(i)
    assert set(duration) == set(permutations(owners, 2))
    lower = []
    error = Fraction(97, 100)
    for k, i in enumerate(owners):
        a, x, b = [duration[i, owners[(k + m) % 4]] for m in (1, 2, 3)]
        assert min(a, x, b) > error
        lower.append((x - error) ** 2 - (a + error) ** 2 - (b + error) ** 2)
    return lower


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    book = json.loads(Path(__file__).with_name("readings.json").read_text())
    # Erase the predictions, timestamps and reductions before the second reading.
    for key in ("corrected_returns", "selection", "squared_margins", "controls"):
        del book[key]
    for rec in book["records"]:
        for key in ("raw_durations", "corrected_echo"):
            del rec[key]
        for case in rec["trials"]:
            for event in ("launch", "return_or_stop"):
                del case["phase"][event]["index"]
            for leg in ("far", "home"):
                if leg in case:
                    del case[leg]["first_sample"], case[leg]["host_trigger"]
    margins = read(book)
    assert margins == [Fraction(191, 10000)] * 4
    for fault in ("pulse", "clock", "gain"):
        broken = deepcopy(book)
        t = broken["records"][0]["trials"][0]
        if fault == "pulse":
            last = t["home"]["signed_endpoint_rows"][-1]
            last[:] = [0] * len(last)
        elif fault == "clock":
            t["phase"]["return_or_stop"]["pair"] = [0, 0]
        else:
            t["phase"]["return_or_stop"]["pair"] = t["phase"]["launch"]["pair"]
        try:
            read(broken)
        except AssertionError:
            continue
        raise AssertionError(f"Missed control: {fault}")
    print("Four worst-case contrasts:", *[str(x) for x in margins])
