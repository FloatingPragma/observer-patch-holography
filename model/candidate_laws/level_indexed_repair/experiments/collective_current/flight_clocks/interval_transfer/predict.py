"""Freeze a missing station's comparisons without reading its flight records."""

from itertools import combinations
from pathlib import Path
from hashlib import sha256
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .replies import reconcile
    from .comparison import Panel, Comparison, calibrate
else:
    sys.path.insert(0, str(HERE))
    from replies import reconcile
    from comparison import Panel, Comparison, calibrate

TARGETS = (34, 76, 86, 201)


def load(filename):
    data = (HERE / filename).read_bytes()
    return json.loads(gzip.decompress(data) if str(filename).endswith(".gz") else data)


def estimate(early, sent, admitted, other, receiver, refine=False):
    assert str(receiver) not in other
    panel = Panel(early, other, sent)
    clock = Comparison(panel, admitted)
    tickets = sorted(
        k
        for k, dest in panel.contacts.items()
        if dest == receiver and panel.issues[k].immediate
    )
    refined = reconcile(receiver, early, sent, panel, clock, admitted) if refine else {}
    results = []
    for a, b in combinations(tickets, 2):
        if a[0] == b[0]:
            continue
        order = 1 if panel.before(a, b) else -1 if panel.before(b, a) else None
        measured = None
        if all((t[0], receiver) in admitted for t in (a, b)):
            measured = clock.interval(panel.issues[a].mark, panel.issues[b].mark).sign()
        call = [list(a), list(b), measured, order]
        if refine:
            choices = refined[a, b]
            assert measured is None or choices == {measured}
            call.append(sorted(choices))
        results.append(call)
    return results


def predict(data, refine=False):
    admitted, calibration = calibrate(data["early"])
    print(calibration)
    calls = []
    for trial in data["trials"]:
        if trial["reference"] is None or trial["extra"] is None:
            calls.append(None)
            continue
        forecasts = {}
        for h in TARGETS:
            other = {i: words for i, words in trial["words"].items() if int(i) != h}
            forecasts[str(h)] = estimate(
                data["early"], data["sent"], admitted, other, h, refine
            )
        calls.append(forecasts)
    return dict(calibration=calibration, calls=calls)


def store(path, value):
    raw = (json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if "--record" in sys.argv:
        with (HERE / path).open("xb") as file:
            file.write(raw)
    assert (HERE / path).read_bytes() == raw
    print(path, sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay.")
    data = load("trials.json.gz")
    if "--more" in sys.argv:
        data["trials"] = load("followup.json.gz")
        store("followup-forecast.json", predict(data, True))
    else:
        store("forecast.json", predict(data))
