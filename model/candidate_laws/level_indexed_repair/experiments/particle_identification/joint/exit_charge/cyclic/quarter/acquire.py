"""Reacquire unrestricted quarter preparations, unmarked test tickets and source-off twins."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "acquire.py"))
SELECTION = runpy.run_path(str(HERE / "selection.py"))
LAB, RING, RIM = (OLD[k] for k in ("LAB", "RING", "RIM"))


def run(width, held=False):
    mesh, ids, initial = OLD["PARENT"]["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    region = set(RING)
    front = set(RING)
    for _ in range(4):
        front = {v for u in front for v in LAB.chart(u)} - region
        region |= front
    park = sorted(u for u in front if not LAB.drain(u // 2))[:9]
    assert len(park) == 9 and all(u in ids for u in park)
    selected = set(SELECTION["held_pair"]())
    _, _, openings, _ = SELECTION["calibration"]()
    if held:
        _, openings, _ = SELECTION["transfer_pair"]()
    sites, groups, enrollment = {}, {}, {}

    def pulse(bank, donors):
        old = bank.credit + bank.debit
        filled = [ids[u] for u in donors]
        after = LAB.reserve(bank, filled)
        LAB.advance_reserved(after, filled)
        assert after.settled
        result = {}
        for i in np.flatnonzero(after.credit + after.debit != old):
            u = names[i]
            assert u not in park
            out = list(LAB.chart(u))
            inc = [names[v] for v in after.priority[i] if v >= 0]
            assert set(inc) == {v for v in out if not LAB.drain(v // 2)}
            assert sites.setdefault(u, [out, inc]) == [out, inc]
            words = after.words(i)[old[i] :].tobytes()
            for b in words:
                if b < 3:
                    assert after.near[i, b] == (
                        mesh.sink if LAB.drain(out[b] // 2) else ids[out[b]]
                    )
            result[u] = words.hex()
        return after, result

    for h in openings:
        hands = mesh.hand.copy()
        hands[[ids[u] for u in RING]] = h
        for u, v in zip(RING, RIM, strict=True):
            hands[ids[v]] = (LAB.chart(v).index(u) + 1) % 3
        cold = LAB.Settlement(replace(mesh, hand=hands, stock=initial)).advance()
        assert cold.settled and not np.any(cold.credit + cold.debit)
        name = "".join(map(str, h))
        if held:
            tests = []
            for i in SELECTION["PROBES"]:
                interim, a = pulse(cold, [RING[i]])
                _, b = pulse(interim, [RING[i]])
                tests.append([a, b])
            enrollment[name] = tests
        live = cold
        drives, trials = [], []
        for n in range(5):
            parked, deposit = pulse(live, park[: 8 - 2 * n])
            assert not deposit
            assert all(
                parked.stock[ids[u]] == (i < 8 - 2 * n) for i, u in enumerate(park)
            )
            quiet, blank = pulse(parked, [park[-1]])
            assert quiet.stock[ids[park[-1]]] == 1 and not blank
            _, science = pulse(parked, [RING[1]])
            record = {"blank": blank, "science": science}
            if h in selected:
                record["cal"] = [
                    pulse(parked, [RING[i]])[1] for i in SELECTION["PROBES"]
                ]
            trials.append(record)
            if n < 4:
                live, first = pulse(live, [RING[0]])
                live, second = pulse(live, [RING[3]])
                drives.append([first, second])
        groups[name] = [drives, trials]
    result = dict(ring=RING, rim=RIM, park=park, roster=sites, groups=groups)
    if held:
        result["enrollment"] = enrollment
    return result


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--held-only"}:
        raise SystemExit(
            "Enable assertions. --record creates missing archives. --held-only runs the independent holdout."
        )
    for held in (True,) if "--held-only" in sys.argv else (False, True):
        data = run(5, held)
        assert data == run(8, held)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        out = HERE / ("held.json.gz" if held else "books.json.gz")
        if "--record" in sys.argv and not out.exists():
            with out.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(out.read_bytes()) == raw
    print(
        "The requested native settings and source-off controls match on both physical collars."
    )
