"""Decode the callers' raw journals, verify the cycle, and test the reserved reply time."""

from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def incoming(raw):
    return [word // 8 for word in bytes.fromhex(raw) if 3 <= word % 8 <= 5]


def first(words, bit):
    return next((i for i, m in enumerate(words, 1) if m & bit), None)


def verify(level):
    data = json.loads(gzip.decompress((HERE / f"books-{level}.json.gz").read_bytes()))
    cfg = data["plan"]
    home, remote = 0, cfg["target"]
    sink, near, rotor = data["sink"], data["near"], data["hand"].copy()
    h = 0
    for _ in range(cfg["cut"]):
        side = rotor[h]
        rotor[h] = (side + 1) % 3
        dest = near[h][side]
        if dest != sink:
            h = dest
    assert h == home
    start = rotor.copy()
    ticket = set()
    heard = defaultdict(int)
    returned = {}
    for _ in range(cfg["period"]):
        side = rotor[h]
        rotor[h] = (side + 1) % 3
        assert (h, side) not in ticket
        ticket.add((h, side))
        dest = near[h][side]
        if dest == sink:
            continue
        h = dest
        heard[h] += 1
        if h != home and h not in returned:
            returned[h] = None
        if h == home:
            for who in returned:
                if returned[who] is None:
                    returned[who] = heard[home]
    assert h == home and rotor == start
    assert len(heard) == cfg["component"] and len(ticket) == 3 * len(heard)
    assert all(heard[u] == sum(v != sink for v in near[u]) for u in heard)
    assert set(returned) == set(heard) - {home}
    assert all(1 <= date <= cfg["homeDegree"] for date in returned.values())
    assert max(returned.values()) == cfg["homeDegree"]
    consent = {}
    target_dates = []
    for arm, (home_log, remote_log) in data["arms"].items():
        remote_receipts = incoming(remote_log)
        query = first(remote_receipts, 8)
        assert query is not None
        target_dates.append(query)
        consent[arm] = first(incoming(home_log), 16)
        assert len(incoming(home_log)) >= cfg["launch"] + 2 * cfg["homeDegree"]
    assert len(set(target_dates)) == 1
    assert consent["prompt"] == cfg["launch"] + returned[remote]
    assert consent["wait"] == consent["prompt"] + cfg["homeDegree"]
    assert consent["silent"] is None
    print(
        f"{level}: 0 launches at {cfg['launch']}; {remote} receives on {target_dates[0]}; "
        f"0 hears prompt/delayed/silent {consent['prompt']}/{consent['wait']}/silence. "
        f"The other {len(returned)} stations have a one-tour bound of {max(returned.values())} home receipts, "
        f"working-distance maximum {cfg['distance']}."
    )
    return consent


if __name__ == "__main__":
    for level in (0, 202):
        verify(level)
