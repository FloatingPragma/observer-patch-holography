"""Predict the whole late flight from two earlier registered books."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "drive_read.py"))
load, peers = R["load"], R["peers"]
M, B, T, D, N, Y, Z, C, V = (
    R[k] for k in ("M", "B", "T", "D", "N", "Y", "Z", "C", "V")
)
decode = R["R"]["BASE"]["decode_prefix"]
STOP, TURN, FORK = 32676984, 32676991, 32676988


def directed(row):
    return Counter(
        (int(u), peers(int(u))[k])
        for u, raw in row.items()
        for k in bytes.fromhex(raw)
        if k < 3
    )


def predict(db, turn, setting):
    route = decode(db["flights"][f"{turn}/flight"], 1940)
    live = db["trials"][f"{turn}/flight/{setting}"]["books"]
    dark = db["trials"][f"{turn}/blank/{setting}"]["books"]
    traffic = Counter(zip(route, route[1:]))
    traffic.update(directed(live))
    traffic.subtract(directed(dark))
    assert min(traffic.values()) >= 0
    if setting == "separate/0/0":
        path = route
    elif setting == "separate/0/5":
        path = route[:-1] + [B, 32676874, 32676879]
    else:
        path = route[: route.index(FORK) + 1] + [TURN, STOP]
        assert path[-4:] == [TURN, FORK, TURN, STOP]
        assert not set(path).intersection((B, T, D, N, Y, Z, M))
        assert not set(path).intersection(R["Q"])
    assert +traffic == Counter(zip(path, path[1:]))
    return dark, live, path


def main():
    db = load(HERE / "drive.json.gz")
    predictions = {}
    for turn in (1, -1):
        for name in db["trials"]:
            if name.startswith(f"{turn}/flight/"):
                setting = name.split("/", 2)[-1]
                predictions[f"{turn}/{setting}"] = predict(db, turn, setting)
    measured = load(HERE / "reversed.json.gz")
    assert measured.keys() == predictions.keys() and len(measured) == 18
    for key, (before, raw, opening, after) in measured.items():
        dark, live, path = predictions[key]
        assert before == dark and decode(raw, 1940) == path
        detector = R["Detector"]([], key.split("/")[1])
        assert detector.price(opening, STOP) == (0, 0)
        assert detector.price(after, STOP) == (int(path[-1] == STOP), 0)
        if "/V-first/" in key:
            assert detector.payers(before) == [C, V] and detector.payers(live) == [V, C]
        if "/C-first/" in key:
            assert detector.payers(before) == detector.payers(live) == [C, V]
    print(
        "All 18 late launches match the predicted path. M reverses order at fixed directed counts with V priority."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
