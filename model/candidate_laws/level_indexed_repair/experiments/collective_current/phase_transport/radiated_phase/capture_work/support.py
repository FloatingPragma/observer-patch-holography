"""Initial physical support for the work bids and the clock-gated downstream reading."""
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
STUDY = run_path(str(HERE / "read.py"))
PRIOR = run_path(str(HERE.parent / "support/read.py"))
ROOT = HERE.parent / "support"


def main():
    g = PRIOR["G"]
    assert g["signature"](g["expected"]()) == json.loads((ROOT / "geometry.json").read_text())
    original = PRIOR["load"](ROOT / "layers.json.gz")
    campaigns = STUDY["archive"](HERE / "receipts.json.gz")
    extent = PRIOR["extent"]
    worst = {}
    for key, row in campaigns.items():
        reverse, delay, arm = key.split("/")
        delay = int(delay)
        registered = original[f"0/{delay}/{arm}/0"]
        assert registered["paid"] == row["early"]
        source_sites = {65180, 65183}
        for t in row["early"]:
            source_sites.update(int(v) for v in t[:2])
        guard = max(extent(v, registered["gate"]) for v in source_sites)
        assert registered["gate"] == 4*delay and guard <= 11
        for mode in ("pass", "clock_release"):
            panel = row["panels"][mode]
            layers = panel["layers"]
            assert layers[0][0] == registered["gate"]
            assert [r[0] for r in layers] == list(range(layers[0][0], layers[-1][0]+1))
            for j, u in enumerate(row["ids"]):
                clock = row["clocks"][j]
                slot = 3+row["priority"][str(u)].index(clock)
                word = bytes.fromhex(panel["books"][str(u)])
                windows = STUDY["windows"](word, slot)
                lengths = [r[j+1] for r in layers]
                assert lengths == sorted(lengths) and lengths[-1] == len(word)
                for left, right in zip(lengths, lengths[1:]):
                    contact = word[left:right]
                    assert len(contact) <= 3
                    assert all(k<3 for k in contact) or all(3<=k<6 for k in contact)
                for tick in range(2+2*j+delay, 4+2*j+delay):
                    # The first issue after the enrolled intake attests to
                    # its completion and needs only this register's history.
                    _, cut, _ = windows[tick-1]
                    version = cut+1
                    close = next(r[0] for r in layers if r[j+1] >= version)
                    radius = max(guard, extent(u, close-1))
                    assert all(extent(v,close-2) <= radius for v in row["near"][str(u)])
                    assert radius <= 44
                    if "clock_release" == mode and j == 2:
                        worst[delay,tick] = max((close,radius), worst.get((delay,tick),(0,0)))
    assert set(worst) == {(0,6),(0,7),(1,7),(1,8)}
    for key,result in sorted(worst.items()):
        print("Delay, local tick",key, "last layer, sufficient radius", result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
