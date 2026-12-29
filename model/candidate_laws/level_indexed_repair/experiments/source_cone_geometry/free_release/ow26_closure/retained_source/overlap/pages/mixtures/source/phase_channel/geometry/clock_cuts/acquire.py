"""Take the complete local books and continuation registers at the double-exposure cut."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
PANEL = HERE.parents[1]
capture_panel = run_path(str(PANEL / "acquire.py"))["capture"]


def capture(width):
    shots = {}
    setup = {}

    def survey(rig, bank, source, message, _record):
        addresses = rig["homes"]
        assert len(addresses) == bank.a.sink and not bank.remaining and bank.settled
        assert all(rig["loc"](h) == i for i, h in enumerate(addresses))
        if not setup:
            setup.update(
                initialMask=rig["mesh"].mask[:-1].tolist(),
                dated=[addresses[0], addresses[bank.a.bea]],
                homes=addresses,
                groups=rig["src"]["groups"],
                hubs=rig["src"]["hubs"],
            )

            def contacts(ids):
                return [addresses[i] if 0 <= i < len(addresses) else None for i in ids]

            setup["ports"] = [
                [contacts(out), contacts(incoming)]
                for out, incoming in zip(
                    bank.near[:-1], bank.priority[:-1], strict=True
                )
            ]
        obs = {}
        for name in (
            "credit",
            "debit",
            "sent",
            "page",
            "known",
            "offer",
            "ack",
            "direct",
            "first",
        ):
            obs[name] = getattr(bank, name).tolist()
        obs["front"] = [
            bank.front[side, : bank.credit[h]].tolist()
            for side, h in enumerate((0, bank.a.bea))
        ]
        obs["journals"] = [bank.words(i).tobytes().hex() for i in range(len(addresses))]
        mechanics = {k: getattr(bank, k).tolist() for k in ("stock", "hand", "mask")}
        mechanics["lane"] = int(bank.progress[0]) % 2
        mechanics["quiet"] = int(bank.progress[1])
        (z,) = (h for h in addresses if str(h).endswith("364096"))
        sites = [z, rig["w"], rig["src"]["groups"][1][1]]
        watches = {}
        for mode in ("early", "late"):
            drives = [z] * 16
            drives.insert(0 if mode == "early" else len(drives), 25)
            frames = []
            live = bank
            for h in drives:
                live = rig["give"](live, [h])
                frames.append(
                    [
                        [
                            int(live.credit[rig["loc"](v)]),
                            live.known[rig["loc"](v)].tolist(),
                            live.page[rig["loc"](v)].tolist(),
                        ]
                        for v in sites
                    ]
                )
            watches[mode] = frames
        shots[source + "/" + message] = {
            "observed": obs,
            "continuation": mechanics,
            "watches": watches,
        }

    old = capture_panel(width, on_report=survey)
    archived = json.loads(gzip.decompress((PANEL / "books.json.gz").read_bytes()))[
        str(width)
    ]
    assert old["shots"] == archived["shots"]
    return dict(setup=setup, shots=shots)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    raw = json.dumps(
        {str(w): capture(w) for w in (3, 5)}, sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / "cuts.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as handle:
            handle.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Reproduced all registered local histories and continuation arrays on both collars."
    )
