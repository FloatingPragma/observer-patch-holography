"""Two calibrated uniform inputs at the shifted analyser and phase π/2."""

from pathlib import Path
import json
import sys
import numpy as np
from ...unison_reply import packet
from .. import law
from ..watch import runs as watch
from . import runs, alternatives as alt, extra_runs as extra

HERE = runs.HERE
PLAN = HERE / "TRANSFER_PLAN.md"
BOOK, DATA = HERE / "transfer_receipts.json", HERE / "transfer.npz"


def cases():
    settings = {
        int(s): float(t)
        for s, t in (
            line.strip("|").split("|")
            for line in PLAN.read_text().splitlines()
            if line.startswith("| 202")
        )
    }
    for seed, a, b, arm, row in alt.options():
        for d in (-1, 1):
            yield f"{seed}-{d}", seed, a, b, arm, settings[seed] + d * 2e-6


def pins():
    return dict(
        previous=extra.pins(),
        receipt=packet.digest(extra.BOOK),
        driver=packet.digest(Path(__file__)),
        plan=packet.digest(PLAN),
    )


def generate(repo):
    tag = pins()
    rows, arrays = {}, {}
    with packet.collider(repo) as folder:
        for key, seed, a, b, original, u in cases():

            def source(stream):
                if stream == seed:
                    return extra.Inputs(seed, alt.setting(original, a))
                if stream == [seed, 638]:
                    return runs.Detector(stream, runs.settings(original, a), u)
                raise ValueError("unknown stream")

            opts = dict(source=source, phase=(a, np.pi / 2))
            raw = law.settle(0, seed, folder, **opts)
            late = law.simulate(0, seed, late=True, **opts)
            sig = packet.full_digest(raw)
            if raw[0] != late[0] or sig != packet.full_digest(late):
                raise ValueError("order")
            law.audit(*raw)
            i, t, h, seal = law.deliver(*raw, 0)
            extra.match((i, t, h), original, a)
            seals = [seal]
            for who in range(1, 20):
                m, x, y, s = law.deliver(*raw, who)
                if m != i or "seed" in i or s["active_sha256"] != seal["active_sha256"]:
                    raise ValueError("delivery")
                np.testing.assert_array_equal(y, h, strict=True)
                for ch in t:
                    np.testing.assert_array_equal(x[ch], t[ch], strict=True)
                seals.append(s)
            rows[key] = dict(uniform=u, writes=len(h), seals=seals, full=sig)
            arrays.update(
                {
                    key + "_" + name: v
                    for name, v in dict(
                        info=np.array(json.dumps(i, sort_keys=True)), hand=h, **t
                    ).items()
                }
            )
    if tag != pins():
        raise ValueError("inputs changed")
    packet.save(BOOK, DATA, dict(**tag, cases=rows), arrays)
    print(len(rows), sum(c["writes"] for c in rows.values()), "writes")


def read():
    probes = list(cases())
    rows = json.loads(BOOK.read_bytes())["cases"]
    archive = watch.deliveries(BOOK, DATA, pins(), probes)
    results = {}
    for (key, seed, a, b, original, u), (name, arm) in zip(
        probes, archive, strict=True
    ):
        if name != key or rows[name]["uniform"] != u:
            raise ValueError("input")
        extra.match(arm, original, a)
        z = results.setdefault(seed, dict(low=0.0, high=1.0, signs=[]))
        s = int(arm[2][1, a])
        z["signs"].append(s)
        if s > 0:
            z["low"] = max(u, z["low"])
        else:
            z["high"] = min(u, z["high"])
        if z["low"] >= z["high"]:
            raise ValueError("inconsistent probes")
    return results


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
