"""Repeat the same two-lag comparison on complete-sphere primary preparations."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import complete, follow, long
from ...runner import check

HERE = Path(__file__).parent
ENDS = (1536, 6144, 13952, 49152)
STOPS = (0, 1, 2, 4, *ENDS)


def verify(a, series, reference):
    """Check the reduction to a common local order against the actual owner IDs."""
    for entry in follow.release(a, reference):
        np.testing.assert_allclose(
            series[entry["count"], 2:7],
            [
                entry[x]
                for x in ("lower", "occupied", "odd", "copied_lower", "copied_occupied")
            ],
            atol=1e-12,
            rtol=0,
        )


def read(path, traces=None):
    raw = path.read_bytes()
    source = json.loads(raw)
    records = {}
    examples = []
    lookup = {}
    signals = {}
    assert source["release"] == "20261203-electric-seams-v1"
    for level, s in zip(complete.PINS, source["spheres"], strict=True):
        assert s["manifest_sha256"] == complete.PINS[level] and s["level"] == level
        assert s["paired_clock_samples"] == 0 and s["home"][:2] == [0, 3]
        assert s["last_exact_version"] + 1 == s["seal"] == 6 * 2**level
        assert s["origins"] < s["owners"] == 20 * 4**level
        assert s["deepest"][0] == s["last_exact_version"]
        seen = set()
        for seg in s["segments"]:
            for case in seg["cases"]:
                a, r = case["archived"], case["arrival"]
                assert a["rows"] == a["owners"]
                assert all(
                    seg["first"] <= k < seg["stop_exclusive"] for k in a["owners"]
                )
                assert not seen.intersection(a["owners"])
                seen.update(a["owners"])
                assert [v[2] for v in r] == a["loads"]
                assert all(0 < t < s["seal"] and 0 <= slot < 3 for t, slot, _ in r)
                assert sorted(a["loads"][:2]) == [0, 2] and a["loads"][2] == 0
                assert (
                    a["settled"] == [1, 1, 0] and a["priority"][0] != a["priority"][1]
                )
                c, w, first = long.family(a)
                assert c in (-3, 0) and a["charge"] == [c, -3 - c, 0]
                assert w == c + 3 * (a["loads"][0] == 2)
                assert a["strict_write"] == [w, -w] and a["reset"] == [0, 0]
                arms = []
                for ref in (0, -1):
                    code = c, w, first, ref
                    if code not in lookup:
                        name = f"panel_{len(lookup):02d}"
                        lookup[code] = name
                        t = long.history(*code, horizon=ENDS[-1])
                        signals[name] = t
                        banks = long.ranges(t, ENDS)
                        for bank in banks:
                            bank["prediction"] = long.classification(
                                bank["lag2"][2], bank["lag8"][2]
                            )
                            bank["marked_prediction"] = long.classification(
                                bank["marked_lag2"][2], bank["marked_lag8"][2]
                            )
                        records[name] = dict(
                            charge_A=c,
                            write_AH=w,
                            birth_first=first,
                            gate_reference=ref,
                            stops=t[list(STOPS)].tolist(),
                            ranges=banks,
                        )
                    name = lookup[code]
                    verify(a, signals[name], ref)
                    for band in records[name]["ranges"]:
                        x = band["prediction"]
                        assert x is not None and a["booked"] == [x, -x]
                        assert band["marked_prediction"] is None
                    arms.append(name)
                examples.append(
                    dict(
                        level=level,
                        first=seg["first"],
                        owners=a["owners"],
                        arrival=r,
                        booked=a["booked"],
                        panels=arms,
                    )
                )
        assert len(seen) == 48
    if traces is not None:
        traces.update(signals)
    return dict(
        schema="reciprocal-seam-v4-complete-clock-1",
        primary_sha256=sha256(raw).hexdigest(),
        local_horizon=ENDS[-1],
        columns=list(long.COLUMNS),
        stops=list(STOPS),
        paired=["paired_coincidence", "independent_coincidence", "difference"],
        examples=examples,
        panels=records,
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--traces", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    traces = {} if args.traces else None
    data = read(HERE / "complete.json", traces)
    if args.traces:
        np.savez_compressed(
            args.traces,
            **traces,
            count=np.arange(ENDS[-1] + 1),
            columns=np.array(long.COLUMNS),
            examples=json.dumps(data["examples"]),
            source=data["primary_sha256"],
        )
    path = HERE / "complete_clock.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    check(data, json.loads(path.read_bytes()))
    print(
        len(data["examples"]),
        "named triples,",
        len(data["panels"]),
        "distinct histories,",
        ENDS[-1],
        "local counts",
    )


if __name__ == "__main__":
    main()
