"""Cycle the paying observer's ready door and independently fund a prompt seventh reply."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def probe_record(bank, probe, tools, old, immediate):
    out = probe(bank, immediate, True, tools, rank=7)
    assert out["grants"] == {26: 11, 144: 10} and out["threeAt66"] == immediate
    assert out["absorbed"] == 21 + 3 * immediate and out["direct"] is not None
    return dict(
        origins={h: old["origin"](bank, h) for h in (45, 66)},
        words={h: out["words"][str(h)] for h in (45, 66)},
        direct=out["direct"],
    )


def run(fin, probe):
    fresh = run_path(str(HERE / "acquire.py"))
    rows = {}
    for m, j, contact, bank, old, tools, n, marked in fresh["prefixes"](fin):
        _, relay, setup, rig, *_ = tools
        key = f"{m}/{j}"
        payers = (
            [9, 19]
            if j == n
            else [9]
            if m == 11 and j in (52, 60)
            else [19]
            if m == 11 and j == 72
            else []
        )
        immediate = (m == 11 and j in (52, 53, 60, 61, 72, 73)) or j in (0, n)
        if not immediate and not payers:
            continue
        rows[key] = {"cycles": {}}
        if immediate:
            rows[key]["prompt"] = probe_record(bank, probe, tools, old, True)
        for h in payers:
            controls = []
            clone = setup["radial"]["reserve"](bank, {h: 3})
            start = relay["fund"](clone, {h: 3})
            start_version = int(start[h])
            markers = []
            for count in range(4):
                if count:
                    k = int(clone.hand[h])
                    v = int(clone.near[h, k])
                    send = int(clone.credit[h])
                    rv = int(clone.debit[v] + clone.credit[v])
                    rig["pay"](clone, array("i", [h]))
                    sent = int(clone.words(h)[start_version + count - 1])
                    rec = int(clone.words(v)[rv])
                    assert (
                        sent & 7 == k
                        and rec >> 3 == sent >> 3
                        and clone.funding_log[h, start_version][-1] == 3
                    )
                    markers.append(
                        dict(
                            sender=[h, k, int(clone.sent[h, k]), send, sent],
                            recipient=[v, int(clone.credit[v]), rec],
                        )
                    )
                read = probe_record(clone, probe, tools, old, False)
                controls.append(read)
            assert len({c["recipient"][0] for c in markers}) == 3 and int(
                clone.hand[h]
            ) == int(bank.hand[h])
            assert controls[0] == controls[3]
            rows[key]["cycles"][h] = dict(grants=3, marks=markers, probes=controls)
        print(key, flush=True)
    return rows


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--parent", type=Path, default=HERE.parent)
    cli.add_argument(
        "--probe-module", type=Path, help="Path to the range-test probe module"
    )
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    probe = run_path(str(args.probe_module or (args.parent.parent / "acquire.py")))[
        "run_probe"
    ]
    data = json.dumps(
        run(args.parent.resolve(), probe), sort_keys=True, separators=(",", ":")
    ).encode()
    target = HERE / "controls.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(target.read_bytes()) == data
