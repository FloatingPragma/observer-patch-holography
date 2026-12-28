"""Replay level-indexed repair and verify the released clocks and histories."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import detector, ports, reference
    from .engine import FIELDS, Settlement, prepare
else:
    import detector
    import ports
    import reference
    from engine import FIELDS, Settlement, prepare

FIXTURES = Path(__file__).resolve().parent / "fixtures"
DEFAULT_RUNS = ("LIR-01-WHOLE-L0", "LIR-01-WHOLE-L1")


def match_tickets(z):
    """On every working door match the issue ordinals, receipt ordinals and labels."""
    delivered = 0
    for u in np.flatnonzero(z.a.active):
        payer = z.words(u)
        for side, v in enumerate(z.near[u]):
            if v == z.a.sink:
                continue
            (slot,) = np.flatnonzero(z.priority[v] == u)
            receiver = z.words(v)
            sent = payer[(payer & 7) == side]
            heard = receiver[(receiver & 7) == slot + 3]
            assert np.array_equal(sent >> 3, heard >> 3), (u, side, v)
            delivered += len(heard)
    assert delivered == int(z.credit.sum()) == int(z.sent.sum()) - int(z.stock[-1])


def replay(row):
    z = Settlement(prepare(**row["settings"])).advance()
    assert z.fingerprint() == row["history"]
    assert int(z.sent.sum()) == row["payments"]
    assert int(z.stock[-1]) == row["absorbed"]
    assert len(z.tape) == row["entries"]
    assert z.credit[[0, z.a.bea]].tolist() == [
        row["credits"]["ada"],
        row["credits"]["bea"],
    ]
    if row["run"] in DEFAULT_RUNS:
        path = FIXTURES / row["file"]
        assert sha256(path.read_bytes()).hexdigest() == row["fileSHA256"]
        with np.load(path, allow_pickle=False) as expected:
            assert json.loads(str(expected["metadata"]))["history"] == row["history"]
            for k in FIELDS:
                assert np.array_equal(getattr(z, k), expected[k]), k
            for k in ("hand", "stock", "mask"):
                assert np.array_equal(getattr(z.a, k), expected["opening_" + k]), k
            assert np.array_equal(z.a.active, expected["active"])
            assert z.a.names == list(map(int, expected["names"]))
            assert z.a.sources == expected["sources"].tolist()
        match_tickets(z)
    return z


def scalar_and_ports():
    for settings in (
        dict(level=0, stock=1),
        dict(level=0),
        dict(level=0, mute_fifth=True, reverse_priority=True),
    ):
        opening = prepare(**settings)
        baseline = Settlement(opening).advance()
        for name, values in reference.run(opening).items():
            assert np.array_equal(getattr(baseline, name), values), name
        assert (
            baseline.fingerprint()
            == Settlement(opening).advance(reverse=True).fingerprint()
        )
    return ports.run()


def mounted(row):
    instrument, z = detector.settle(row["mode"], row["appointment"], donor=row["donor"])
    assert z.fingerprint() == row["native_run_fingerprint"]
    assert int(z.sent.sum()) == row["payments"]
    assert instrument["paymentsThroughMail"] == row["booked_payments"]
    assert instrument["grantsIncludingPilot"] == row["granted_units"]
    assert [len(z.words(u)) + 1 for u in (0, z.a.bea)] == [
        row["ada_entries"],
        row["bea_entries"],
    ]


def main(argv=None, *, prog=None):
    parser = ArgumentParser(prog=prog, description=__doc__)
    parser.add_argument(
        "--all",
        action="store_true",
        help="Check all eleven released ordinary fingerprints",
    )
    parser.add_argument(
        "--mounted",
        action="store_true",
        help="Also replay donor appointment 40 on whole Level 5",
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="Run both --all and --mounted",
    )
    args = parser.parse_args(argv)
    if not __debug__:
        parser.error("Run with assertions enabled")
    data = json.loads((FIXTURES / "release.json").read_bytes())
    runs = data["runs"]
    by_id = {row["run"]: row for row in runs}
    if len(by_id) != len(runs) or not all(name in by_id for name in DEFAULT_RUNS):
        parser.error("Expected unique run IDs and both whole-sphere Level 0 and Level 1 records")
    if not (args.all or args.full):
        runs = [by_id[name] for name in DEFAULT_RUNS]
    for row in runs:
        replay(row)
        print(row["run"], row["payments"], row["history"], flush=True)
    print(
        "Independent scalar service and installed port checks",
        scalar_and_ports(),
        flush=True,
    )
    if args.mounted or args.full:
        mounted(data["mounted"])
        print(
            data["mounted"]["run"],
            data["mounted"]["native_run_fingerprint"],
            flush=True,
        )


if __name__ == "__main__":
    main()
