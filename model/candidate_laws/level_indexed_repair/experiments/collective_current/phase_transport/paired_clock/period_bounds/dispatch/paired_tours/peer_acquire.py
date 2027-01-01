"""Separate native N to W, P and Z registrations with direct acknowledgements."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "check.py"))
N, W, P, Z = TEST["LAB"]["CREW"]


def launch(peer, label, rig, register):
    def pair(base, ids):
        opening, mapped = register(base, ids)
        assert mapped[peer] % 2 == 1
        return replace(opening, bea=mapped[peer]), mapped

    width, sense = map(int, label.split("/"))
    flight, (cut,) = rig["FORK"]["catch"](
        width, sense, P, True, stop_numbers=(7,), register=pair
    )
    base, setup = rig["commissioned"](cut, N)
    lab = TEST["LAB"]["read"]("books.json.gz")[label]
    assert json.loads(json.dumps(flight)) == lab["flight"]
    assert json.loads(json.dumps(setup)) == lab["preparation"]
    assert base.ids[N] == 0 and base.ids[peer] == base.b.a.bea
    return base


def drive(peer, base, rig, row, tickets):
    scope = list(map(int, row["words"]))
    cap = len(tickets) + 100
    bank = rig["LAB"]["clone"](base.b, base.ids, space=cap, roster=scope)
    bank.front = np.pad(bank.front, ((0, 0), (0, cap)))
    app = rig["LAB"]["Lab"](bank, base.ids)
    assert not bank.mask.any()
    for u in scope:
        i = base.ids[u]
        assert row["offsets"][str(u)] == [bank.debit[i], bank.credit[i]]
    actions, sample = [], {}
    for k, (u, v, _, _, _, credit) in enumerate(tickets):
        if not k or tickets[k-1][1] not in rig["CREW"]:
            actions.extend((-base.ids[u]-1, 1))
        actions.append(base.ids[u])
        # Snapshot the directly returned confirmation at a local receipt.
        if v == peer and peer in (P, Z) and credit in range(29 + (peer == Z), 559, 264):
            app.command(actions)
            actions.clear()
            assert u == N and bank.credit[base.ids[peer]] == credit
            sample[str(credit)] = int(bank.direct[3])
    app.command(actions)
    assert rig["snapshot"](app) == row["end"]
    for u in scope:
        offset = sum(row["offsets"][str(u)])
        assert bank.words(base.ids[u])[offset:].tobytes().hex() == row["words"][str(u)]
    front = []
    for side, u in enumerate((N, peer)):
        i = base.ids[u]
        marks = bank.front[side, :bank.credit[i]]
        front.append(np.diff(marks, prepend=0).tolist())
    return dict(front=front, ack=sample)


def collect(register_file):
    other = run_path(str(register_file))
    rig, register = other["RIG"], other["register"]
    reader = TEST["R"]
    table = reader["table"]()
    _, more, _ = reader["TEST"]["local_reader"]()
    result = {}
    for label, lab in TEST["LAB"]["read"]("books.json.gz").items():
        bases = {u: launch(u, label, rig, register) for u in (W, P, Z)}
        result[label] = {}
        for name in ("AB", "BA"):
            data = TEST["archive"](name)
            row = data[label]
            answers = tuple(reader["decode"](bytes.fromhex(row["words"][str(N)]), table))
            tickets = []
            reader["audit"](lab, row, data["pairs"], answers, more,
                            payment_count=361233, ledger=tickets)
            result[label][name] = {
                str(u): drive(u, base, rig, row, tickets) for u, base in bases.items()
            }
            print(label, name, [a["ack"] for a in result[label][name].values()], flush=True)
    assert result["5/1"] == result["6/-1"]
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive.")
    raw = collect(TEST["DESIGN"]["CLOCK"] / "peer/acquire.py")
    path = HERE / "peers.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
