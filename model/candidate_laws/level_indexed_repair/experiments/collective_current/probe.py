"""Read the first ordinary payment after each four-unit and reference exposure."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "four_body_field")]
from books import prepare_witness, settle, working_books
from read import check_one, data, unpack


def read_grant(bank, site):
    """Read the payer's first word and independently count the receiving port ordinal."""
    trial = settle(bank, [site])
    offset = int(bank.credit[site] + bank.debit[site])
    word = int(trial.words(site)[offset])
    side = word & 7
    assert side < 3
    dest = int(bank.near[site, side])
    prior = bank.words(site)
    ordinal = int(np.count_nonzero((prior & 7) == side)) + 1
    assert ordinal == int(bank.sent[site, side]) + 1
    receipt = None
    if dest != bank.a.sink:
        priority = bank.priority[dest].tolist().index(site)
        row = bank.words(dest)
        incoming = int(trial.words(dest)[len(row)])
        received_ordinal = int(np.count_nonzero((row & 7) == 3 + priority)) + 1
        assert (incoming & 7, incoming >> 3, received_ordinal) == (
            3 + priority,
            word >> 3,
            ordinal,
        )
        receipt = dict(
            site=dest,
            entry=len(row) + 1,
            credit=int(bank.credit[dest]) + 1,
            incomingSlot=priority,
            ordinal=received_ordinal,
            rawWord=incoming,
        )
    return dict(
        site=site,
        entry=offset + 1,
        credit=int(bank.credit[site]),
        side=side,
        payee=dest,
        ordinal=ordinal,
        rawWord=word,
        receipt=receipt,
    )


def measure():
    artifacts = HERE / "books.json.gz"
    folder = next(b for b in data(artifacts) if b["seed"] == 1901)
    start, _ = prepare_witness(1901)
    out = []
    for reference in folder["references"][1:]:
        (scan,) = reference["scans"]
        evidence = check_one(folder, reference, scan, detailed=True)
        # Fix both forecasts before admitting any probing unit.
        current = Counter(u for u, _, _ in evidence["causalCurrent"])
        physical = Counter(u for u, _, _ in evidence["actualFundingPath"])
        base, full = reference["base"], reference["base"] + [scan["source"]]
        a, b = settle(start, base), settle(start, full)
        assert working_books(start, a) == unpack(
            folder["opening"], reference["reference"]
        )
        assert working_books(start, b) == unpack(folder["opening"], scan["joint"])
        rows = []
        for site in np.flatnonzero(start.a.active).tolist():
            ref = read_grant(a, site)
            wave = (ref["side"] + current[site]) % 3
            fund = (ref["side"] + physical[site]) % 3
            joint = read_grant(b, site)
            assert joint["side"] == wave
            rows.append(
                dict(
                    site=site,
                    currentPaid=current[site],
                    fundedPaid=physical[site],
                    turn=(joint["side"] - ref["side"]) % 3,
                    currentForecast=wave,
                    fundingForecast=fund,
                    reference=ref,
                    exposed=joint,
                )
            )
        assert len(rows) == 38
        changed = [r["site"] for r in rows if r["turn"]]
        separated = [
            r["site"] for r in rows if r["currentForecast"] != r["fundingForecast"]
        ]
        payload = dict(
            checked=len(rows),
            correctCurrent=len(rows),
            correctFunding=len(rows) - len(separated),
            changed=changed,
            zeroTurn=[r["site"] for r in rows if not r["turn"]],
            differentForecasts=separated,
            internalReceipts=sum(
                v["receipt"] is not None
                for r in rows
                for v in (r["exposed"], r["reference"])
            ),
        )
        out.append(dict(base=base, plan=full, summary=payload, stations=rows))
    return dict(
        seed=1901,
        sourceSHA256=sha256(artifacts.read_bytes()).hexdigest(),
        exposures=out,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opt = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    d = measure()
    raw = json.dumps(d, indent=2) + "\n"
    path = HERE / "probes.json"
    if opt.record:
        path.write_text(raw)
    assert raw == path.read_text()
    for b in d["exposures"]:
        print(b["plan"], b["summary"])
