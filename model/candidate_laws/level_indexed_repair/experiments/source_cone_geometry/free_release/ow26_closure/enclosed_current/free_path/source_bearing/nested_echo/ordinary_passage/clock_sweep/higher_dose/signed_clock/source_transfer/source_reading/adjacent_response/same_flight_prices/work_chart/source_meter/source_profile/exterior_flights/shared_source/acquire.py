"""Acquire a new probe from 27 on the six registered q97 source preparations."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
registered = run_path(str(HERE / "forecast.py"))
ext = run_path(str(HERE.parent / "acquire.py"))
A, shot, weak, spend, F = (ext[k] for k in ("A", "shot", "weak", "spend", "F"))
words = ext["R"]["new_words"]
chart = HERE.parents[3]
balance = run_path(str(chart / "turnaround/interval_clocks/carried_source/acquire.py"))
load = F["BASE"]["load_file"]


def first_passage(parent, mesh, reverse):
    probe = A["reserve"](parent, {27: 1})
    start = probe.credit + probe.debit
    purchase = balance["admit"](probe, 27, 1)
    watches = (*registered["HOMES"], 67)
    while all(probe.credit[u] == parent.credit[u] for u in watches):
        assert not probe.settled
        probe.advance(limit=1, reverse=reverse)
    stop, = [u for u in watches if probe.credit[u] != parent.credit[u]]
    prefix = words(probe, start)
    cut = probe.credit + probe.debit
    # Supplementary blind local assay at 67 on a matched copy. The same three
    # jobs are available on every arm, including arms stopped at another site.
    assay = balance["basket"](probe, 67)
    while probe.debit[stop] == parent.debit[stop]:
        assert not probe.settled
        probe.advance(limit=1, reverse=reverse)
    next_issue = words(probe, cut)
    probe.advance(reverse=reverse)
    assert probe.settled and not probe.remaining
    full = words(probe, start)
    roster = {k: [mesh.near[int(k)].tolist(), mesh.priority[int(k)].tolist()]
              for k in set(full) | set(assay["books"])}
    return dict(purchase=purchase, stop=stop, prefix=prefix, next_issue=next_issue,
                full=full, assay=assay), roster


def collect():
    earlier = load(HERE.parents[1] / "books.json.gz")
    cases = {tuple(row["funding"].get(str(u), 0) for u in registered["HOMES"]): row
             for row in earlier["cases"].values() if "35" not in row["funding"]}
    panel = F["calibration"]()[0]["panels"]["97"]
    old = load(F["HERE"] / "books.json.gz")
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))).advance()
    reference = None
    for reverse in (False, True):
        activated, tape = shot(quiet, 5, 97, reverse=reverse)
        assert tape == panel["source"]
        prepared = weak(activated, panel["trials"][F["WEAK"]], reverse)
        opening, tape = shot(prepared, 0, 1, reverse=reverse)
        assert tape == old["books"]["97"]["flights"]["0"]
        trials, roster = [], {}
        for amounts in registered["CASES"]:
            wallet = dict(zip(registered["HOMES"], amounts, strict=True))
            source, science, funding = spend(opening, wallet, reverse)
            assert funding == cases[amounts]["funding"] and science == cases[amounts]["science"]
            trial, contacts = first_passage(source, mesh, reverse)
            trials.append(dict(funding=funding, science=science, **trial))
            roster.update(contacts)
        result = dict(trials=trials, roster=roster)
        if reverse:
            assert reference == result
        reference = result
    return reference


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates new books.")
    assert (HERE / "forecast.json").is_file()
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Six first passages, outgoing payments, three-job balances and full continuations agree in both native service orders.")
