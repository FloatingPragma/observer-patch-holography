"""Apply two real return switches to the published transported signed target."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
JOINT = HERE.parents[4] / "experiments/particle_identification/joint"
RELAY = JOINT / "target_sign/transport"
original = runpy.run_path(str(RELAY / "acquire.py"))
lab, price, sphere = (original[k] for k in ("lab", "price", "sphere"))
U, S, T, P, N = (original[k] for k in ("U", "S", "T", "P", "N"))
PARK = 32670723
PROGRAMS = ("--", "S-", "T-", "SS", "ST", "TS", "TT", "SST", "TSS")


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def post(bank, ids, sites):
    places = [ids[u] for u in sites]
    copy = sphere.reserve(bank, places)
    sphere.advance_reserved(copy, places, limit=0)
    return copy


def try_task(bank, ids, site):
    start = lab["counts"](bank)
    status = int(lab["mounted"](bank, [ids[site]]))
    assert status in (0, 8)
    return [status, lab["delta"](bank, start)]


def pay_two(bank, ids, site):
    start = lab["counts"](bank)
    assert lab["mounted"](bank, [ids[site]] * 2) == 0
    return lab["delta"](bank, start)


def payout(bank, ids):
    start = lab["counts"](bank)
    while (status := int(lab["mounted"](bank, [ids[U]]))) == 0:
        pass
    assert status == 8
    return lab["delta"](bank, start)


def original_payout(bare, ids, panel, shot):
    stock = np.zeros_like(bare.a.stock)
    hand = np.zeros_like(bare.a.hand)
    mask = np.zeros_like(bare.a.mask)
    for site, mark in ((S, 1), (T, 1), (P, 2)):
        stock[ids[site]] = 1
        hand[ids[site]] = sphere.chart(site).index(U)
        mask[ids[site]] = mark
    hand[ids[U]] = sphere.chart(U).index(S)
    cold = sphere.Settlement(
        replace(bare.a, stock=stock, hand=hand, mask=mask)
    ).advance()
    assert cold.settled and not lab["counts"](cold).any()
    bank = post(cold, ids, panel["grants"])
    for site, status, words in panel["relay"]:
        assert try_task(bank, ids, site) == [status, words]
    assert price(bank, ids, [S, T, U, P, N]) == panel["cut"]["work"]
    bank = post(bank, ids, [shot["grant"]])
    if shot["probe"]:
        assert try_task(bank, ids, P) == shot["probe"][1:]
    assert payout(bank, ids) == shot["work"]
    assert price(bank, ids, [S, T, U, P, N]) == shot["final"]["work"]
    return bank


def run(width):
    panels = read(RELAY / "books.json.gz")
    reported = read(JOINT / "recurring_charge/books.json.gz")["reporters"]
    records = {}
    for priority in (0, 1):
        bare, ids, _ = lab["apparatus"](width, priority, False, reported)
        for change in (-1, 0, 1):
            source = panels[f"{priority}/live/{change}"]
            for field, shot in enumerate(source["shots"]):
                bank = original_payout(bare, ids, source, shot)
                aligned = post(bank, ids, [S, S, T, T])
                alignment = [pay_two(aligned, ids, home) for home in (S, T)]
                panel = dict(
                    align=alignment, prices=price(aligned, ids, [S, T, U]), cases={}
                )
                programs = PROGRAMS + (("SSS",) if change == 1 else ())
                for program in programs:
                    # post returns an independent copy. The first slot also
                    # needs one because mounting a transfer updates its bank.
                    cp = post(aligned, ids, [])
                    slots = []
                    for switch in program.ljust(3, "-"):
                        site = {"S": S, "T": T}.get(switch)
                        trial = try_task(cp, ids, site) if site is not None else None
                        paid = trial is not None and trial[0] == 0
                        grant = site if paid else PARK
                        cp = post(cp, ids, [grant, grant])
                        sides = pay_two(cp, ids, site) if paid else {}
                        slots.append(dict(trial=trial, grant=grant, sides=sides))
                    before = price(cp, ids, [U, S, T])
                    output = payout(cp, ids)
                    final = price(cp, ids, [U, S, T])
                    cp = post(cp, ids, [P, P, P])
                    cut = lab["counts"](cp)
                    assert lab["mounted"](cp, [ids[P]] * 3) == 0
                    marker = lab["delta"](cp, cut)
                    panel["cases"][program] = dict(
                        slots=slots,
                        before=before,
                        output=output,
                        stop=8,
                        final=final,
                        marker=marker,
                    )
                records[f"{priority}/{change}/{field}"] = panel
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    result = run(5)
    assert result == run(9)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if parser.parse_args().record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("112 switched return programs agree on both collars.")
