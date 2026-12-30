"""Release free probes up to first capture, with the same stock after a closed flash."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "acquire.py"))
LAB = OPT["BASE"]


def capture(width, *, setup=None, readout=None):
    from continuation import reserve, advance_reserved

    def mount(start, ring, loc, reg, words, clock, bids):
        c = ring[0]
        sites = set(ring)
        layers = []
        for _ in range(2):
            edge = {h for u in sites for h in reg(u)["doors"]} - sites
            assert None not in edge
            layers.append(sorted(edge))
            sites.update(edge)
        for u in sorted(sites):
            reg(u)
        funding = [loc(u) for u in sorted(sites) if start.stock[loc(u)] == 0]
        base = reserve(start, funding)
        advance_reserved(base, funding)
        assert not words(start, base)
        if setup is not None:
            base = setup(base, ring, loc, reg, words, clock)
        base.mask[loc(c)] |= 8

        def send(old, emitter, catchers):
            cut = reserve(old, [loc(emitter)])
            advance_reserved(cut, [loc(emitter)], limit=0)
            counts = {u: clock(old, u)[0] for u in catchers}
            stop = None
            while not cut.settled:
                cut.advance(limit=1)
                seen = [u for u, n in counts.items() if clock(cut, u)[0] > n]
                if seen:
                    (stop,) = seen
                    assert clock(cut, stop)[0] == counts[stop] + 1
                    OPT["RET"](cut, loc(stop))
                    cut.advance()
                    break
            assert cut.settled and stop is not None
            return cut, stop, words(old, cut)

        active, who, drive = send(base, c, {c})
        assert who == c
        quiet = reserve(base, [loc(c)])
        advance_reserved(quiet, [loc(c)], limit=0)
        OPT["RET"](quiet, loc(c))
        quiet.advance()
        assert not words(base, quiet) and (quiet.stock == active.stock).all()
        if readout is not None:
            return readout(
                base,
                active,
                quiet,
                ring,
                drive,
                layers,
                loc,
                reg,
                words,
                clock,
                bids,
                send,
            )
        exterior = min(layers[0])
        cases = {}
        for screen, out in (
            ("near", layers[0]),
            ("far", layers[1]),
            ("intercept", [ring[3], *layers[1]]),
        ):
            emitters = [ring[2], ring[5], c] + ([exterior] if screen != "near" else [])
            for sequence in ("single", "mixed", "feedback"):
                for label, bank in (("drive", active), ("quiet", quiet)):
                    receipts = []
                    last_port = 0
                    for j in range(18):
                        if sequence == "single":
                            payer = emitters[0]
                        elif sequence == "mixed":
                            payer = emitters[j % len(emitters)]
                        else:
                            payer = emitters[(j + last_port) % len(emitters)]
                        bank, stop, fresh = send(bank, payer, out)
                        last_port = bytes.fromhex(fresh[str(stop)])[-1] % 8 - 3
                        assert 0 <= last_port < 3
                        receipts.append([payer, stop, fresh])
                    cases[f"{screen}/{sequence}/{label}"] = receipts
        priors = {str(u): bytes(base.words(loc(u))).hex() for u in sites}
        return dict(
            layers=layers,
            initial=priors,
            drive=drive,
            emitters=sorted(set(ring) - {c}),
            exterior=exterior,
            cases=cases,
        )

    return LAB["capture"](width, False, prepared=mount)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions enabled, optionally with --record.")
    data = {str(w): capture(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Repeated releases and stopped source controls reproduced on both collars.")
