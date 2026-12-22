"""Run and check the actual retained comparison guide, instruments and counterfactuals."""
import hashlib
from pathlib import Path

import numpy as np

from ...clock_readout import run_cli
from .receiver import (STOPS, booking, counts, forecast, fringe, hand, intersects, local_pulse,
                       quadratures, ramp, restriction, spatial, transfer_gain, wire_probability)
from .routing import route
from .controls import sign_checks

HERE = Path(__file__).resolve().parent
DESIGN = "78e87f420c94020d87b304151446357eb4420dc888f817d4eab6d3cb12d84ecb"
SEEDS = (300431, 300433)


def wire_audit(rng, guide):
    # One full addressed tagged trajectory and independent high-power four-outcome bank.
    attempts, total, frame = [], [0]*4, 1
    for operation in guide["swaps"]:
        for a, b in operation["primitive_swaps"]:
            tape = []
            for _ in range(20):
                # Sharp ± projection followed by tag observation; verify on arbitrary
                # entangled qutrit columns independently in test_native_record.py.
                outcome = int(rng.integers(4))  # +stay,+exchange,-stay,-exchange
                total[outcome] += 1
                tape.append(outcome)
                if outcome % 2:
                    frame *= 1 if outcome == 1 else -1
                    break
            attempts.append([a, b, tape])
            if tape[-1] % 2 == 0:
                return {"completed": False, "attempts": attempts, "totals": total,
                        "single_contact_counts": counts(rng, [.25]*4)}
    return {"completed": True, "global_frame": frame, "attempts": attempts, "totals": total,
            "single_contact_counts": counts(rng, [.25]*4)}


def bank(rng, level):
    guide = route(level)
    n = len(guide["cells"])
    public, setting = booking(rng, n)
    _, _, coin = restriction(setting)
    rest, time = (hand(rng, setting, sector, n) for sector in (0,1))
    speed = local_pulse(rng, guide)
    gain = transfer_gain(rng, guide)
    modes = {}
    for mode in dict.fromkeys((0, 1, -1, 2, n//4)):
        spatial_read = spatial(rng, ramp(n, mode, 0))
        temporal = quadratures(rng, n, mode, coin, guide, gain)
        nominal = forecast(spatial_read["q"], rest["per_visit"], time["per_visit"],
                           speed["links_per_visit"], n, temporal["principal_phase"])
        bypass = quadratures(rng, n, mode, coin, guide, gain, transport=False)
        dephased = quadratures(rng, n, mode, coin, guide, gain, sites_read=True)
        modes[str(mode)] = {"space": spatial_read, "time": temporal, "comparison": nominal,
                            "bypass": bypass, "terminal_path_read": dephased,
                            "bypass_hits_moving_forecast": any(intersects(p, nominal["predicted_phase"])
                                                               for p in bypass["principal_phase"])}
    return {"native_booking": public, "posted_setting": setting, "full_register_controls": sign_checks(setting), "rest": rest, "clock": time,
            "pulse": speed, "vacuum_mark_gain_counts": gain, "modes": modes,
            "two_source_fringe": fringe(rng, coin, guide), "wire": wire_audit(rng, guide)}


def run():
    """Observer forecasts on a locality-verified comparator circuit; no fitted kinetic term."""
    if hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("primary protocol changed")
    geometry = {}
    for level in range(3):
        g = route(level)
        geometry[str(level)] = {"cells": g["cells"], "A": g["A"], "B": g["B"],
                                "board_size": g["board"].cells, "native_port_transpositions": g["swaps"],
                                "primitive_count": g["primitives"], "wire_success": wire_probability(g)}
    labs = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        labs[str(seed)] = {str(level): bank(rng, level) for level in range(3)}
    modes = [m for levels in labs.values() for b in levels.values()
             for q, m in b["modes"].items() if q != "0"]
    summary = {"labs": len(labs), "held_moving_comparisons": len(modes),
               "native_finite_shell_hits": sum(m["comparison"]["matches_finite"] for m in modes),
               "bounded_ordinary_shell_hits": sum(m["comparison"]["matches_bounded_ordinary"] for m in modes),
               "ordinary_exact_finite_spacing_hits": sum(m["comparison"]["matches_exact_ordinary"] for m in modes),
               "parabolic_hits": sum(m["comparison"]["matches_parabola"] for m in modes),
               "bypassed_wire_hits": sum(m["bypass_hits_moving_forecast"] for m in modes),
               "path_read_consistent_single_frequencies": sum(bool(m["terminal_path_read"]["principal_phase"])
                                                              for m in modes)}
    return {"schema": "oph.mv.row30.native-record.v1", "design_sha256": DESIGN,
            "stops": STOPS, "temporal_count_order": ["plus","minus","accepted_orthogonal","demux_minus",
            "demux_rejected_polarization","wire_timeout","gather_minus","gather_mark_on_B"],
            "wire_tape_key": ["plus_stay","plus_exchange","minus_stay","minus_exchange"],
            "geometry": geometry, "labs": labs, "summary": summary}


if __name__ == "__main__":
    run_cli(__file__, run)
