"""Reconstruct the jointly funded train, reporting line and returning guide."""

import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
EXPERIMENTS = next(p for p in HERE.parents if p.name == "experiments")
SOURCE = (
    EXPERIMENTS
    / "collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/arms/link"
)
LINK = run_path(str(SOURCE / "acquire.py"))
GUIDE, TURN, MODEL, chart = (LINK[k] for k in ("GUIDE", "TURN", "MODEL", "chart"))
F, P, R, B = (LINK[k] for k in ("F", "P", "R", "B"))
wings = {
    62739: (R, 62748),
    62741: (R, 62746),
    62839: (B, 62836),
    62793: (B, 62798),
    63119: (P, 63114),
}
helpers = {h: d for d, (_, h) in wings.items()}


def opening(width, sector=4, target=1603):
    line = json.loads((HERE / "line.json").read_text())
    assert len(line) == len(set(line)) and line[0] == 63201 and line[-1] == 1932
    assert all(v in chart(u) for u, v in zip([P] + line, line + [1945], strict=True))
    config = {F: (1, P), R: (2, 62741), B: (2, F), P: (3, 63119)}
    for donor, (station, helper) in wings.items():
        contacts = chart(donor)
        ready = donor in (62739, 62839, 62793)
        config[donor] = (
            2 if ready else 1,
            station if ready else contacts[(contacts.index(station) + 1) % 3],
        )
        config[helper] = (1, donor)
    base, loc = LINK["prepare"](
        width, target, config, set(line) | set(config), sector, False
    )
    return config, tuple(line[1:]), base, loc
