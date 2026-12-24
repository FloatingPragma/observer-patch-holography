"""Central electrical exposure at the incoming home on each actual hand write."""

import json
from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_weave.law import setup
from ..passage import phase, settle
from ..passage.read import select

HERE = Path(__file__).parent


def delivery(name):
    """Open only the journal header, route and paired openings at observer 0."""
    files = json.loads((phase.ROOT / "hashes.json").read_bytes())
    key = name + ".npz"
    for file in ("manifest.json", key):
        if settle.digest(phase.ROOT / file) != files[file]:
            raise ValueError("unexpected delivery")
    receipt = settle.cases(phase.ROOT, True)[name]
    with np.load(phase.ROOT / key) as data:
        info = json.loads(data["head"].tobytes())
        tape = {k: data[k] for k in ("lab", "lo", "hi")}
    if "seed" in info or info["passes"] != min(receipt["writes"], settle.END):
        raise ValueError("wrong window")
    rows = select(info, tape["lab"])
    labels = json.loads((phase.HERE / "calibration.json").read_bytes())[name]["rows"]
    for r, label in zip(rows, labels, strict=True):
        if any(r[k] != label[k] for k in ("origin", "q", "t", "j", "ambiguous")):
            raise ValueError("different release")
    return info, tape, rows


def central(info, tape):
    """Predict the pre-tick central field from the first contrasts and prior transfers."""
    if "seed" in info:
        raise ValueError("expected a delivered record")
    mesh = connection.Mesh(info)
    low, high = mesh.ends.T
    axes = setup(info)[-1]
    words = sphere._codes(info).astype(int).reshape(len(info["faces"]), -1, 3)
    angle = (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12)
    z = np.expm1(1j * angle[:, None, None])
    links = np.eye(5) + z * ports.P[axes] + z.conj() * ports.Q[axes]
    electric = np.zeros_like(links)
    c = np.empty((info["passes"], len(low)))
    for t, lab in enumerate(tape["lab"]):
        c[t] = connection.central(electric)
        if t + 1 < len(c):
            slot = (lab[low] == high[:, None]).argmax(axis=1)
            word = words[low, t, slot]
            gain = word // 3 % 3 - word // 27
            links, electric = mesh.step(links, electric, gain)
    return mesh.ends, c


def sampled(ends, field, rows):
    """Return path exposures and the multiplicity of each physical meter reading."""
    n = int(ends.max()) + 1
    q = np.zeros((n, len(field)))
    for homes in ends.T:
        np.add.at(q, homes, (field**2).T / 24)
    occupied = np.zeros_like(q, dtype=int)
    values = []
    for row in rows:
        sites = row["closes"][:-1]
        times = np.arange(row["t"])
        if len(sites) != len(times) or sites[0] != row["origin"]:
            raise ValueError("incomplete path")
        values.append(q[sites, times])
        occupied[sites, times] += 1
    if occupied.max() > 1:
        raise ValueError("duplicate incoming hand")
    return values, (occupied[ends[:, 0]] + occupied[ends[:, 1]]).T


def exposure(info, tape, rows):
    """One array per row, including the zero opening and the release write."""
    return sampled(*central(info, tape), rows)[0]
