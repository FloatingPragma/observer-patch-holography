"""Load both complete gateway exit rails into the optical experiment chart."""

import gzip
from hashlib import sha256
import json

import numpy as np

from ..charged_gateway_phase import measure as gateway
from ..charged_phase_transfer import measure as phase
from ..gateway_exit_continuation import measure as continuation
from ..gateway_exit_fringe import measure as exit_fringe

MARK, CLEAR = continuation.MARK, continuation.CLEAR
TOL = exit_fringe.TOL
LAUNCH_PHASES = (1j, -1j)


def to_rails(pair, modes):
    """Use one common clock frame for either mark position, leaving the host axis intact."""
    frame = modes.conj().T
    return np.stack((frame @ pair[MARK], frame @ pair[CLEAR].T), axis=1)


def from_rails(rails, modes):
    """Undo the clock coordinates and the marked-row convention on the second rail."""
    pair = np.zeros((6, 6), dtype=complex)
    pair[MARK] = modes @ rails[:, 0, :]
    pair[CLEAR] = (modes @ rails[:, 1, :]).T
    return pair


def load_donor(donor, route, receipt):
    """Load unnormalized amplitudes on each recorded arrival and retain all no-arrival weights."""
    u, v, host, _, first, _, hops, gate = gateway.route_setup(donor, route)
    peer = route["peer_excerpt"]
    _, exit_port = exit_fringe.choose_exit(gate, peer)
    assert exit_port == receipt["exit_port"]
    seam = tuple(sorted((gate["peer_port"], exit_port)))
    assert seam == tuple(receipt["exit_seam"])
    clear = gateway.material(peer, exit_port, 0)
    modes, gap = exit_fringe.clock_frame(seam)
    turn = gateway.endpoint_turns(seam, "-")[1]
    np.testing.assert_allclose(modes.conj().T @ modes, np.eye(3), atol=TOL, rtol=0)
    np.testing.assert_allclose(
        modes.conj().T @ turn @ modes,
        np.diag(np.exp(-1j * gap * np.arange(-1, 2))),
        atol=TOL,
        rtol=0,
    )
    history = tuple(tuple(row) for row in receipt["history"])
    size = len(history)
    launches, misses = [], []
    for theta in LAUNCH_PHASES:
        rails = np.zeros((size, 3, 2, 3), dtype=complex)
        missed_weights = np.zeros(size)
        events = gateway.transport_branches(u, v, host, theta, first, hops, "retained")
        for index, (key, branch) in enumerate(zip(history, events, strict=True)):
            event, missed, mark, _ = branch
            assert event == key and (mark is None) == (key[-1] != "arrival")
            missed_weights[index] = missed
            if mark is None:
                continue
            assert missed == 0
            pair, coherence = continuation.after_exit(mark, clear, seam, 1j)
            encoded = to_rails(pair, modes)
            rails[index] = encoded
            np.testing.assert_allclose(
                from_rails(encoded, modes), pair, atol=TOL, rtol=0
            )
            # The two exchanges split M -> (M - iRM)/2 and (RM - iM)/2
            # in the common mark-first frame. Their combination recovers M.
            restored = modes @ (encoded[:, 0, :] + 1j * encoded[:, 1, :])
            np.testing.assert_allclose(
                restored, np.outer(mark, clear), atol=TOL, rtol=0
            )
            weights = (abs(encoded) ** 2).sum(axis=(0, 2))
            np.testing.assert_allclose(
                weights, exit_fringe.read_sites(pair), atol=TOL, rtol=0
            )
            np.testing.assert_allclose(
                weights.sum(), np.vdot(mark, mark).real, atol=TOL, rtol=0
            )
            np.testing.assert_allclose(
                np.vdot(encoded[:, 0, :], encoded[:, 1, :]),
                coherence.imag / 2,
                atol=TOL,
                rtol=0,
            )
        np.testing.assert_allclose(
            np.vdot(rails, rails).real + missed_weights.sum(), 1, atol=TOL, rtol=0
        )
        launches.append(rails)
        misses.append(missed_weights)
    np.testing.assert_allclose(misses[0], misses[1], atol=TOL, rtol=0)
    np.testing.assert_allclose(
        (abs(launches[0]) ** 2).sum(axis=(1, 2, 3)),
        (abs(launches[1]) ** 2).sum(axis=(1, 2, 3)),
        atol=TOL,
        rtol=0,
    )
    return {
        "source": tuple(receipt["source"]),
        "seam": seam,
        "gap": gap,
        "history": history,
        "launches": tuple(launches),
        "misses": tuple(misses),
    }


def open_sources():
    """Select the lowest eligible cell and port per level before inspecting its clock spectrum."""
    formation = gzip.decompress((phase.DONOR_PACKAGE / "sources.json.gz").read_bytes())
    route_raw = (gateway.HERE / "gateway_sources.json.gz").read_bytes()
    exit_raw = (exit_fringe.HERE / "records.json.gz").read_bytes()
    ledger = json.loads(gzip.decompress(exit_raw))
    formation_sha = sha256(formation).hexdigest()
    routes_sha = sha256(route_raw).hexdigest()
    assert formation_sha == phase.EXCERPT and routes_sha == ledger["routes_sha256"]
    eligible = [row for row in ledger["donors"] if "exit_port" in row]
    assert len(eligible) == ledger["summary"]["eligible"] == 197
    selected = [
        min(
            (row for row in eligible if row["source"][0] == level),
            key=lambda row: row["source"][1:],
        )
        for level in ("12", "13")
    ]
    routes = {
        tuple(row["source"]): row
        for row in json.loads(gzip.decompress(route_raw))["routes"]
    }
    archives = json.loads(formation)["levels"]
    donors = []
    for row in selected:
        level, cell, port = row["source"]
        (donor,) = (
            specimen
            for window in archives[level]
            for specimen in window["donors"]
            if specimen["cell"] == cell
        )
        assert (
            gateway.recoil.sphere.clock.rest.sphere.first_word(donor).index(1) == port
        )
        donors.append(load_donor(donor, routes[level, cell, port], row))
    return {
        "formation_excerpt_sha256": formation_sha,
        "gateway_sources_sha256": routes_sha,
        "earlier_exit_sha256": sha256(exit_raw).hexdigest(),
        "donors": donors,
    }


if __name__ == "__main__":
    for donor in open_sources()["donors"]:
        print(donor["source"], donor["seam"], donor["launches"][0].shape)
