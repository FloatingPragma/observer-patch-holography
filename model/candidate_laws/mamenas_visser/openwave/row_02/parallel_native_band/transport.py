"""Parallel retained contacts with only the occupied layer resolved."""

from itertools import product

import numpy as np

from ..charged_gateway_phase import measure as gateway

SIGNS = ("+", "-")
SIGN_WORDS = tuple("".join(signs) for signs in product(SIGNS, repeat=2))
IDENTITY = np.eye(3)
TOL = 2e-12


def apply_at(wave, turn, site):
    return np.moveaxis(np.tensordot(turn, wave, axes=(1, site)), 0, site)


def sector_turn(clear, marked):
    turn = np.zeros((6, 6), dtype=np.result_type(clear, marked))
    turn[:3, :3], turn[3:, 3:] = clear, marked
    return turn


def orientation(stock, references, oriented):
    """Rotate the actual clear input into the orthogonal complement of given rays."""
    if not oriented:
        return IDENTITY
    frame, singular, _ = np.linalg.svd(np.stack(references, axis=1), full_matrices=False)
    basis = frame[:, singular > TOL]
    complement = IDENTITY - basis @ basis.T
    target = complement @ stock
    if np.linalg.norm(target) < TOL:
        target = complement[:, np.argmax(np.diag(complement))]
    target = target / np.linalg.norm(target)
    skew = np.outer(target, stock) - np.outer(stock, target)
    rotation = IDENTITY + skew + skew @ skew / (1 + np.dot(target, stock))
    np.testing.assert_allclose(rotation.T @ rotation, IDENTITY, atol=TOL, rtol=0)
    np.testing.assert_allclose(rotation @ stock, target, atol=TOL, rtol=0)
    np.testing.assert_allclose(np.array(references) @ target, 0., atol=TOL, rtol=0)
    return rotation


def clear_setting(stage, lane, prior_sign, stock, references, oriented):
    rotation = orientation(stock, references, oriented)
    test = np.asarray(references)
    return sector_turn(rotation, IDENTITY), {
        "stage": stage,
        "lane": lane,
        "prior_sign": prior_sign,
        "before": np.square(test @ stock).tolist(),
        "after": np.square(test @ (rotation @ stock)).tolist(),
    }


def native_contact(wave, slots, edge, sign):
    """Sharp full-register comparison followed by the two actual native turns."""
    left, right = slots
    parity = 1 if sign == "+" else -1
    turn = sector_turn(*gateway.endpoint_turns(edge, sign))
    projected = (wave + parity * wave.swapaxes(left, right)) / 2
    return apply_at(apply_at(projected, turn, left), turn, right)


def marked_at(wave, site):
    selected = np.zeros_like(wave)
    block = [slice(None)] * wave.ndim
    block[site] = slice(3, 6)
    key = tuple(block)
    selected[key] = wave[key]
    return selected


def marked_weight(wave, site, frame):
    """Verify the full branch factors into its marked isometry and clear output."""
    marked = np.moveaxis(wave, site, 0)[3:].reshape(3, -1, 3)
    clear = np.einsum("ri,rci->c", frame.conj(), marked) / 3
    np.testing.assert_allclose(marked, np.einsum("ri,c->rci", frame, clear), atol=TOL, rtol=0)
    flat = marked.reshape(-1, 3)
    weight = np.vdot(clear, clear).real
    np.testing.assert_allclose(flat.conj().T @ flat, weight * IDENTITY, atol=TOL, rtol=0)
    return float(weight)


def lane_records(path, hosts, lane, oriented):
    source, relay, destination = hosts
    first_edge = tuple(sorted(path[:2]))
    second_edge = tuple(sorted(path[1:]))
    if not all(edge in gateway.recoil.law.LABELLING for edge in (first_edge, second_edge)):
        raise ValueError("Both lane appointments must follow native local seams")
    clear = np.pad(hosts, ((0, 0), (0, 3)))
    code = np.pad(IDENTITY, ((3, 0), (0, 0)))
    occupied = np.einsum("ai,b,c->abci", code, clear[1], clear[2])
    empty = np.einsum("a,b,c->abc", *clear)

    rotate_b, first_cal = clear_setting(1, lane, None, relay, (source,), oriented)
    occupied = apply_at(occupied, rotate_b, 1)
    empty = apply_at(empty, rotate_b, 1)
    prepared_b = rotate_b[:3, :3] @ relay
    calibration = [first_cal]
    records = {}
    for first in SIGNS:
        full = native_contact(occupied, (0, 1), first_edge, first)
        first_empty = native_contact(empty, (0, 1), first_edge, first)
        stayed, moved = (marked_at(full, site) for site in (0, 1))
        np.testing.assert_allclose(stayed + moved, full, atol=TOL, rtol=0)
        clear_turn, marked_turn = gateway.endpoint_turns(first_edge, first)
        references = tuple((clear_turn @ stock).real for stock in (source, prepared_b))
        rotate_c, second_cal = clear_setting(2, lane, first, destination, references, oriented)
        calibration.append(second_cal)
        records["first_stay", first] = (marked_weight(stayed, 0, marked_turn),
                                        float(np.vdot(first_empty, first_empty).real))

        moved = apply_at(moved, rotate_c, 2)
        first_empty = apply_at(first_empty, rotate_c, 2)
        for second in SIGNS:
            full = native_contact(moved, (1, 2), second_edge, second)
            second_empty = native_contact(first_empty, (1, 2), second_edge, second)
            empty_weight = float(np.vdot(second_empty, second_empty).real)
            stayed, forwarded = (marked_at(full, site) for site in (1, 2))
            np.testing.assert_allclose(stayed + forwarded, full, atol=TOL, rtol=0)
            _, second_mark = gateway.endpoint_turns(second_edge, second)
            frame = second_mark @ marked_turn
            records["second_stay", first, second] = (marked_weight(stayed, 1, frame), empty_weight)
            records["second_move", first, second] = (marked_weight(forwarded, 2, frame), empty_weight)
    return records, calibration


def instrument(paths, hosts, oriented=True):
    """Count full sign words and coarse location of one mark across two lanes.

    Each path supplies local port labels in A, B, C order. The columns of
    weights give the record probabilities for a mark entering either lane.
    A committed layer never identifies the lane. The two lane contributions
    have orthogonal occupied sectors, so these are also the diagonal blocks
    of the full input Gram matrix for every returned record.
    """
    hosts = np.asarray(hosts, dtype=float)
    if len(paths) != 2 or any(len(path) != 3 for path in paths) or hosts.shape != (2, 3, 3):
        raise ValueError("Two paths of three ports and their clear triplets are required")
    if len({port for path in paths for port in path}) != 6:
        raise ValueError("The native lanes must be disjoint and each port must be visited once")
    np.testing.assert_allclose(np.linalg.norm(hosts, axis=-1), 1., atol=TOL, rtol=0)
    first, second = (lane_records(path, lane_hosts, lane, oriented)
                     for lane, (path, lane_hosts) in enumerate(zip(paths, hosts, strict=True)))
    records = first[0], second[0]
    calibration = first[1] + second[1]
    events = []
    weights = []
    for finish in ("first_stay", "second_stay", "second_move"):
        words = ((sign,) for sign in SIGN_WORDS) if finish == "first_stay" else product(SIGN_WORDS, repeat=2)
        for word in words:
            left, right = (record[(finish, *(signs[lane] for signs in word))]
                           for lane, record in enumerate(records))
            events.append(":".join((finish, *word)))
            weights.append((left[0] * right[1], left[1] * right[0]))
    weights = np.array(weights)
    np.testing.assert_allclose(weights.sum(axis=0), 1., atol=TOL, rtol=0)
    if oriented:
        expected = np.array([1/8] * 4 + [1/64] * 32)
        np.testing.assert_allclose(weights, np.column_stack((expected, expected)), atol=TOL, rtol=0)
    return tuple(events), weights, calibration
