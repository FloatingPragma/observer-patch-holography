"""Seam source, sign-tagged path interferometer and ordinary-delivery control."""

from itertools import product
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_02.acquisition import projector
from ..native_energy_transfer.__main__ import EDGE, branches, references


def source_and_split(preparation, record_location=False):
    (modes, _), _ = references()[0]
    ground, excited = modes[:, 0], modes[:, 1]
    arrived = np.kron(ground, excited)
    parked = np.kron(excited, ground)
    basis = np.column_stack([arrived, parked])
    enroll = projector(arrived)
    initial = projector(np.kron(ground, ground) if preparation == "cold" else parked)
    retained = branches()
    if preparation == "separate_delivery":
        # The fresh comparison signs book the ordinary product channel on the delivered pair.
        donor_channels = [[k / math.sqrt(2) for k in law.pair_kraus(law.seam_kraus(EDGE, setting))]
                          for setting in (0., math.sqrt(2))]
    elif preparation in ("hot", "cold"):
        donor_channels = retained
    else:
        raise ValueError(f"Unknown donor preparation {preparation}")

    paths = []
    frame_corrected = np.zeros((2, 2), complex)
    released_probability = 0.
    for first_sign, binding in zip((1, -1), donor_channels, strict=True):
        first = law.channel(binding, initial)
        emitted = enroll @ first @ enroll
        released_probability += float(np.trace(emitted).real)
        for split_sign, binding in zip((1, -1), retained, strict=True):
            split = law.channel(binding, emitted)
            on_paths = basis.conj().T @ split @ basis
            if record_location:
                on_paths = np.diag(np.diag(on_paths))
            weight = np.trace(on_paths).real
            if abs(np.trace(split).real - weight) > 1e-12:
                raise ArithmeticError("The splitter has additional output modes")
            fringe = float((on_paths[0, 1] + on_paths[1, 0]).real)
            paths.append({"emitter_sign": first_sign, "splitter_sign": split_sign,
                          "weight_per_start": float(weight), "path_X_per_start": fringe})
            correction = np.diag([1, split_sign])
            frame_corrected += correction @ on_paths @ correction
    if abs(np.trace(frame_corrected).real - released_probability) > 1e-12:
        raise ArithmeticError("Emission and two-path banks disagree")
    return released_probability, frame_corrected, paths


def ordinary_receivers():
    """Test the nominated separate material channel on isotropic remote registrations."""
    (modes, _), _ = references()[0]
    ground, excited = modes[:, 0], modes[:, 1]
    residual = 0.
    exchange_responses = []
    for edge in law.LABELLING:
        for directed, setting in product((edge, edge[::-1]), (0., math.sqrt(2))):
            single = law.seam_kraus(directed, setting)
            for sector in law.SECTORS:
                blank = sector / 3
                residual = max(residual, float(np.max(abs(law.channel(single, blank) - blank))))
            joint = np.kron(projector(excited), law.SECTORS[0] / 3)
            receivers = []
            for exchange in (0., 1.):
                delivered = law.exchange_control(single, joint, exchange)
                receivers.append(law.marginals(delivered)[1])
            residual = max(residual, float(np.max(abs(receivers[0] - law.SECTORS[0] / 3))))
            if setting == 0.:
                exchange_responses.append(float(np.trace((projector(excited) - projector(ground))
                                                         @ receivers[1]).real))
    return {"orientations_and_settings": 120, "maximum_blank_probability_operator_error": residual,
            "deliberate_delivery_exchange_readout_range": [min(exchange_responses), max(exchange_responses)]}
