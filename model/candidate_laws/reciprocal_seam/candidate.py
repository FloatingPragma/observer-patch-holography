"""Register the Reciprocal Seam observer protocol."""

from model.executable_model.carrier import CELL_SEAMS

from .evidence import JOINT, PREMISES


NAME = 'reciprocal_seam'
TITLE = 'Reciprocal Seam v3'
ROLE = 'experimental'
SUMMARY = ('Reciprocal Seam writes the material repair and its electric current on the same seam. '
           'Observers complete numbered histories from mutually enrolled neighbors’ prior readings.')
LABELLING = CELL_SEAMS
BOOKED_PROTOCOL = True

PARAMETERS = {
    'port_register': {
        'value': [1, 5, 1],
        'provenance': 'designed',
        'quantity': 'multiplicities at material loads zero, one and two',
    },
    'exchange': {
        'value': {'contrast_coupling': 8, 'isolated_contact_exposure': 'pi'},
        'provenance': 'designed',
        'quantity': 'dimensionless seam coupling and exposure giving a whole-stock swap',
    },
    'initial_stock': {
        'value': 'sharp load 0 or 2 with probability 1/7 each; a five-level single stock with its held reference with probability 5/7',
        'provenance': 'designed',
        'quantity': 'registered material preparation',
    },
    'appointment': {
        'value': 'sealed distinct ballot words, 15/16 endpoint enrollment, support-ordered service and one exclusive sibling reservation',
        'provenance': 'designed',
        'quantity': 'finite primary and terminal scheduling rule',
    },
    'coupled_current': {
        'value': 'one common setting H_p = P_p - Q_p on the transported five-level stock',
        'provenance': 'designed',
        'quantity': 'geometric port-to-stock coupling, with calibrated signed exposure and proper chart pulses',
    },
    'electric_seam': {
        'value': 'oriented flux in thirds of e, with charge spectrum [0,1,1,1,0,-3,-3]; a conserving repair or full exchange shifts the same link by the charge entering its first observer',
        'provenance': 'designed',
        'quantity': 'reciprocal endpoint flux, conserved divergence minus charge and independent sharp comparison cohort',
    },
    'terminal_analyzers': {
        'value': '24 held-code coordinates or two axes on the formed weak stock and its original partner, tracing over the electric links after the receiver-frame turn and return; independent clock and collar cohorts',
        'provenance': 'designed',
        'quantity': 'registered internal detector settings',
    },
    'versioned_observation': {
        'value': 'start with each owner’s first jointly read home load or isolated seal, '
                 'append unseen readings from the previous local versions on enrolled gateways, '
                 'select the lowest native slot for a duplicate, and seal after one empty update',
        'provenance': 'designed',
        'quantity': 'classical observer journal rule',
    },
}


def run(argv=None):
    from . import runner
    return runner.main(argv)
