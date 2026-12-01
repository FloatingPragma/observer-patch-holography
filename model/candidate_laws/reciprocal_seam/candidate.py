"""Register the published Reciprocal Seam observer protocol."""

from model.executable_model.carrier import CELL_SEAMS

from .evidence import JOINT, PREMISES


NAME = 'reciprocal_seam'
TITLE = 'Reciprocal Seam'
ROLE = 'experimental'
SUMMARY = ('Two observers grant the same seam request and compare their own completion readings. '
           'Signed repair, repeat refusal and whole-stock transport share an executable gateway protocol.')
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
        'value': 'uniform over the seven basis levels, independently prepared at the enrolled home',
        'provenance': 'designed',
        'quantity': 'initial material preparation',
    },
    'request_vote': {
        'value': 'one fair native strict-write coin per cell, then lowest pending matching colour',
        'provenance': 'designed',
        'quantity': 'first-round voting preparation and subsequent local choice rule',
    },
    'service_tape': {
        'value': 'cuts 1–4 grant and serve, 5–7 swap, 8–10 repeat service, 11–13 swap, 14 read',
        'provenance': 'designed',
        'quantity': 'booked sequence on the three shared gateway matchings',
    },
    'receipt_supplies': {
        'value': 'double at the lower address, vacancy at the higher address',
        'provenance': 'designed',
        'quantity': 'orientation of each locally prepared completion witness',
    },
    'terminal_analyzers': {
        'value': ['X', 'Y', 'Z'],
        'provenance': 'designed',
        'quantity': 'matching axes measured on separate preparations in a supplied common weak frame',
    },
}


def run(argv=None):
    from .replay import main

    return main(argv)
