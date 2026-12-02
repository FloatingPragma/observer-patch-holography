"""The interface of frame transport to the executable model and to the evaluation.

The registers of the one-excitation sector are the twelve ports of each species. A register key ends with the
species index: 0 for the registered load, 1 for the load of port load +2 and 2 for the load of port load −3.
"""
from __future__ import annotations

from types import SimpleNamespace

from scipy import sparse
from scipy.linalg import block_diag

from model.candidate_laws.interval_echo import candidate as echo

from . import law

NAME = 'frame_transport'
TITLE = 'Frame transport'
ROLE = 'experimental'
SUMMARY = ("Interval Echo's repair rows hold on the registered load, the five code levels sit on the two framed "
           "loads, and the registered loads of a cell turn the frames: one unit at a port gives a unit port load "
           "one twelfth of a turn around that port. Interval Echo's seam law acts on every seam with the phase "
           'exp(i × port load × link phase) on each delivered unit, for the registered load of port load 0 and '
           'two loads of port loads +2 and −3 under exclusion.')
DOCUMENTS = {'readme': 'README.md', 'specification': 'SPEC.md'}
LABELLING = echo.LABELLING
FEDERATION_LEVELS = echo.FEDERATION_LEVELS
KAPPA = law.KAPPA
SPECIES = law.SPECIES

PARAMETERS = {
    **echo.PARAMETERS,
    'services': {**echo.PARAMETERS['services'], 'value': '../interval_echo/SPEC.md'},
    'port_loads': {'value': {s.name: s.load for s in SPECIES}, 'provenance': 'designed',
                   'quantity': 'integer port load of each species of load',
                   'note': 'a delivered unit takes exp(i × port load × link phase). The pair +2 and −3 is a '
                           'solved-for input and is not derived: it was chosen so that twelve port turns are '
                           'independent and closed on the least-cost levels of one cell.'},
    'link_flux': {'value': law.LINK_FLUX, 'provenance': 'designed',
                  'quantity': 'link phase around every face of a cell for a unit port load, in units of 2 pi/20',
                  'note': 'one phase for each seam, the same for every species. One unit is the turn that the '
                          'registered loads give on a cell with one unit at every port; ten units are the opposite '
                          'sign of an odd port load.'},
    'frame_turn': {'value': '1/12', 'provenance': 'designed',
                   'quantity': 'turn of a unit port load around one unit of the registered load, as a fraction of a '
                               'full turn, shared equally by the five faces at the port',
                   'note': 'the least turn that leaves a unit port load single-valued on a cell with one unit of '
                           'the registered load at every port. A framed load is defined on a cell whose registered '
                           'loads total a multiple of twelve.'},
    'gateway_link_phase': {'value': 0, 'provenance': 'designed',
                           'quantity': 'link phase of a unit port load on a seam between two cells, in units of '
                                       '2 pi/20 in the registered port labelling',
                           'note': 'no face of the carrier contains a seam between cells, so the value is free'},
    'occupation': {'value': {'registered': 'loads 0, 1 and 2, exchanged as registers',
                             'a': 'at most one unit, exchanged as a fermionic mode',
                             'b': 'at most one unit, exchanged as a fermionic mode'},
                   'provenance': 'designed', 'quantity': 'states of a port for each species',
                   'note': 'a filled seam of a framed species takes the sign −1 under exchange, with the same '
                           'sign in the written reversal. The relative sign of the two framed species is '
                           'unspecified.'},
    'seam_memories': {'value': {'registered': 11, 'a': 7, 'b': 7}, 'provenance': 'designed',
                      'quantity': 'states of the private seam memory of each species',
                      'note': 'one memory for each species. The link phase of a framed load depends on the '
                              'registered loads of its cell. No other term couples two species.'},
    'framed_agreement_energy': {'value': KAPPA, 'provenance': 'designed',
                                'quantity': 'agreement energy of the framed species in units of the exchange',
                                'note': "Interval Echo's value. At zero the multiplicity check of the harness "
                                        'fails on the one-excitation sector.'},
    'gateway_service': {'value': {'write': 'one framed load on a contrast of two or more in the counts of two '
                                           'observers',
                                  'exchange': 'whole contents of the two observers on one fair bit',
                                  'order': 'the colours of the gateways',
                                  'charts': 'from the incidence of the cell and the three gateway ports of each end',
                                  'class_register': 'the sum over the services of a gateway of the class carried '
                                                    'across it, a function of the shared records'},
                        'provenance': 'designed',
                        'quantity': 'declared service of a gateway on the framed contents of its two observers',
                        'note': 'through the one seam of a gateway the exchange of whole contents is a word of twelve '
                                'visits, which is not compiled'},
    'port_turn_service': {'value': {'word_steps': [512, 2048]}, 'provenance': 'designed',
                          'quantity': 'optional turn of one port on the least-cost levels of the framed species',
                          'note': 'exact exponentials of the part of the port load that the flow of the cell '
                                  'leaves constant. One unit of the registered load, taken to another port and '
                                  'back, applies eleven of the twelve directions through the link phase.'},
}


def basis(car):
    return [('port', p, index) for index in range(len(SPECIES)) for p in range(car.n)]


def generator(car):
    """The law on one load, one block for each species."""
    return sparse.block_diag([law.one_load_generator(car, s) for s in SPECIES], format='csr')


def response(car):
    return generator(car).toarray()


def represent(rotation, car):
    """A rotation of the cell on the one-load sector, with the compensating port phases of each species."""
    if car.n != law.PORTS:
        raise NotImplementedError('the rotations act on one cell')
    return block_diag(*(law.rotation_operator(rotation, s) for s in SPECIES))


def sector(species):
    """The one-excitation sector of one species as its own object in the registered interface."""
    def one(car):
        return law.one_load_generator(car, species)

    def turn(rotation, car):
        return law.rotation_operator(rotation, species)

    return SimpleNamespace(NAME=f'{NAME}[{species.name}]', LABELLING=LABELLING, PARAMETERS=PARAMETERS,
                           basis=echo.basis, generator=one, response=lambda car: one(car).toarray(),
                           represent=turn)


RECEIPT = 'results.json'

PREMISES = {
    'PR-43': {'status': 'fulfilled', 'evidence': ['SPEC.md', 'law.py', RECEIPT],
              'note': 'Every generator of the law is Hermitian with zero asymmetry: one load of each species on one '
                      'cell and on 20 cells, and two and three loads of a framed species on one cell. Their '
                      'exponentials form a one-parameter group of conjugations. The flow parameter has no '
                      'physical-time calibration.'},
    'PR-44': {'status': 'partial', 'evidence': ['SPEC.md', RECEIPT],
              'note': 'Ports and one seam memory for each species give a finite subsystem split. The echo with its '
                      'sharp reads is a complete local operation for every species and keeps the marginal of a '
                      'disjoint reference. Routing and cadence are supplied, as in Interval Echo.'},
    'PR-02': {'status': 'partial', 'evidence': ['SPEC.md', RECEIPT],
              'note': 'For every species the written labels of the seam memory are orthogonal projectors on the '
                      'input contrast, read by the trace. The state and measurement representation are supplied.'},
    'PR-01': {'status': 'partial', 'evidence': [RECEIPT, '../interval_echo/CONSENSUS.md'],
              'note': 'The repair relation acts on the registered load, where the candidate is Interval Echo. A '
                      'framed load has no input of contrast two and enters no accepted transaction.'},
    'PR-96': {'status': 'partial', 'evidence': ['turns.py', 'frames.py', RECEIPT],
              'note': 'On the five least-cost levels of one load of port load +2 and one load of port load −3, the '
                      'twelve port turns are independent, closed and traceless. They span the twelve traceless '
                      'directions that keep the three levels and the two levels apart. One unit of the registered '
                      'load at a port acts on the levels as the turn of that port, with one weight for each band of '
                      'port deviations, and moves of one unit give eleven directions that close. The exact turn '
                      'service and the two port loads are supplied, the unit is placed and held by the observer, '
                      'and a bare port phase leaves the least-cost levels.'},
}

# Interval Echo's counterexample applies on the registered load. The other joint requirements have no evidence.
JOINT = {
    'relativistic-matter': {
        'status': 'fails',
        'evidence': [RECEIPT, '../../experiments/material_inertia/README.md'],
        'note': 'On the registered load the candidate is Interval Echo. At kappa = 8 the kinetic ratios of its '
                'clusters of two, three and four loads differ from their rest-energy ratios, where one dictionary '
                'would make them equal. No rest energy or inertia of a framed load was measured.',
        'counterexample': 'experiments/material_inertia, binding challenge and flight records, on the registered '
                          'load'},
}

# Every identification is open. The search over the objects of the law is in particle_search.
PARTICLE_IDENTIFICATIONS = {
    'u': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with one +2 load and two −3 loads is a colour triplet and weak singlet of hypercharge 2/3, and the block with one load of each species has the labels of the quark doublet. The law has one copy, no weak direction that separates the two components of the doublet, and no colour-singlet scattering. The singlet block and its conjugate are split by the write of a gateway in both neutral seas.'},
    'c': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with one +2 load and two −3 loads is a colour triplet and weak singlet of hypercharge 2/3, and the block with one load of each species has the labels of the quark doublet. The law has one copy, no weak direction that separates the two components of the doublet, and no colour-singlet scattering. The singlet block and its conjugate are split by the write of a gateway in both neutral seas. A second copy is absent.'},
    't': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with one +2 load and two −3 loads is a colour triplet and weak singlet of hypercharge 2/3, and the block with one load of each species has the labels of the quark doublet. The law has one copy, no weak direction that separates the two components of the doublet, and no colour-singlet scattering. The singlet block and its conjugate are split by the write of a gateway in both neutral seas. A third copy is absent.'},
    'd': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with one +2 load is a colour triplet and weak singlet of hypercharge −1/3, and the block with one load of each species has the labels of the quark doublet. The law has one copy, no weak direction that separates the two components of the doublet, and no colour-singlet scattering.'},
    's': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with one +2 load is a colour triplet and weak singlet of hypercharge −1/3, and the block with one load of each species has the labels of the quark doublet. The law has one copy, no weak direction that separates the two components of the doublet, and no colour-singlet scattering. A second copy is absent.'},
    'b': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with one +2 load is a colour triplet and weak singlet of hypercharge −1/3, and the block with one load of each species has the labels of the quark doublet. The law has one copy, no weak direction that separates the two components of the doublet, and no colour-singlet scattering. A third copy is absent.'},
    'e': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with three +2 loads is a singlet of hypercharge −1, and the block with three +2 loads and one −3 load has the labels of the lepton doublet. A full turn of the cell gives −1 on the doublet and +1 on the singlet. The law has one copy and no weak direction that separates the charged from the neutral component. The singlet block and its conjugate are split by the write of a gateway in both neutral seas.'},
    'mu': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with three +2 loads is a singlet of hypercharge −1, and the block with three +2 loads and one −3 load has the labels of the lepton doublet. A full turn of the cell gives −1 on the doublet and +1 on the singlet. The law has one copy and no weak direction that separates the charged from the neutral component. The singlet block and its conjugate are split by the write of a gateway in both neutral seas. A second copy is absent.'},
    'tau': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with three +2 loads is a singlet of hypercharge −1, and the block with three +2 loads and one −3 load has the labels of the lepton doublet. A full turn of the cell gives −1 on the doublet and +1 on the singlet. The law has one copy and no weak direction that separates the charged from the neutral component. The singlet block and its conjugate are split by the write of a gateway in both neutral seas. A third copy is absent.'},
    'nu-e': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The neutral component is one of the two states of the block with the labels of the lepton doublet. No weak direction separates it from the charged component, and no production or detection beside an identified charged lepton was recorded.'},
    'nu-mu': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The neutral component is one of the two states of the block with the labels of the lepton doublet. No weak direction separates it from the charged component, and no production or detection beside an identified charged lepton was recorded. A second copy is absent.'},
    'nu-tau': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The neutral component is one of the two states of the block with the labels of the lepton doublet. No weak direction separates it from the charged component, and no production or detection beside an identified charged lepton was recorded. A third copy is absent.'},
    'photon': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The neutral direction of the port turns is a number on each framed species. No deviation of the registered load carries it and no neutral mode travels between observers.'},
    'gluon': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The eight deviations of the registered load in the bands 3 and 5 act on the three levels as the eight colour directions. They are placed by the observer, removed by the registered write, and stay in their cell.'},
    'W': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': "The three deviations of the registered load in the band 3' act on the two levels as the three weak directions, and the write of a gateway moves one −3 load between two observers. No charged or neutral spin-one mode travels."},
    'Z': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'No object apart from those listed for the W boson. A neutral direction that mixes with a weak direction needs a weak direction selected by the settled state, which the law does not have.'},
    'H': {'status': 'open', 'evidence': ['model/candidate_laws/frame_transport/particle_search/README.md', 'model/candidate_laws/frame_transport/particle_search/results.json'],
          'note': 'The block of contents with one −3 load has the labels of the Higgs doublet. It is a framed load under exclusion and takes −1 under a full turn of the cell. No scalar resonance and no selected weak direction was found.'},
}


def run(argv=None):
    from .witness import main
    return main(argv)
