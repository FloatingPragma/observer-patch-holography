"""Registered narrow-band pilot with passive face masks and an identical late launch."""

import argparse
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as Q
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ....electric import ElectricField
from ...row_29.spatial_carrier import camera_charts, magnetic_records, prepare_wave, source
from ..radar_chords.experiment import digest, require
from ..radar_chords.locality import sha
from ..radar_chords.passive_front import ARCHIVE
from .band_supply import WIDE_SHA, graph


HOME = (-2,-5)
TARGETS = ((0,-5),(2,-5),(4,-5))
DRIVE = [round(16*np.exp(-0.5*((n-48)/16)**2)*np.cos(.27*(n-48))) for n in range(97)]
WINDOW = 192
SECOND_EPOCH = 24


def observe(adjacency, home, source_word):
    """Store 9^(n+1) times the source and receiver magnetic words as exact ints."""
    require(all(len(f)==6 for f in adjacency.faces.values()), 'Expected six-sided source words')
    cells = sorted(adjacency.faces)
    index = {c:i for i,c in enumerate(cells)}
    h = index[home]
    rims,g,_ = graph([adjacency.faces[k] for k in cells])
    links = [list(g[j]) for j in range(len(cells))]
    K_home = [6 if j==h else -1 if h in links[j] else 0 for j in range(len(cells))]
    previous, current, scale = [0]*len(cells),[0]*len(cells),1
    for n in range(WINDOW):
        drive = source_word[n] if n < len(source_word) else 0
        # E receives a stocked winding +3u*C_home immediately before B^-.
        # Then B_next-2B+B_prev = -K B/9-K_home*u, with B_0=B_-1=0.
        following = [12*current[i]+sum(current[j] for j in ns)-81*previous[i]-9*scale*drive*K_home[i]
                     for i,ns in enumerate(links)]
        previous,current,scale = current, following, scale*9
        yield cells, current, scale


def root_word(aperture, drive):
    return [Q(xs[positions.index(HOME)],scale) for positions,xs,scale in observe(aperture,HOME,drive)]


def exact_native_control(full, aperture, drive):
    park_full, stock, routes, _ = source(full)
    park = ElectricField(aperture.edges,{e:park_full.read(*e) for e in aperture.edges},faces=aperture.faces.values())
    active = deepcopy(park)
    B = P = None
    commands = 0
    for n,(names,xs,denom) in enumerate(observe(aperture,HOME,drive)):
        if n == 24:
            break
        if drive[n]:
            active = prepare_wave(aperture,active,stock,routes,{HOME:drive[n]})
            commands += 1
        B = next(magnetic_records(active,aperture,1,B))
        P = next(magnetic_records(park,aperture,1,P))
        readings = dict(zip(aperture.faces,(a-b for a,b in zip(B,P,strict=True)),strict=True))
        require(all(Q(v,denom)==readings[name] for name,v in zip(names,xs,strict=True)), 'Compressed recurrence mismatches native signed update')
    require(commands>0, 'Reference did not check the source drive')
    return commands


def phase_diagnostic(source_wave, echo):
    # Causal, finite complex envelope filter. Fitting a translated envelope
    # to a distorted waveform still does not establish an optical arrival.
    tap=np.arange(81)
    filter_=np.hanning(81)*np.exp(1j*.27*(tap-40))
    def envelope(v):
        return abs(np.convolve(v,filter_)[:WINDOW])
    s,r = envelope(source_wave),envelope(echo)
    base = np.arange(56,139)
    a = s[base]/np.linalg.norm(s[base])
    deviations = [float(np.linalg.norm(a-r[base+d]/np.linalg.norm(r[base+d]))**2) for d in range(53)]
    best = int(np.argmin(deviations))
    return {'best_template_shift_updates': best, 'squared_shape_discrepancy': round(deviations[best],8),
            'template_shift_boundary_hit': best in (0,len(deviations)-1),
            'filtered_envelope_peak_index_before_176': int(np.argmax(r[:176]))}


def comparison(aperture):
    p = root_word(aperture,DRIVE)
    late = [0]*SECOND_EPOCH+DRIVE
    early_both = DRIVE+[0]*SECOND_EPOCH
    both = [a+b for a,b in zip(early_both,late,strict=True)]
    q = root_word(aperture,late)
    require(root_word(aperture,both) == [a+b for a,b in zip(p,q,strict=True)], 'Full-aperture superposition failed')
    each = []
    for target in TARGETS:
        reduced = replace(aperture, faces={k:f for k,f in aperture.faces.items() if k!=target})
        r1, r2 = root_word(reduced,DRIVE), root_word(reduced,late)
        require(root_word(reduced,both) == [a+b for a,b in zip(r1,r2,strict=True)], 'Shuttered superposition failed')
        before = [a-b for a,b in zip(p,r1,strict=True)]
        after = [a-b for a,b in zip(q,r2,strict=True)]
        require(any(before) and not any(after[:SECOND_EPOCH]) and after[SECOND_EPOCH:] == before[:-SECOND_EPOCH],
                'Passive response was not an exact translated copy')
        hits = phase_diagnostic(DRIVE,[float(z) for z in before])
        each.append({'target_face':target, 'face_owners':aperture.faces[target],
                     'first_signed_echo_update':next(i+1 for i,x in enumerate(before) if x),
                     'late_relative_records_identical':WINDOW-SECOND_EPOCH,
                     'exact_early_echo_sha256':digest([str(x) for x in before]), **hits})
    each[2]['held_shift_prediction_from_first_two'] = 2*each[1]['best_template_shift_updates']-each[0]['best_template_shift_updates']
    each[2]['held_peak_index_prediction_from_first_two'] = (2*each[1]['filtered_envelope_peak_index_before_176']
                                                            -each[0]['filtered_envelope_peak_index_before_176'])
    return each


def modal_diagnostic(g, source_index):
    gram = 6*np.eye(len(g))-nx.to_numpy_array(g,nodelist=list(range(len(g))))
    eigen, modes = np.linalg.eigh(gram)
    require(float(eigen.min())>0 and float(eigen.max())<36,'Oscillator branch is not stable')
    omega = 2*np.arcsin(np.sqrt(eigen)/6)
    driven_spectrum = np.exp(-1j*np.outer(omega,np.arange(len(DRIVE)))) @ np.asarray(DRIVE)
    weights = abs(eigen*modes[source_index,:]*driven_spectrum/np.sin(omega))**2
    selected = omega < 1/3
    return {'modes_below_one_third_numerical': int(sum(selected)),
            'squared_free_magnetic_modal_amplitude_in_band_fraction_numerical':
            round(float(sum(weights[selected])/sum(weights)),7)}


def audit(archive):
    require(sha(archive/'level202-r7904'/'manifest.json')==WIDE_SHA, 'Unexpected run manifest')
    card, charts = camera_charts()
    require(card['manifest_sha256']==WIDE_SHA, 'Wrong registered wave chart')
    coverage = []
    for name, aperture in charts.items():
        cells = sorted(aperture.faces)
        _,g,_ = graph([aperture.faces[k] for k in cells])
        require([nx.shortest_path_length(g,cells.index(HOME),cells.index(t)) for t in TARGETS] == [2,4,6], 'Source layout changed')
        commands = exact_native_control(aperture,aperture,DRIVE)
        coverage.append({'aperture':name, 'cross_checked_native_updates':24, 'nonzero_source_steps_cross_checked':commands,
                         'untimed_modal_diagnostic': modal_diagnostic(g,cells.index(HOME)),
                         'shutter_return_words':comparison(aperture)})
    f=2*np.pi*np.fft.rfftfreq(8192)
    power=abs(np.fft.rfft(DRIVE,8192))**2
    power[[0,-1]] *= .5  # DC and Nyquist have no negative-frequency partner
    return {'manifest_sha256':WIDE_SHA, 'source_face':HOME, 'signed_windings':sum(abs(w) for w in DRIVE),
            'input_fraction_power_below_one_third_radian_per_update':round(float(sum(power[f<1/3])/sum(power)),8),
            'late_launch_offset_updates':SECOND_EPOCH, 'coverages':coverage,
            'scope':'Integer closed stock drive followed by free field, on static prepared masks. No moving beacon or calibrated light flight. Causal filtered lag fit is diagnostic.'}


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--archive',type=Path,default=ARCHIVE)
    args.add_argument('--verify',action='store_true')
    opt = args.parse_args()
    result=json.dumps(audit(opt.archive),sort_keys=True,indent=2)+'\n'
    if opt.verify:
        require(result==Path(__file__).with_name('packet-return.json').read_text(),'Packet return differs from registered result')
        print('Verified local signed packet returns at both launch epochs')
    else:
        print(result,end='')
