"""Compare complete source laws under four inequivalent product completions."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.charged_leptons import (
    __main__ as source, detector as d,
)
from ...clock_readout import run_cli
from ...observer_metrology.decay_products.__main__ import completions

HERE = Path(__file__).resolve().parent


def two_state_step(z, energy, coefficient):
    free = np.array([z[2], z[1]*np.exp(-1j*energy/d.MESH)])
    h = np.array([[0, coefficient], [coefficient, 0]])
    return expm(-1j*h/d.MESH) @ np.diag(free), 1-abs(free)**2


def build_completion(z, particles, coefficient):
    particles = np.asarray(particles, float)
    count = len(particles)
    dim = 2 if count == 1 else 4
    # Bit 0/1 for a one-product space, or 00/01/10/11 for the pair.
    if count == 1:
        occupations = np.array([[0], [1]])
    else:
        occupations = np.array([[0,0], [0,1], [1,0], [1,1]])
    energy = occupations @ particles[:, 0]
    momentum = occupations @ particles[:, 1]
    charge = occupations @ particles[:, 3]
    emitted = dim-1
    v = np.zeros((2*dim, 2), complex)
    v[0, 0] = 1
    v[dim+emitted, 1] = 1
    h = np.zeros((2*dim, 2*dim))
    h[0, dim+emitted] = h[dim+emitted, 0] = coefficient
    free = np.repeat(z[[2,1]], dim) * np.tile(np.exp(-1j*energy/d.MESH), 2)
    step = expm(-1j*h/d.MESH) @ np.diag(free)
    parent = np.diag(np.r_[np.ones(dim), np.zeros(dim)])
    bath_vac = np.diag(np.tile(occupations.sum(1)==0, 2).astype(float))
    total_energy = np.diag(np.repeat(d.energies(z)[[2,1]],dim)+np.tile(energy,2))
    return {"step":step, "loss":1-abs(free)**2, "embedding":v,
        "effects":{"parent":parent,"daughter":np.eye(2*dim)-parent,
                   "vacuum":bath_vac,"emitted":np.eye(2*dim)-bath_vac,
                   "total_energy":total_energy},
        "product_count":occupations.sum(1), "product_energy":energy,
        "product_charge":charge, "product_momentum":momentum,
        "particles":particles.tolist(), "emitted_index":emitted}


def histories(step, loss, stops=(96,192)):
    amp = np.zeros(len(loss), complex)
    amp[0]=1
    refused=np.zeros(len(loss))
    rows={}
    for tick in range(1, d.MESH*max(stops)+1):
        refused += loss*abs(amp)**2
        amp=step@amp
        if tick%d.MESH==0 and tick//d.MESH in stops:
            rows[tick//d.MESH]=np.stack([abs(amp)**2,refused])
    return rows


def run():
    """Prove a finite same-source ambiguity by explicit checked intertwiners."""
    prior=json.loads(source.PRIOR.read_bytes())
    zwords=source.source_words(prior)
    charts={}
    worst=0.0
    for chart in ("L12","L13"):
        z=zwords[chart]
        omega,_=d.mode_menu(z,source.source.OMEGA,True)
        energy=float(d.energies(z)[2]-d.energies(z)[1])
        coefficient=d.G/np.sqrt(len(omega)-1)
        original,loss=two_state_step(z,energy,coefficient)
        old=histories(original,loss)
        full,_=d.passive(z,omega,d.cold_starts())
        mode=int(np.argmin(abs(omega-energy)))
        if abs(omega[mode]-energy)>1e-13:
            raise ArithmeticError("no matched emitted mode")
        reference={"parent":np.diag([1.,0]),"daughter":np.diag([0.,1.]),
            "vacuum":np.diag([1.,0]),"emitted":np.diag([0.,1.]),
            "total_energy":np.diag(d.energies(z)[[2,1]]+[0,energy])}
        full_residual=0.0
        for stop in old:
            f=np.array([[full[stop].kept[2,0,2],full[stop].kept[1,mode,2]],
                        [full[stop].refused[2,0,2],full[stop].refused[1,mode,2]]])
            full_residual=max(full_residual,float(np.max(abs(f-old[stop]))))
        alternatives={}
        for name,particles in completions(energy).items():
            c=build_completion(z,particles,coefficient)
            v=c['embedding']; vd=v.conj().T
            step_residual=float(np.max(abs(c['step']@v-v@original)))
            loss_residual=float(np.max(abs(np.diag(np.sqrt(c['loss']))@v-v@np.diag(np.sqrt(loss)))))
            isometry=float(np.max(abs(vd@v-np.eye(2))))
            effects={key:float(np.max(abs(vd@effect@v-reference[key])))
                     for key,effect in c['effects'].items()}
            completed=histories(c['step'],c['loss'])
            where=np.argmax(abs(v),axis=0)
            terminal={str(stop):completed[stop][:,where].tolist() for stop in old}
            terminal_residual=max(float(np.max(abs(completed[n][:,where]-old[n]))) for n in old)
            product_index=c['emitted_index']
            totals=[float(c[k][product_index]) for k in ('product_energy','product_momentum','product_charge')]
            if max(abs(totals[i]-[energy,0,0][i]) for i in range(3))>1e-13:
                raise ArithmeticError("the aggregate energy/current records changed")
            blocked=build_completion(z,particles,0.)
            blocked_residual=float(np.max(abs(blocked['step']@v-v@original)))
            wrong_effect=float(np.max(abs(vd@np.zeros_like(c['effects']['emitted'])@v-reference['emitted'])))
            if blocked_residual<1e-5 or wrong_effect<0.9:
                raise ArithmeticError("the intertwiner sensitivity checks missed a changed source or reader")
            residual=max(step_residual,loss_residual,isometry,terminal_residual,*effects.values(),full_residual)
            worst=max(worst,residual)
            if residual>2e-12:
                raise ArithmeticError("a claimed same-source completion failed its transfer proof")
            alternatives[name]={"dimension":len(c['loss']),"particles_energy_momentum_mass_charge":particles,
                "aggregate_energy_momentum_charge":totals,
                "conditional_particle_count":int(c['product_count'][product_index]),
                "isometry_residual":isometry,"step_intertwining_residual":step_residual,
                "loss_intertwining_residual":loss_residual,
                "compressed_effect_residuals":effects,"terminal_kept_refused_laws":terminal,
                "terminal_residual":terminal_residual,
                "blocked_vertex_intertwining_residual":blocked_residual,
                "wrong_emitted_reader_compression_residual":wrong_effect}
        charts[chart]={"emitted_energy":energy,"vertex_coefficient":coefficient,
            "two_state_vs_full_passive_residual":full_residual,
            "source_kept_refused_laws":{str(n):p.tolist() for n,p in old.items()},
            "completions":alternatives}
    return {"schema":"oph.mv.product_intertwiner.v1",
        "protocol_sha256":sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
        "source_receipt_sha256":sha256((source.HERE/'results.json').read_bytes()).hexdigest(),
        "summary":{"max_source_and_record_residual":worst,
            "max_residual_scientific":format(worst,'.17e'),
            "residual_acceptance_bound":2e-12,
            "inequivalent_completions_per_source":4,
            "light_individual_neutral_products_identified_by_original_instrument":False},
        "charts":charts,
        "execution":"Finite matrices and cumulative complete refusal laws, no random samples and no physical-laboratory acquisition.",
        "scope":"The supplied passive source's reached middle-to-terminal component and its original record instrument. Additional individual-product readers distinguish the supplied completions."}


if __name__ == "__main__":
    run_cli(__file__,run)
