"""Fixed Loom two-band field instrument on original and replica Spindle inboxes."""
import json
from pathlib import Path

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import connection, facets, quantum_surface as quantum, relativity as kg
from . import centred_order as order, growing_view as view
from .clock import HERE, LOW


def prepare(info, first_difference):
    """No target channels or simulator trajectory enter the calculation of the source."""
    info = {key:info[key] for key in ('level','faces','neighbors','partners','ballots',
                                      'passes','records','records_sha256')}
    inst = kg.instrument(info)
    old = json.loads((kg.HERE/'facets.json').read_bytes())
    inst['facets'] = {level: np.repeat(old[level]['groups'][f"L{info['level']}"]['k'],
                                       facets.MULTIPLETS) for level in ('4','5')}
    mesh, model = kg.layout(info), connection.Mesh(info)
    if not np.array_equal(mesh.pair, model.ends):
        raise ValueError('different order of edges')
    codes = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    code = codes[mesh.pair[:,0], :, mesh.slot[:,0]].T
    current = code//3 % 3-code//27
    z = np.sqrt(kg.S)*first_difference/2
    a = np.expm1(1j*z)[:,None,None]
    # Same floating point operations as the generator, initialized solely from
    # the public contrast. The independent reader checks the short window.
    link = np.eye(5)+a*ports.P[mesh.port]+a.conj()*ports.Q[mesh.port]
    electric = np.zeros_like(link)
    phase = z.copy()
    polarization, check = [], []
    for gain in current:
        loops, gradient = model.evaluate(link)
        values = connection.channels(loops)
        magnetic = ((2*values[:,1]-3*values[:,3])/5)*inst['sgn']
        polarization.append((magnetic-phase@inst['C'])@inst['V'])
        before = connection.central(electric)@inst['P']
        link, electric = model.step(link, electric, gain, gradient)
        after = connection.central(electric)
        check.extend((before, magnetic@inst['V'], after@inst['P']))
        phase += kg.H*after
    data = dict(x0=z@inst['P'],j=current@inst['P'],m=np.asarray(polarization))
    short = kg.source(mesh,z,current[:kg.WINDOW],inst)
    error = float(np.max(abs(short['m']-data['m'][:kg.WINDOW])))
    expected = kg.propagate(**data,k=inst['k'])
    discrepancy = float(np.max(abs(np.asarray(check)-expected)))
    if discrepancy > 1.e-7 or error > 1.e-5:
        raise ValueError((discrepancy,error))
    return inst, data, dict(oscillator=discrepancy, independent_early=error)


def projected(tape, inst):
    loops = (2*tape['rate'][:,:,1]-3*tape['rate'][:,:,3])/5
    return np.stack([((tape['lo']+tape['hi'])/2)@inst['P'],
                     (loops*inst['sgn'])@inst['V'], tape['close']@inst['P']],
                    axis=1).reshape(-1,24)


def compare(inst, source, y, ell, stop):
    b = kg.band(ell)
    args = dict(x0=source['x0'][b],j=source['j'][:stop,b],m=source['m'][:stop,b])
    data = y[:3*stop,b]
    k = inst['k'][b]
    actual_mean = kg.propagate(**args,k=k)
    predicted = np.full_like(k,inst['model']['kg'][ell-1])
    result = {}
    for name in ('field','classical','no_polarization'):
        driven = args if name != 'no_polarization' else dict(args,m=np.zeros_like(args['m']))
        proposal = kg.propagate(**driven,k=predicted)
        result[name] = kg.score(actual_mean,data,proposal,predicted,inst['alpha'][b],
                                0. if name == 'classical' else kg.ACTION)
    if ell == 3:
        for level, gains in inst['facets'].items():
            proposal = kg.propagate(**args,k=gains[b])
            result['facets_'+level] = kg.score(actual_mean,data,proposal,gains[b],
                                               inst['alpha'][b],kg.ACTION)
    return result


def summarize(rows):
    return {name:kg.summary(sum(row[name] for row in rows)) for name in rows[0]}


def report():
    result = dict(facets_sha256=view.trial_booking.digest(kg.HERE/'facets.json'),
                  manifests=view.PINS, action=kg.ACTION, modular_step=LOW/np.log(3),
                  field_step=kg.H, layouts={}, histories={}, groups={})
    for part,pin in view.PINS.items():
        base = HERE if part == 'fit' else HERE/'clock_replica'
        manifest = base/'manifest.json'
        if view.trial_booking.digest(manifest) != pin:
            raise ValueError('changed reference')
        sums, budget = {}, 0.
        for key,row in json.loads(manifest.read_bytes()).items():
            path = base/'records'/key
            if {f.name:view.trial_booking.digest(f) for f in order.files('spindle', path)} != row['files']:
                raise ValueError('different archive')
            raw, original, book = order.open_history('spindle', path)
            info, tape, hands, got = order.observer.delivered(raw,original,book,0,corner_bundle=True)
            other = order.observer.delivered(raw,original,book,len(info['faces'])-1,corner_bundle=True)
            if ([got, other[3]] != row['receipts'] or info != other[0] or 'seed' in info
                    or not np.array_equal(hands,other[2])):
                raise ValueError('different deliveries')
            for name in tape:
                np.testing.assert_array_equal(tape[name],other[1][name],strict=True)
            inst, model, errors = prepare(info,tape['lo'][0]-tape['hi'][0])
            y = projected(tape,inst)
            length = len(hands)
            if length != info['passes']:
                raise ValueError('clock')
            result['layouts'][key[:2]] = dict(speed2=inst['model']['speed2'],
                mass2=inst['model']['mass2'], alignment=inst['alignment'])
            budget += sum(quantum.norm2(quantum.budget(length,k,a),kg.ACTION)
                          for k,a in zip(inst['k'][:8],inst['alpha'][:8],strict=True))
            record = result['histories'][key] = dict(writes=length, numerical=errors)
            for window,stop in [('early',min(kg.WINDOW,length)),('whole',length)]:
                scores = [compare(inst,model,y,n,stop) for n in (1,2,3)]
                for band,rows in [('low',scores[:2]),('third',scores[2:])]:
                    label = window+'_'+band
                    record[label] = summarize(rows)
                    sums.setdefault(label,[]).extend(rows)
            print(key,length,errors,flush=True)
        result['groups'][part] = {name:summarize(rows) for name,rows in sums.items()}
        result['groups'][part]['tv_low_covariance'] = float(np.sqrt(budget/8))
    return result


if __name__ == '__main__':
    data = report()
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
