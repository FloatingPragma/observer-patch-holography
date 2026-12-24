"""One version ahead of first receipt, during active writes only."""
import json
import numpy as np

from . import cutoff_paths, inside_out, impulse_phase, impulse_replay as ir
from . import phase_copies, phase_records, product_replay as replay
from .law import HERE

DESIGNS = {'on_time':{},'delayed':dict(delay=1.),'earlier_force':dict(sample='both')}


def dependency(d,distance,length):
    """Earliest sufficient version for the input set. No observed values."""
    owner = phase_copies.holders(d.mesh)[0]
    seam = distance[d.mesh.pair].min(1)
    loop = np.min(np.where(owner,distance,len(distance)),axis=1)
    ring = np.abs(d.C).astype(int)
    ready = seam+1
    opening,circuit = [],[]
    for n in range(1,length+1):
        opening.append(np.zeros_like(seam) if n==1 else ready)
        needed = np.max(ring*ready[:,None],axis=0)
        circuit.append(needed)
        # Carry the former electric term, both incident forces and this gain.
        ready = np.maximum.reduce([ready,np.max(ring*needed,axis=1),seam+n])
    return seam,loop,np.array(opening),np.array(circuit)


def select(d,distance,length,active):
    seam,loop,o,c = dependency(d,distance,length)
    label = np.arange(1,length+1)[:,None]
    def eligible(address,needed):
        v = label+address-1
        return (v<active)&(v>=distance.max())&(v>=needed)&(label>=2)
    return seam,eligible(seam,o),eligible(loop,c)


def previous(info,seam,v,t,first,gains):
    """Materialize the already imported decoder inputs and no outcome array."""
    public = {k:info[k] for k in ('level','faces','partners')}
    z = np.zeros_like(first)
    have = 1+seam<=v
    z[have] = first[have]
    seen = np.arange(1,t+1)[:,None]+seam<=v
    j = np.zeros((t,len(seam)))
    j[seen] = gains[:t][seen]
    return replay.Source(public,z,j)


def before(src,seam,mask):
    """Recompute each issue from a new, censored input. t is zero based."""
    t,e = np.nonzero(mask)
    issue = t+seam[e]
    ans = np.full(len(e),np.nan)
    for v in np.unique(issue):
        use = issue==v
        partial = previous(src.info,seam,v,int(t[use].max()),src.first,src.gain)
        # The current opening mean equals the preceding closing mean.
        close = replay.predict(partial,0.)[1]
        ans[use] = close[t[use]-1,e[use]]
    return ans


def stats(y,ref,pred):
    v = ir.measure(y,ref,pred)
    return replay.compare([{'x':v}])['x']


def evaluate(d,length=60):
    _,D,(parents,_,_) = cutoff_paths.archive(d.key)
    T = len(d.stock)
    imported = inside_out.counts(parents,T)
    if not np.array_equal(imported,D):
        raise ValueError('wrong first import')
    p = impulse_phase.sites(d)
    src,(opening,close,_) = replay.record(d.key,length)
    # Reference for an independent check. Do not feed these into before().
    reference = {name:ir.forecast(src,p,**opt)[0] for name,opt in DESIGNS.items()}
    # No drift, same force rule. The opening pulse stays fixed throughout.
    first_force = src.gain[0]-reference['on_time'][1]
    reference['frozen'] = np.cumsum(np.vstack([np.zeros(len(first_force)),src.gain[:-1]-first_force]),axis=0)
    out,masks,examples = {},[],{}
    for h in (0,319):
        seam,mask,loops = select(d,imported[h],len(opening),T)
        t,e = np.nonzero(mask)
        issue = t+seam[e]
        estimate = before(src,seam,mask)
        discrepancy = np.max(abs(estimate-reference['on_time'][mask]))
        if not discrepancy<1.e-6:
            raise ValueError((d.key,h,'inadmissible input',discrepancy))
        y = opening[mask]
        last = close[t-1,e]
        order = np.lexsort((e,issue))
        out[str(h)] = dict(first=int(issue.min()),last=int(issue.max()),issues=len(np.unique(issue)),
                           loops=int(loops.sum()),seams=len(np.unique(e)),near=int((seam[e]==0).sum()),
                           prefix_error=float(discrepancy),
                           rmse=float(np.mean((y-estimate)**2)**.5),
                           copy_rmse=float(np.mean((y-last)**2)**.5),
                           copy_nats=float((len(y)*np.log(2)+(y-last)@(y-last)/6-
                                             (y-estimate)@(y-estimate)/3)/2),
                           score={k:stats(y,estimate,v[mask] if k!='on_time' else estimate)
                                  for k,v in reference.items()})
        examples[str(h)] = np.column_stack([issue,e,t+1,last,estimate,reference['delayed'][mask],
                                            reference['earlier_force'][mask],y])[order]
        masks.append(mask)
    out['common'] = int((masks[0]&masks[1]).sum())
    return out,examples


def run():
    data = {}
    for d in phase_records.group(2):
        results,_ = evaluate(d)
        data[d.key] = results
        for h in ['0','319']:
            r = results[h]
            print(d.key,h,r['issues'],r['loops'],r['near'],r['score']['on_time']['n'],
                  round(r['rmse'],3),round(r['copy_rmse'],3),
                  *[round(v.get('rival_z',v.get('upper')),3) for v in r['score'].values()],
                  results['common'],flush=True)
    return data


if __name__=='__main__':
    (HERE/'impulse_inbox.json').write_text(json.dumps(run(),indent=2,allow_nan=False)+'\n')
