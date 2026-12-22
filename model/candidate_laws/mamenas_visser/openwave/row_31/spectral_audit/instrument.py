"""Observed native register transfers and a measured central field appointment."""
import base64
import math
import zlib
import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from ..central_probe.instrument import radial_path

BANK = 2**50
RAMSEY = 2**46
RAW = 2**16
CAP = 768
VECTORS = law.port_vectors()[0]


def geometry(board):
    route = radial_path(board)
    hosts = route[1:]
    layers = [[(i, i+1) for i in range(s, len(hosts)-1, 2)] for s in (0, 1)]
    routes = []
    for i, j in layers[0]+layers[1]:
        a, b = hosts[i], hosts[j]
        c, d = sorted(set(board.neighbours[a])-set(route))[:2]
        moves = [(a,c), (b,a), (a,d), (c,a), (a,b), (d,a)]
        labels = {a:'A', b:'B', c:None, d:None}
        for x,y in moves:
            assert y in board.neighbours[x] and labels[x] is not None and labels[y] is None
            labels[x], labels[y] = labels[y], labels[x]
        assert labels == {a:'B', b:'A', c:None, d:None}
        routes.append([[int(x),int(y)] for x,y in moves])
    receiving = [(j,min(q for q in board.neighbours[j] if q not in route and q//12==j//12)) for j in hosts]
    slots = list(range(len(hosts)))
    for a,b in layers[0]+layers[1]:
        slots[a],slots[b] = slots[b],slots[a]
    forward = np.argsort(slots)
    indices = [0]
    while int(forward[indices[-1]]) != 0:
        indices.append(int(forward[indices[-1]]))
        assert len(indices)<=len(hosts)
    assert sorted(indices)==list(range(len(hosts)))
    return hosts,receiving,layers,routes,forward


def angle(edge,s):
    u,v = VECTORS[np.array(edge)%12]
    return float(law.THETA*np.linalg.norm(s*(u+v)/4+s*s*np.cross(u,v)/8))


def posted(h,receiving,rng,mutate,park_rng):
    out=[]
    for p,edge in zip(h,receiving,strict=True):
        a = int(rng.binomial(BANK,p*(1-p)))
        b = 0
        ab = int(rng.binomial(BANK,p/2))
        s = math.sqrt(np.clip((4*ab-2*a-2*b)/BANK,0.,2.))
        # Removing the phase on the travelling receiver is a hostile change.
        phi = -angle(edge,s)
        out.append({'AA_BB_AB_minus':[a,b,ab], 'posted_s':s, 'phase':phi,
                    'applied_phase':0. if mutate else phi,
                    'parked_XYplus':quadratures(np.exp(1j*(0. if mutate else phi)),RAMSEY,park_rng)})
    return out


def transfer_matrix(permutation,phase):
    n=len(phase)
    u=np.zeros((n,n),complex)
    u[permutation,np.arange(n)]=np.exp(1j*phase)
    return u


def mode(permutation,phase,k):
    n=len(phase)
    omega = (sum(phase)+2*math.pi*k)/n
    v=np.zeros(n,complex)
    v[0]=1/math.sqrt(n)
    j=0
    for _ in range(n-1):
        q=int(permutation[j])
        v[q]=v[j]*np.exp(1j*(phase[j]-omega))
        j=q
    assert np.linalg.norm(transfer_matrix(permutation,phase)@v-np.exp(1j*omega)*v)<2e-12
    return omega,v


def bernoulli_signed(value,n,rng):
    return int(rng.binomial(n,float(np.clip((1+value)/2,0,1))))


def quadratures(z,n,rng):
    return [bernoulli_signed(z.real,n,rng),bernoulli_signed(z.imag,n,rng)]


def clock_read(z,n,ticks,rng):
    per_launch=2*6*(n-1)*ticks
    loss=-np.expm1(per_launch*np.log1p(-(17/18)**CAP))
    reject=rng.binomial(RAMSEY,loss,2)
    return {'plus':[bernoulli_signed(val,RAMSEY-int(r),rng) for val,r in zip((z.real,z.imag),reject,strict=True)],
            'refusals':reject.tolist(), 'transfers_per_launch':per_launch}


def signed(bank,n=RAMSEY):
    x,y=[2*p/(n-r)-1 for p,r in zip(bank['plus'],bank['refusals'],strict=True)]
    return x+1j*y


def spectral_lines(phase,uniform,forward,layers,rng,mutate):
    n=len(phase)
    source_phase=np.zeros(n) if mutate else phase
    opposite=np.argsort(forward)
    records={}
    for k in (0,1,2):
        os,a=mode(forward,phase,k)
        _,b=mode(opposite,phase,k)
        ou,_=mode(forward,uniform,k)
        # Direct one-tick, actual source-register return into the independently
        # commissioned eigenmode analyzer. Never infer this from an N-tick alias.
        stepped=transfer_matrix(forward,source_phase)@a
        stationary_z=np.vdot(a,stepped)
        records[str(k)]={'source_one_clock_XYplus':clock_read(stationary_z,n,1,rng),
              'uniform_one_clock_XYplus':clock_read(np.exp(1j*ou),n,1,rng),
              'predicted_source_omega':float(os),'predicted_uniform_omega':float(ou)}
        # At non-circuit times the winding and local field both affect the
        # actual wave. Detector overlaps use actual applied (possibly mutated)
        # transfer matrices, with separate board-specific terminal mode adapters.
        zs=np.exp(1j*sum(source_phase))
        zu=np.exp(1j*sum(uniform))
        records[str(k)]['source_over_uniform_XYplus']={
            str(m*n+1):clock_read((zs*zu.conjugate())**m*stationary_z*np.exp(-1j*ou),n,m*n+1,rng)
            for m in (1,8,32)}
        # Balanced, per-radius standing-wave output; one launch returns one
        # address and one sign. Different quadratures use fresh launches.
        for t in (0,n+1):
            first=a if t==0 else zs*stepped
            second=b if t==0 else zs*(transfer_matrix(opposite,source_phase)@b)
            for name,c in [('X',1),('Y',-1j)]:
                probs=np.concatenate((abs(first+c*second)**2,abs(first-c*second)**2))/4
                per_launch=2*6*(n-1)*t
                loss=-np.expm1(per_launch*np.log1p(-(17/18)**CAP))
                refused=int(rng.binomial(RAW,loss))
                records[str(k)][name+'_address_plus_then_minus_t'+str(t)]=rng.multinomial(
                    RAW-refused,probs/probs.sum()).tolist()+[refused]
    # Sensitivity to replacing/correcting the pointer basis before sign copying.
    # Center-relative phase uses an exactly uniform comparator on this control.
    def mixed_spectrum(ph):
        u=np.diag(np.exp(1j*ph))
        for layer in layers:
            for i,j in layer:
                x,y=u[i].copy(),u[j].copy()
                u[i]=(x+y+1j*(x-y))/2
                u[j]=(x+y-1j*(x-y))/2
        assert np.linalg.norm(u.conj().T@u-np.eye(n))<2e-13
        return np.linalg.eig(u)
    # The source-free kinetic branch lies in [0,π]. Use (-π/2,3π/2]
    # to keep the physical free edge whole; Weyl angles shift by far less than π/2.
    def unwrap(roots):
        return np.mod(np.angle(roots)+np.pi/2,2*np.pi)-np.pi/2
    gu,modes=mixed_spectrum(source_phase)
    fu,_=mixed_spectrum(np.zeros(n))
    reference,_=mixed_spectrum(uniform)
    reference_edge=float(min(unwrap(reference)))
    comp=unwrap(gu)-reference_edge
    ix=np.argsort(comp)
    radius=np.arange(1,n+1)
    ctrl={'free_phase_range':[float(min(unwrap(fu))),float(max(unwrap(fu)))],
          'uniform_reference_edge':reference_edge,
          'source_minus_reference_sorted':comp[ix].tolist(),
          'mean_radius_sorted':(abs(modes[:,ix])**2).T.dot(radius).tolist(),
          'below_reference':int(np.sum(comp < -1e-10))}
    return records,ctrl


def renewed(h,gamma,rng):
    # A whole circuit traverses every address, regardless of sign history.
    # A single sign booking is active iff AB gave minus (BB always gives plus).
    assert np.ptp(gamma)<2e-12
    gamma=float(gamma[0])
    out={}
    for m in (1,16,128):
        theory=np.prod(1+h*(np.exp(-1j*gamma)-1)/2)**m
        counters={}
        for ei,name in enumerate(('X','Y')):
            activations=sum(rng.binomial(m,p/2,RAW) for p in h)
            bins=np.bincount(activations)
            rows=[]
            for count,total in enumerate(bins):
                zv=np.exp(-1j*gamma*count)
                plus=bernoulli_signed((zv.real,zv.imag)[ei],int(total),rng)
                rows.append([int(total),plus])
            counters[name]=rows
        out[str(m)]={'record_predicted_marginal':[theory.real,theory.imag],
                     'activation_counts_total_plus_by_B':counters}
    return out


def transport_log(n,rng):
    """A complete finite launch, both rails, with counts on every data route.

    For each move retain all AA/BB reject words, stays, and the final cross
    sign. One sample stores every appointment in its observed natural order.
    """
    categories=['++','+-','-+','--/+/stay','--/-/stay','--/+/move','--/-/move']
    prob=np.array([4/9,2/9,2/9,1/36,1/36,1/36,1/36])
    num=2*n*6*(n-1)
    lengths=rng.geometric(1/18,size=num)
    timeout=np.flatnonzero(lengths>CAP)
    completed=num if not len(timeout) else int(timeout[0])
    lengths=lengths[:min(completed+1,num)].copy()
    if completed<num:
        lengths[-1]=CAP
    # Nonterminal words have the conditional distribution given no move.
    tape=rng.choice(5,size=int(lengths.sum()),p=prob[:5]/sum(prob[:5])).astype('u1')
    ends=np.cumsum(lengths[:completed])-1
    tape[ends]=rng.integers(5,7,size=completed)
    return {'word_labels':categories,'counts':np.bincount(tape,minlength=7).tolist(),
            'first_move_words':tape[:lengths[0]].tolist(), 'raw_tape_b85_zlib':
            base64.b85encode(zlib.compress(tape.tobytes(),9)).decode('ascii'),
            'requested_transfers':num,'completed_moves':completed}
