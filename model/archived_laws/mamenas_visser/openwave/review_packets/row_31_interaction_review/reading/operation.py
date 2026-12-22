"""Full native graph operators, separately measured free waves and stationary Green returns."""
import math
import numpy as np
from scipy import linalg,sparse
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import eigs,eigsh
from model.executable_model import carrier
from ..central_probe.field import matched_age
from .gate import BETA,VECTORS,programme_boards

PILOTS=2**58
ORIGINAL=2**59
STEP=np.exp(1j*BETA)-1
CHUNK=2**48
U,V=VECTORS[[0,1]]
GAIN1=float(np.dot(U+V,U+V)/16)
GAIN2=float(np.dot(np.cross(U,V),np.cross(U,V))/64)


def gamma(s):
    return BETA*np.sqrt(GAIN1*s*s+GAIN2*s**4)


def binomial(rng,n,p):
    """Count independent subbanks, each within exactly represented integer range."""
    n=int(n)
    batches,tail=divmod(n,CHUNK)
    return int(rng.binomial(CHUNK,np.clip(p,0,1),batches).sum())+int(rng.binomial(tail,np.clip(p,0,1)))


def booking(h,rng):
    # Pilot probabilities are small; each binomial n can be exactly decomposed
    # into 2^48-start independent groups. Even the largest totals fit int64.
    groups=PILOTS//CHUNK
    aa=np.zeros(len(h),dtype='int64')
    ab=aa.copy()
    for _ in range(groups):
        aa+=rng.binomial(CHUNK,h*(1-h))
        ab+=rng.binomial(CHUNK,h/2)
    s=np.sqrt(np.clip((4.*ab-2.*aa)/PILOTS,0,2))
    phases=-gamma(s)
    return phases,{'AAminus':aa.tolist(),'BBminus':0,'ABminus':ab.tolist()}


def eig_low(a,k):
    n=a.shape[0]
    if n<=300:
        vals,vec=linalg.eig(a.toarray(),check_finite=False)
    else:
        v0=np.random.default_rng(31687).normal(size=n)
        vals,vec=eigs(a,k=k,which='SR',tol=2e-11,v0=v0,maxiter=6000)
    ids=np.argsort(vals.real)
    return vals[ids],vec[:,ids]


def operator(lap,ph,background):
    """In units 2E, the real part of this matrix's eigenvalues has the sign
    of the exact clock's angle relative to its calibrated zero.
    """
    e=round(float(lap.diagonal().sum()/2))
    diag=np.exp(1j*(ph-background))
    return STEP/1j*lap@sparse.diags(diag)+sparse.diags((2*e/1j)*np.expm1(1j*(ph-background)))


def low(lap,ph,background,k):
    a=operator(lap,ph,background)
    val,vec=eig_low(a,k)
    scale=float(lap.diagonal().sum())
    roots=1+1j*val/scale
    resid=np.linalg.norm(a@vec-vec*val,axis=0)
    assert max(resid)<1.5e-7
    ids=np.argsort(np.angle(roots))
    return roots[ids],vec[:,ids],float(max(resid))


def merge_bands(phase,widths):
    # A high-energy broad pole can reach back across several narrower centres.
    # Sweep the LEFT ENDS of all intervals, including positive-centred poles.
    intervals=[]
    for lo,hi in sorted(zip(phase-widths,phase+widths,strict=True)):
        lo,hi=float(lo),float(hi)
        if not intervals or lo>intervals[-1][1]:
            intervals.append([lo,hi,1])
        else:
            intervals[-1][1]=max(intervals[-1][1],hi)
            intervals[-1][2]+=1
    return intervals


def census(lap,ph,bg):
    a=operator(lap,ph,bg)
    # The dense run counts the whole finite spectrum, including dark roots.
    # A clean full replay independently computes every one again.
    z=linalg.eigvals(a.toarray(order='F'),check_finite=False,overwrite_a=True)
    roots=1+1j*z/lap.diagonal().sum()
    from .archive_spectrum import compare,HERE
    import json
    if (HERE/'root_spectra.json').is_file():
        reference=json.loads((HERE/'root_spectra.json').read_text())
        compare(roots,reference[str(lap.shape[0]//12)])
    phase=np.angle(roots)
    widths=2*np.arcsin(np.clip((1-abs(roots))/(2*np.sqrt(abs(roots))),0,1))
    order=np.argsort(phase)
    intervals=merge_bands(phase,widths)
    return {'all_finite_roots':len(z),'below_uniform':int(np.sum(phase < -1e-12)),
            'own_width_below_uniform':int(np.sum(phase+widths < -1e-12)),
            'isolated_below_edge_bands':[v for v in intervals if v[1]<0],
            'near_zero_separation':float(min(abs(phase))),
            'lowest_scaled_phases':(phase[order][:12]*lap.diagonal().sum()).tolist()}


def read(w,ph,edges,rng,measurement_rotation=0.):
    """Direct interferometer on granted material; all original starts exit once."""
    f=np.exp(1j*ph)*w
    a,b=edges.T
    base=np.vdot(w,f)
    each=base+STEP*(w[a]-w[b]).conj()*(f[a]-f[b])/2
    z=each.mean()*np.exp(-1j*measurement_rotation)
    target=float(np.mean(abs(each)**2))
    return detector_return(z,target,rng)


def detector_return(z,target,rng):
    """Count signed accepted, wrong-output and early-stop bins on original starts."""
    qs={}
    for name,v in [('X',z.real),('Y',z.imag)]:
        grant=binomial(rng,ORIGINAL,1/64)
        wrong=binomial(rng,grant,(1-target)/2)
        plus=binomial(rng,grant-wrong,(1+target+2*v)/(2*(1+target)))
        qs[name]=[plus,grant-wrong-plus,wrong,ORIGINAL-grant]
    return qs


def free_modes(lap):
    n=lap.shape[0]
    if n<300:
        val,vec=linalg.eigh(lap.toarray())
    else:
        val,vec=eigsh(lap,k=32,which='SM',tol=8e-12,v0=np.random.default_rng(5144).normal(size=n))
    ids=[]
    for i in np.argsort(val):
        if not ids or abs(val[i]-val[ids[-1]])>1e-6:
            ids.append(i)
        if len(ids)==4: break
    return [(float(max(0,val[i])),vec[:,i]) for i in ids]


def separated_free(lap):
    """Additional source-blind calibration at three separated graph eigenvalues."""
    n=lap.shape[0]
    if n<300:
        vals,vecs=linalg.eigh(lap.toarray())
    out=[]
    for target in (.5,1.,2.):
        if n>=300:
            vals,vecs=eigsh(lap,k=4,sigma=target+1e-5,which='LM',
                           v0=np.random.default_rng(9763).normal(size=n))
        i=np.argmin(abs(vals-target))
        out.append((target,float(vals[i]),vecs[:,i]))
    return out


def fixed_high_launch(board):
    """Project address zero into cell waves whose external seam amplitudes match."""
    eye=np.eye(12)
    a=carrier.cell().adjacency().toarray()
    root=math.sqrt(5)
    # The four measured cell adjacency eigenvalues are 5, sqrt(5), -1, -sqrt(5).
    local=(a-5*eye)@(a+eye)@(a+root*eye)/((root-5)*(root+1)*2*root)
    proj=sparse.kron(sparse.eye(board.cells),local,format='csc')
    wave=proj[:,0].toarray().ravel()
    if board.external:
        end=np.asarray(board.external)
        rows=np.arange(len(end))
        constraints=sparse.csr_matrix((np.r_[np.ones(len(end)),-np.ones(len(end))],
                                      (np.r_[rows,rows],np.r_[end[:,0],end[:,1]])),
                                     shape=(len(end),board.n))
        cross=proj@constraints.T
        gram=(constraints@cross).toarray()
        wave-=cross@linalg.solve(gram,constraints@wave,assume_a='pos')
    wave/=np.linalg.norm(wave)
    assert np.linalg.norm(board.laplacian()@wave-(5-root)*wave)<2e-12
    # The marked-wave source accepts signed integer coefficients in address
    # order. These are the actual finite-resolution settings fed to the reader.
    return np.rint(2**36*wave).astype(np.int64).tolist()


def fixed_high_gradient(code,edges,rng):
    """Use exact second/fourth integer edge moments for the programmed return."""
    norm=sum(x*x for x in code)
    squares=[(code[a]-code[b])**2 for a,b in edges]
    level=sum(squares)/norm
    mean=level/(2*len(edges))
    fourth=sum(x*x for x in squares)/(4*len(edges)*norm**2)
    # On edge e the arm = 1+STEP*t_e, t_e=(w_a-w_b)^2/2.
    # The pooled return probability is E|arm|²=1-|STEP|²(E t_e - E t_e²).
    kernel=1+STEP*mean
    target=1-abs(STEP)**2*(mean-fourth)
    assert abs(level-(5-math.sqrt(5)))<1e-12
    return {'laplacian_q2':level,'gradient_starts':2**38,'odd':binomial(rng,2**38,mean),
            'free_predicted':[float(kernel.real),float(kernel.imag)],
            'one_clock':detector_return(kernel,target,rng)}


def gradient_read(level,w,edges,rng):
    scale=2*len(edges)
    prob=float(np.mean(abs(w[edges[:,0]]-w[edges[:,1]])**2/2))
    assert abs(prob-level/scale)<1e-13
    kernel=1+STEP*level/scale
    return {'laplacian_q2':level,'gradient_starts':2**38,'odd':binomial(rng,2**38,prob),
            'free_predicted':[float(kernel.real),float(kernel.imag)],
            'one_clock':read(w,np.zeros(len(w)),edges,rng)}

def mode_record(z,w,radius,scale):
    p=abs(w)**2
    width=2*math.asin(max(0,(1-abs(z))/(2*math.sqrt(abs(z)))))
    return {'phase':float(np.angle(z)),'radius':float(abs(z)),'half_width':width,
            'scaled_phase':float(np.angle(z)*scale),'scaled_width':width*scale,
            'core_share':float(p[0]),'mean_radius':float(np.dot(p,radius)),
            'ipr':float(np.dot(p,p)),'mass_by_shell':np.bincount(radius,weights=p).tolist()}


def run_board(board,with_census=True):
    h,k,t,terms,err=matched_age(board)
    receivers,settings,gate_error=programme_boards(board)
    lap=board.laplacian().tocsr()
    edges=np.array(board.seams)
    scale=2*len(edges)
    p0=-float(gamma(np.sqrt(2)/board.n))
    field=-gamma(np.sqrt(2)*h)
    radii=shortest_path(board.adjacency(),indices=0,unweighted=True).astype(int)
    shells=np.bincount(radii)
    ideal,modes,numerr=low(lap,field,p0,28)
    data={'ports':board.n,'seams':len(edges),'age':t,'menu':k,'source_numerical_error':err,
          'radius':int(max(radii)),'volume_shells':shells.tolist(),
          'mean_marker_by_shell':(np.bincount(radii,weights=h)/shells).tolist(),
          'source_profile':h.tolist(),'cartridge_representatives_and_settings':settings,
          'native_gate_residual':gate_error,'full_internal_receivers':receivers,
          'ideal_ground_and_low_modes':[mode_record(z,w,radii,scale) for z,w in zip(ideal[:12],modes.T[:12],strict=True)],
          'scaled_A_residual':numerr,'labs':{}}
    if with_census:
        data['all_roots']=census(lap,field,p0)
    prepared=free_modes(lap)
    additional=separated_free(lap)
    code=fixed_high_launch(board)
    data['high_free_launch']={'reference_address':0,'amplitude_scale':2**36,
                              'signed_address_coefficients':code}
    for lab in (311823,311857):
        streams=[np.random.default_rng(s) for s in np.random.SeedSequence((lab,board.n)).spawn(4)]
        f,book=booking(h,streams[0])
        u,uniform=booking(np.full(board.n,1/board.n),streams[1])
        zu,wu,nerr=low(lap,u,p0,8)
        zero=p0+float(np.angle(zu[0]))
        zs,ws,sres=low(lap,f,zero,12)
        free=[]
        for level,w in prepared:
            free.append(gradient_read(level,w,edges,streams[2]))
        separated=[]
        sep_rng=np.random.default_rng((lab,board.n,93017))
        for target,level,w in additional:
            if target==2.:
                assert abs(level-(5-math.sqrt(5)))<1e-10
                record=fixed_high_gradient(code,edges,sep_rng)
            else:
                record=gradient_read(level,w,edges,sep_rng)
            separated.append(dict(target=target,**record))
        data['labs'][str(lab)]={'source_booking':book,'uniform_booking':uniform,
              'uniform_edge_phase':zero,'uniform_edge_clock':read(wu[:,0],u,edges,streams[3]),
              'uniform_edge_radius':float(abs(zu[0])),'free_modes':free,'separated_free':separated,
              'low_source_modes':[dict(mode_record(z,w,radii,scale),one_clock=read(w,f,edges,streams[3]))
                                      for z,w in zip(zs[:9],ws.T[:9],strict=True)],
              'scaled_residual':[nerr,sres]}
    return data
