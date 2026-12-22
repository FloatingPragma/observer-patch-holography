"""Full-site retained transposition, physical link initialization, fusion and an exchange-work receiver."""
from itertools import product
import math
import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from .contacts import EDGE,I3,I9,ODD,SHOTS,SW,emitted,outcomes,rotate


def motion_identity():
    q=6
    ident=np.eye(q*q);swap=ident.reshape(q,q,q*q).swapaxes(0,1).reshape(q*q,q*q)
    left=np.kron(np.eye(6)[:,3:],np.eye(6)[:,:3])
    en=left@left.T;arrival=swap@en@swap
    ops=law.pair_kraus(law.seam_kraus(EDGE,0));worst=0.
    for sign in (1,-1):
        P=(ident+sign*swap)/2
        for effect,target in [(en,left/2),(arrival,sign*swap@left/2)]:
            blocks=[effect@v@P@left for v in ops]
            assert sum(np.linalg.norm(x)>1e-13 for x in blocks)==1
            worst=max(worst,float(np.linalg.norm(sum(blocks)-target)))
    assert worst<1e-13
    return worst


def hardware(writer,frame,vec,reader,rng):
    x,y=frame[:,:2].T
    # Preparing unentangled orthogonal stocks gives native AA=BB=+ and sharp
    # AB=+ at zero actual posting. Negative original preparations are recorded.
    start=np.kron(x,y)
    pos=(I9+SW)/2;neg=(I9-SW)/2
    good=np.linalg.norm(pos@start)**2
    assert np.linalg.norm(pos@start-vec[:,0]/math.sqrt(2))<1e-12
    prepared=outcomes(rng,SHOTS,[good,1-good])
    # Directed source insertions into the same sector monitor distinguish
    # fusion mod two from a three-fold centre charge.
    s=writer['charged_runs'][0]['s'];turn=np.kron(np.linalg.matrix_power(rotate(s)[0],6),I3)
    fusion={}
    for k in (0,1,2,3):
        v=np.linalg.matrix_power(turn,k)@vec[:,0]
        odd=float((v.conj()@ODD@v).real)
        fusion[str(k)]=emitted(rng,odd,SHOTS)
    phase=np.exp(2j*np.pi/3)
    centre={name:[emitted(rng,(1+z.real)/2,SHOTS),emitted(rng,(1+z.imag)/2,SHOTS)]
             for name,z in [('native_real_normalized_trace',np.trace(rotate(s)[0])/3),
                            ('supplied_fundamental_centre',phase),('supplied_three_fundamentals',phase**3)]}
    A=np.eye(81).reshape((3,3,3,3,81))
    exchange=A.transpose(2,3,0,1,4).reshape(81,81)
    f=np.kron(ODD,I9);b=np.kron(I9,ODD)
    assert np.max(abs(exchange.T@f@exchange-b))==0
    assert np.max(abs(exchange.T@(f+b)@exchange-(f+b)))==0
    banks={}
    work=reader['odd_read']['even_odd_bins']
    for source in ('neutral_neutral','charged_neutral'):
        row=writer['contacts'][source]['even_odd_other_and_sharp_odd_by_input'][0]
        for gate in (False,True):
            p=float(row[3]);ps=[0,p] if gate else [p,0]
            # Prepare the receiver even; read the source-dependent pair of signs
            # jointly, or the fully calibrated work pointer on fresh copies.
            P=[1-p,0,p,0] if not gate else [1-p,p,0,0]
            banks[source+('/active' if gate else '/park')]={
                'field_receiver_00_01_10_11':outcomes(rng,SHOTS,P),
                'field_and_receiver_original_work':[outcomes(rng,SHOTS,[(1-a)*t+a*u for t,u in zip(work[0]['theory'],work[1]['theory'])]) for a in ps]}
    return {'all_36_dim_transport_max_error':motion_identity(),'original_link_initialization_even_or_declined':prepared,
            'one_two_three_like_charge_final_minus_plus':fusion,'centre_or_real_XY':centre,
            'all_81_receiver_columns_checked':81,'receiver':banks}
