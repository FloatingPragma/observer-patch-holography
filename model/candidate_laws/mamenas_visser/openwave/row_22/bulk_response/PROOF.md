# From the two stations' records to a bulk response

## The material that meets at a seam

Each port carries a first-sector triplet on the six-level zero-charge candidate. The source comparison uses the two established real pair preparations, the normalized vectorizations of the identity and a cyclic three-colour permutation. Both single-port reductions are exactly tracial. On every ordered cell seam the four two-port Kraus operators at zero contrast act on this sector as the identity and three zeros. The delivered sharp comparison has effects $P_\pm=(I\pm S)/2$. With every sign retained in the census, its unselected update is $(\rho+S\rho S)/2$. These statements are compatible with another stock of arbitrary size entangled with the delivered material. Calibrating the shared basis requires no turn at this setting. [Native source, three-port and orientation checks](native.py) · [Candidate](../../../candidate.py)

The mean contrast from independent AA, BB and AB one-port tracial standards is zero. The live AB sign on two correlated material stocks has its own measured distribution. An independent sharp realization prepares two fresh, unrelated self pairs. Each minus has probability $1/3$. When both are minus, either delivered AB sign gives $\sqrt{\operatorname{clip}(-2-2s_{AB},0,2)}=0$. Both delivered outputs are used. The independent admission probability is $1/9$ on every edge, for either source. Failed standards leave the installed material parked. Thus retrying to admission preserves the calendar in accepted appointments and costs nine pilot rounds in expectation per seam appointment. A finite physical clock must include the holding time. There is no assumption of noise-free estimation of three equal sample means in the sharp realization. [Registered follow-up](POSTING_PROTOCOL.md) · [Original-attempt census](posting.py)

## The continuously replenished experiment

A calendar tick chooses a uniform actual cell seam or the fixed source reload, giving 31 equally likely appointments. At a seam the preceding channel interchanges the two resident labels with probability one half. At a reload the two pinned stocks are replaced by a fresh entangled pair independent of earlier reloads. Other material stays. Tracial one-port readings follow for this ensemble. The stationary probabilities below do not depend on a prior first-sector preparation if all subsequent postings are held at the registered setting.

Trace two queried stock lines backwards. They either reach the same source pair, giving its two-stock preparation in either orientation, or different fresh pairs, giving product tracial stocks. Write $w_p$ for the first probability on unordered query pair $p$, $D$ for the two pin addresses, and $T_e$ for the site transposition on seam $e$. Conditioning on the last appointment gives

$$
\left[\sum_e(I-T_e)+2\,\mathbf 1_{p\cap D\ne\varnothing}\right]w_p
=2\mathbf 1_{p=D}.
$$

The interchange graph on unordered pairs is connected. The nonnegative Laplacian quadratic form vanishes only on constants, and grounding nonempty pin rows makes it positive definite. The program solves the 66 integer equations by fraction-free elimination and checks every exact rational residual. A backward single line has live transition matrix $L$: on a nontrivial interchange move it with probability $1/62$ and at a pin kill it with probability $1/31$. A union bound controls any probability read on at most three queried stocks after $t$ appointments by $3\max_i(L^t\mathbf1)_i$. The bound for a signed expectation is twice this quantity. For all three geometries the probability error at 4,096 ticks is below $7.52\times10^{-7}$. A second sampler skips inert events, draws independent actual next calendar outcomes until each line pair is absorbed, and measures the two signs or colour fidelity on these surviving histories. [Exact generator](medium.py) · [Independent event-trajectory sampler](lineage.py)

Let $f=\langle S\rangle$ and $h$ be trace-colour fidelity on the fresh source. A given edge has

$$
 p_-={1-[1/3+(f-1/3)w_e]\over2},\qquad
 F_e=1/9+(h-1/9)w_e.
$$

An oriented face carries at most one sibling pair. Its probability of any pair is $v=\sum_{p\subset face}w_p$. Tracing an independent third stock out of a three-cycle gives the two-site swap divided by three. The independent product gives $1/9$. The real three-cycle read is $(1-v)/9+vf/3$ and its imaginary read vanishes. The rank-one three-triplet volume read is $(1-v)/27+v(1-f)/18$ by the antisymmetric permutation sum. Local three-port permutation and volume analyzers are supplied. The exposed native graph and zero-booking transported frame specify their placement. A known oriented three-cycle eigenmode produces $(-1/2,\sqrt3/2)$ on the two quadratures. Its dephased control returns zero. [Source calibrations](native.py)

On a free edge measure two actual sharp signs separated by one unselected calendar tick. The first comparison changes the future marginal. For any intervening back-propagated observable $O$, the product with the first sign uses the adjoint $(S_eO+OS_e)/2$. A neighboring seam interchange gives the real three-cycle on the union. Disjoint interchanges, the same edge and the source-free reload commute with the read. This gives the unconditional joint mean

$$
 E[st]=1-\tfrac1{62}\sum_{g:\,|g\cap e|=1}
       (1-\operatorname{Re}\langle S_eS_g\rangle).
$$

The second marginal also uses the unselected first measurement. The table forms all four bins from these two true marginals and this joint moment, including both negative outcomes. Much of the temporal dependence comes from keeping and measuring the same two material stocks. Replacing them with an independent equilibrated specimen gives zero covariance. Connected signs at this short interval test this actual persistent-material aperture. [Complete sign formulas](medium.py) · [Count-only reduction](headline.py)

## Locally dressing a stationary source

A second apparatus partitions every cell into the same four disjoint triangular faces. It offers the first two and last two stocks of each triangle in order. Retain both all-negative histories only when looking at two specified, disjoint marked tiles. First refusals and acceptances on each tile are counted. Condition on two successful tiles, not the entire federation; the experiment probes distances 1, 3, 14, 32 and 64 on actual carrier graphs.

Let $K_t=(P^-_{23}P^-_{12})^t$ and $V$ be the normalized alternating tensor on three colours. The permutation representation on three triplets has a symmetric space of dimension 10, an antisymmetric space of dimension 1 and eight standard two-dimensional copies. The two negative lines in each standard copy have absolute inner product $1/2$. Consequently $K_t$ is the identity on $V$, zero on the symmetric space, and on each standard copy its only nonzero singular value is $(1/2)^{2t-1}$ for $t\ge1$. For a tracial triangle the success probability and admitted volume fidelity are

$$
 q_t=[1+8\,2^{-4t+2}]/27,\qquad
 F_t=1/[1+8\,2^{-4t+2}].
$$

With one arbitrary source mark per tile and its two independent tracial hosts, unitary covariance makes the local success effect $q_t I$ on that mark. The volume-success-and-read effect is $I/27$. Hence the two local success probabilities and the two volume read probabilities factor even if the marked partners were initially entangled. The residual bare-mark return is an isotropic channel of coefficient $a_{j,t}$ depending on its fixed port slot. This follows from covariance or by testing all nine input matrix units, including coherences. For an initial trace fidelity $h$ the far bare-pair read after joint acceptance is $1/9+a_{i,t}a_{j,t}(h-1/9)$. [Actual filter, matrix-unit and interrogation calculations](screening.py)

For each ordered native zero-charge turn $R$, the block is real orthogonal with determinant one: the exponent is real antisymmetric. With $W_{jk,i}=\epsilon_{ijk}/\sqrt2$, $(R\otimes\bar R)W=WR$, and $R\otimes(R\otimes\bar R)$ fixes $V$. The antisymmetric part of a fundamental and conjugate host is an adjoint vector of real SO(3), capable of canceling the marked vector. This conjugate role is assigned to one carried register. On this real family the same operator also describes three vector registers. A *changed* complex centre $\omega I$ leaves a fundamental–conjugate pair neutral and rotates a marked fundamental times that pair by $\omega$. On three fundamental registers the measured phase is $\omega^3=1$. Thus the supplied complex-centre analyser actually distinguishes the two interpretations; the native real rotations do not identify an unscreenable fundamental centre charge. A common rotation of the dressed triangle preserves the local record. A single sharp crossing between neighboring tiles does not have that symmetry. For two perfect local volume states $v=V\otimes V$, $\langle v|S_{\rm cross}|v\rangle=1/3$. The two signs have total weights $2/3,1/3$, and the joint both-volume branch weights equal their squares. The both-volume return becomes $5/9$. The adjacent tile control starts from two independently admitted tracial tiles, a different source from the two marked distant tiles. The recorded finite-six-round value uses the actual admitted inputs. [Bridge sites, controls and centre code](screening.py)

## What an area implication would need

For a simply connected finite rectangle trivialize a spanning tree. Choose an order in which adding one plaquette builds the boundary. Fold each necessary conjugating transport into the newly attached plaquette factor $X_k$, so the ordered product of the $X_k$ equals the rectangle holonomy. Suppose the **measured** conditional mean on every previously disclosed history in the appropriate transfer ensemble satisfies $E[X_k\mid\mathcal F_{k-1}]=cI$ with $0<c<1$. By conditioning the last factor, then repeating, its normalized fundamental trace is $c^{rT}$. A reflection-positive stationary transfer with the stated source/vacuum spectral identification then gives a static energy $-r\log c$ per time slab, up to independently measured source self energies. A physical tension additionally requires the spatial and energy calibrations. This is a sufficient premise. The face meter here cycles *material* registers. Its temporal correlations test closure of that meter, not the matrix-valued conditional plaquette law or reflection-positive gauge transfer required by the calculation. Persistent bulk response and finite conditional local screening therefore have positive evidence on their stated sources. The physical string premise still requires an identified gauge/energy instrument. [Earlier stationary clock and energy tests](../static_force_audit/README.md)
