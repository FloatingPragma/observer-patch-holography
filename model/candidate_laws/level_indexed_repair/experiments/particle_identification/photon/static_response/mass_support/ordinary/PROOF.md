# What the ordinary response determines

## A contact law from directed observer counts

Consider any finite reciprocal component with a path to a collector. Keep all working neighbours and put zero on each collecting door. Let $A=3I-B$, where $B$ counts working adjacencies with multiplicity. This is the working graph Laplacian plus the measured number of collecting doors on the diagonal. Its quadratic form is the sum of squared differences over working edges plus squared values at collecting doors. It is positive definite. Its inverse $G$ is nonnegative by the minimum principle, strictly positive within a connected component.

Between two clearances buy $K$ extra units at source $s$. Write $N_v$ for the total issues at $v$, so $N_v-K[ v=s ]$ is its number of receipts. Let $c_{ui}$ count payments at door $i$ of $u$. Over the entire run of consecutive doors, $r_{ui}=3c_{ui}-N_u$ is either all zero, or a permutation of $\pm(2,-1,-1)$. Consequently

$$
(AN)_v = 3K[ v=s ] + \sum_{u,i:\,t(u,i)=v}r_{ui}.
$$

The sum has magnitude at most twice the working degree. It does **not** accrue afresh with each grant. This also explains the steady response without a thermodynamic limit. The finite list of ready doors must repeat under cleared single additions. Between repetitions every working door count at a station is equal, so the exact mean $N/(3K)$ over that finite period is $G e_s$. The same mean is approached from any starting hands by the bounded remainder formula. The records require no assumption of independent grants.

**Direct check.** In the [Level 5 archive](flights.json.gz) observer 1 has $N=264557$, with neighbouring issues summing to $793671$. Observer 272, with one collecting door, has $N=14803$, neighbour sum $44409$. Both residuals vanish. Omitting collection from the diagonal would report an extra coefficient $(\sum N_{\rm nbr}-dN)/N$ of zero at 1 and **one** at 272, where $d$ is the working degree. The finite door-error allowances are $6/264557$ and $4/14803$. The [reader](read.py) checks the bound at all 40,800 working registers.

## A zero added term and exponential decline can coexist

Suppose a single nonnegative spectral measure, including any common gain, explains this mean by

$$
F=\int_0^\infty (A+tI)^{-1}e_s\,d\rho(t).
$$

At any working $v\ne s$ in the component, $(AF)_v=-\int t[(A+tI)^{-1}]_{vs}\,d\rho(t)$. Every resolvent entry here is strictly positive by the same minimum principle. Since $AGe_s=e_s$, all coupled weight is at $t=0$, with total one in this normalization. This extends the [ring test](../README.md) to the ordinary contacts. The unmodified paid response obeys $A$, **including** its collecting doors. A common positive resolvent model and that operator are essential. This result alone does not select a time evolution, a spatial metric, an electromagnetic polarization or a particle rest mass.

On the complete Level 202 placement used here, [the block comparison](../../../../duration/CAPACITY.md) gives $0\le w\le1510$ and $Aw\ge\mathbf1$ on every worker. The two lanes use the same bound. Thus $G\mathbf1\le w$ and the spectrum of $A$ lies in $[a,b]=[1/1510,6]$. For working distance $r\ge1$ set

$$
p_r(x)=\frac{T_r((a+b-2x)/(b-a))}{T_r((a+b)/(b-a))},\qquad
q=\frac{\sqrt{9060}-1}{\sqrt{9060}+1}.
$$

The Chebyshev identities $T_r(\cos\theta)=\cos(r\theta)$ and $T_r((z+z^{-1})/2)=(z^r+z^{-r})/2$ give $p_r(0)=1$ and $\max_{[a,b]}|p_r|\le2q^r$. The polynomial $(1-p_r(x))/x$ has degree $r-1$, so its matrix entry between $u,v$ at distance $r$ vanishes. Apply Cauchy–Schwarz between $G^{1/2}e_u$ and $G^{1/2}e_v$ with $p_r(A)$ between them to obtain

$$
0\le\frac{G_{uv}}{\sqrt{G_{uu}G_{vv}}}
 \le 2q^r < 2\exp(-2r/\sqrt{9060}).
$$

The envelope length is below 47.6 **working contacts**. This is an upper bound on a normalized response, independent of a fit to home distances. The operator already has a positive spectral gap from collection at zero added term. Neither a short fitted decay length nor a rare long flight resolves a physical mass.

## From mean response to distinct launches

For a receiver $v$ let $D$ contain its working ball of radius 192 on Level 202. On Level 5 use the complete component. Let $A_D$ keep the full diagonal and delete exterior neighbours. With $S=10^{12}$ the [checker](bounds.py) uses a sparse solve to propose nonnegative integer weights and tests

$$
 A_D p_-\le S e_v\le A_D p_+.
$$

For each payer in $D$ let $z_i$ be the weight at door $i$'s recipient, zero beyond $D$ or at a collector. The exact payment remainder gives the error budget
$E(p)=\sum_{u\in D}\max_i|3z_i-\sum_j z_j|$.
Write $R(p)$ for the sum of inside weights over edges cut to **outside workers**. The [excursion proof](../../../../duration/README.md) bounds a receiver's payments per single grant by three times its distance to collection. Every Level 202 worker here has such a path within [31 contacts](../../../../duration/intervals.py), since the seven protected homes miss residue 139. Thus each exterior door can pay at most $31K$ times. Dotting the exact count equation on $D$ with each weight and using symmetry gives

$$
3Kp_-(s)-E(p_-)\ \le S N_v \le\
3K[p_+(s)+31R(p_+)]+E(p_+).
$$

There is no exterior term on the complete Level 5 component. At 2688 the lower expression is $3K\cdot624674576-88594763375425$. For $K=300000$ the ceiling after dividing by $S$ is 474. The nearest collector is nine steps away, so at most 27 can come from one grant and at least 18 distinct grants reach the receiver. The bounds hold on **every** consecutive block since the initial doors were free. A block of $\lfloor(E+(m-1)S)/(3p_-(s))\rfloor+1$ grants forces at least $m$ receipts. The window for one need not be optimal.

Run the independent barrier and distance checks with `python3 -IB ../../../../duration/capacity.py` and `python3 -IB ../../../../duration/intervals.py`. [Counts, integer bounds and receiver clocks](README.md)

## Which stock readings can survive?

Choose the closest working register $u$ with one collecting door, breaking ties by address. On Level 5 this is 4385 at distance 17. On Level 202 it is $4\cdot4^{202}+211$ at distance 21. Its working neighbours are $u+9$ and $u+185$ on the latter chart. The same [integer comparison](bounds.json) gives 39,070–39,139 issues on Level 5 (39,105 observed), and 40,373–41,776 on Level 202. On both charts every 287-grant window contains at least three issues there.

Fix any [additive stock and ready-door reading](../../../../charge/CLASSIFICATION.md) in an abelian group, with collecting stock grounded and $q(0)=c\ne0$. If $u$ and both working neighbours carried $c$, the three-door identity would give $3c=c+c+0$, impossible. Thus at least one of the two working exits visits a station differing from $c$ at its payer or recipient. Each such exit occurs at least $\lfloor40373/3\rfloor=13457$ times on Level 202. It cannot repeat in one flight, since the intervening turn would have paid the collector and ended that flight. This proves the stated lower bound on distinct departures from the source charge. The test leaves open charges carried jointly by the travelling surplus and changes to its surroundings, other instruments, and selection of a subset of flights.
