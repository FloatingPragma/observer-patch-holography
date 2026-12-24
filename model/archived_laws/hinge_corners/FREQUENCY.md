# Why the corner difference oscillates

[Hinge Corners](README.md) · [Plan](PLAN.md) · [Frequency receipts](gap.json) · [Independent checks](test_corners.py)

**1, 2a and 2b · OPH-09 and OPH-11.** This calculation concerns the free packets after Hinge Corners settlement. The final law remains open. The measured fields are the sum and the two independent differences of the three raw means at each home, reconstructed from external reports. All temporal statements count ordered arrivals.

## Eliminate the individual lanes

On vectors of corner triples write $L$ for the sum coming from the three other homes, including their signs and the permutation across each side. Let $K$ take the previous corner minus the next at the same home. Put $S=L+K$. Both summands are skew symmetric. Each side sends slot $i$ to $k+j+1-i$ modulo three when side $k$ meets side $j$. This reflection reverses cyclic order, so $LK=-KL$. Also $K^2=\mathbf1\mathbf1^T-3I$ in each home.

Write $W$ for the signed permutation of all lanes. Opposite signs on a connection give $W^2=-I$. Let $E$ replicate each corner mean on its five lanes, so $E^TWE=S$. With $x_t$ the incoming lanes and $z_t=E^Tx_t/5$, the raw rule reads

$$
x_{t+1}=W(10Ez_t-5x_t).
$$

Substitute the preceding update for $x_t$ in the second term and take the mean. Since $x_0=Ez_0$,

$$
z_1=S z_0,\qquad z_{t+1}=2S z_t+25 z_{t-1}.
$$

Apply this twice, eliminating the intermediate values. The result is

$$
z_{t+2}+625z_{t-2}=(50I+4L^2+4K^2)z_t .
$$

Three out-and-back paths in $L^2$ contribute $-3I$. The rest are the six paths used in the [panel test](README.md). Thus the central block is $26I+4\mathbf1\mathbf1^T$. On the equal-slot control $K$ commutes with the external sum. The missing mixed term is then $8LK$ on the right. It vanishes on the sum.

## The exact frequency bound and attainment

On the contrast space of zero sum at every home, $-S^2=-L^2+3I$. Let $\ell$ be an eigenvalue of $-L^2$. Skew symmetry and the three external contacts imply $0\le\ell\le9$. Normalize by $m_t=z_t/5^t$. On the corresponding eigenspace the two-step cosine is $1-2(\ell+3)/25$. In the principal range $0\le\theta\le\pi/2$ this gives

$$
25\sin^2\theta=\ell+3\ge 3 .
$$

Equality requires exactly $Lw=0$, since $\langle w,-L^2w\rangle=\|Lw\|^2$. This gives a detector independent of the later amplitudes. Take any triple of weights at each home that sums to zero there and solves that linear system. The first signs and the contact correspondence specify the system. The [reader](edge.py) eliminates the third weight by zero sum and needs only two equations per home because $L$ preserves that space. Each nonzero pivot removes one variable. Each free variable gives one independent vector by back substitution, checked in all three equations. An independent Level 1 rank calculation retains all three coordinates and appends the zero-sum equations.

There is no equality direction on Level 0. The calculation gives twenty on each of Levels 1 through 3. The [observed nonzero projections](gap.json) establish attainment on the stated releases. Kernel dimension alone would not ensure excitation. For example, an already settled opening launches equal corner counts and has no contrast at any time.

## A standing profile

Let $P$ project orthogonally on that kernel within the contrast space. Both $L$ and $K$ preserve it and its orthogonal complement by anticommutation and skew symmetry. Put $v=Pz_0$ and $\theta_0=\arcsin(\sqrt3/5)$. For every nonnegative integer $j$ the recurrence gives

$$
P m_{2j}=\cos(2j\theta_0)v,\qquad
P m_{2j+1}=\frac{\sin((2j+1)\theta_0)}{\sqrt3}Kv .
$$

The first two readings follow from $z_1=S z_0$. The one-step recurrence and $K^2v=-3v$ prove the rest. On every home separately $\|(Kv)_h\|^2=3\|v_h\|^2$. Whenever the signal is present the fraction of total squared projected amplitude at each home therefore stays fixed. The claim concerns exactly the edge sector and the equal-input launch. Superpositions involving higher frequencies need a separate propagation test. The projection uses a shared contact convention and a network of reports. It does not give a single home a local oscillator by itself.

## One spatial operation and two frequency tests

On a simply connected regular patch, carry the labels of three corners across contacts by identifying shared endpoints. The transport around a sixfold corner fixes that corner and is an even permutation, hence identity. These loops generate the contractible paths inside the patch. In that frame $L$ acts as the ordinary Hinge signed sum on each coordinate. A loop around a fivefold corner fixes one corner and transposes the other two. Thus one may not extend this scalar description globally.

On an extended regular chart use the [Hinge spatial calculation](../hinge/packet_clock/FIELD.md) for the lower spatial branch $p^2=3-\sqrt{6-s}$, where $s$ is the six-neighbour translation symbol. In that chart the sum and differences obey, respectively,

$$
25\sin^2\theta=p^2,\qquad 25\sin^2\theta=p^2+3 .
$$

Both use the same second difference. For squared **principal phase** the ratio of the two slopes at $p^2=0$, difference over sum, is instead

$$
\frac{\theta_0}{\sin\theta_0\cos\theta_0}\simeq 1.089 .
$$

Differentiate the two relations to obtain this ratio. It exceeds one because $\sin(2\theta_0)<2\theta_0$. A common linear rescaling of the clock or ruler leaves it unchanged. These are statements about the extended chart. The global measurement on finite spheres above requires no continuation of a spatial wave vector. The choice of second difference establishes no physical energy calibration.

## Changing the source

On a fixed sphere take any two settlements with the same corner votes. The ratio of their signs is undirected and multiplies to one on every face of the contact graph. A product along a path from one home is independent of path since facial cycles generate the cycles on the sphere. Thus there are home signs $D_h$ with $L'=DLD$ and $D^2=I$. They commute with the local $K$. The full signed transport is likewise conjugate by repeating each sign over the lanes at its home. The whole response to a specified aligned input transforms by these same signs, at every arrival. In particular the measured kernel dimensions above hold for all openings at their respective levels.

Changing the opening can change the launched contrast. It cannot change the free transfer after this frame alignment. Thus a change of the propagation operator with source strength cannot arise from the opening alone at fixed votes, wiring and memory rule. This leaves changes of excitation, detector response and possible effective interpretations distinct. No independent gravity or proper time follows.
