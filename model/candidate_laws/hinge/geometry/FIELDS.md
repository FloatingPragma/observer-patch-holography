# Packet predictions and two conditional fields

[Geometry](README.md) · [Local reader](packets.py) · [Exact predictions](readings.py) · [Shared curved construction](curved/README.md)

**2a · One home.** On the issued 321 opening, home 0 has recorded its deposit and completed three ordinary incoming triplets by page 131. Its normalized means are $3,-2/3,13/3,62/27$. It can then predict $65/27,1354/243,-899/243,3242/2187,-10399/2187$ at the next five completions. All 200 such forecasts agree exactly on the two signed openings. Reading through triplet 4 also predicts all three individual arrivals at 5–8, giving 480 exact comparisons. These are overlapping retrospective checks on deterministic records.

## Local forecast and retained information

In [the issued opening](../issued/opening.py), six local end markers separate the decisions from the packet digits. Count each neighbor’s first assignment and any later sign change to obtain the local deposit $q_h$. Sum the six base-12 digits with their common sign and divide by $3^t$ for receipt $t$. Skip the prescribed forwarded copies after the fourth triplet. A home’s tick is the last incoming digit completing that triplet. The means $m_t$ average the three normalized arrivals. Take $m_0=q$.

Write $A$ for the signed incoming transport, $x_j(t)$ for a lane at home $h$ and $s_j$ for its incoming sign. The [packet identity](../WAVE_READOUT.md) gives $m_1=Aq/3$ and $m_{t+1}=m_{t-1}+2A m_t/3$. The [reader](continuum.py) checks $A^T=-A$ and $(A^2+I)(A^2+6I)=0$ for both signed transports. Hence for $r=1,6$ on the band $-A^2=rI$, the mean sequence obeys

$$
m_{t+2}+m_{t-2}=c_r m_t,\qquad c_r=2-4r/9.
$$

The first four means in a band are $a_r,b_r,c_ra_r/2,(1+c_r)b_r$. At one home, separate the two bands by $a_1=(9m_2+3m_0)/10$, $b_1=(9m_3-3m_1)/20$ and subtract from $m_0,m_1$ for band six. The first packet on lane $j$ gives $s_jm_j(0)$. The opposite signs on the two directions of a link imply

$$
2s_jm_j(t)=x_j(t+1)-2m_h(t-1)+x_j(t-1).
$$

This recovers the remaining three initial neighbor means times their incoming sign from the first four triplets. Apply the same recurrence to them, then use the identity to predict each incoming word.

**1 · What persists.** From four consecutive even means $u,v,w,x$ at one home, isolate successive values in band $r$ by

$$
a=\frac{u+w-c_s v}{c_r-c_s},\quad
b=\frac{v+x-c_s w}{c_r-c_s},\quad
I_r=\frac{a^2+b^2-c_rab}{1-c_r^2/4},\qquad s\ne r .
$$

[Persistence.lean](lean/Persistence.lean) proves the separation and the invariance of $I_r$ under $(a,b)\mapsto(b,c_rb-a)$. The initial cosine condition gives $I_r=(P_r q)_h^2$, with $P_1=(6I+A^2)/5$ and $P_6=I-P_1$. Since $5P_r$ is integral and squaring preserves parity, $25(I_1+I_6)-3$ has the parity of the number of repairs incident at $h$. The even receipts through tick 8 recover this parity for all forty local histories. On any region the sum modulo two is the parity of repairs across its boundary, since each internal repair has two ends. The algebra continues for the same free transport, without assumptions about later interventions or a conserved electric charge.

**Balance control.** Successive differences of the incoming lanes at one home and the next outgoing differences are related by the local orthogonal reflection and signs. Fit fixed additive weights on the six squared differences. In all forty books the first five balances from arrivals 1–7 have rank five by reduction modulo 1009 and a common null vector. The next balance checks at 8. Identifying partner copies gives rank 59 on sixty directed weights using three balance intervals including launch. Thus the common scale is free within this quadratic class. The total squared change at each ordinal is 1,512 on both runs. Other temporal filters also commute with the reflection. This does not identify a gravitational stress.

## One static field for all twenty homes

**2a · Supplied geometry.** [continuum.py](continuum.py) uses a static round three-sphere with $ds^2=-dt^2+R^2d\Omega_3^2$. Set one triplet per time unit and synchronize the series by ordinal. Let $d_i$ be unit dodecahedral directions and $X_i=(1,d_i)/\sqrt2$. At graph distances zero through five the Gram entries of $d$ are $1,\sqrt5/3,1/3,-1/3,-\sqrt5/3,-1$. The checker proves $D^2=(20/3)D$ over the rational basis $1,\sqrt5$ for this Gram matrix. Its trace 20 then gives rank three and positivity.

Let $\theta_r=\arcsin(\sqrt r/3)$, $\omega_r=\theta_r+2\pi k$, $l_1=4$, $l_6=5$. Choose

$$
R^2=\frac{11}{\omega_6^2-\omega_1^2},\quad
\mu^2=\omega_1^2-24/R^2 .
$$

For $k=1,2$ both constants are positive and $\omega_r^2=\mu^2+l_r(l_r+2)/R^2$. The [sphere harmonic convention](https://arxiv.org/abs/1709.08020) gives zonal harmonics $U_l(X\cdot X_i)$ via the second-kind Chebyshev equation $(1-z^2)U_l''-3zU_l'+l(l+2)U_l=0$. The two evaluation matrices on the twenty $X_i$ are invertible. A nonzero determinant modulo 1009 at a root of $x^2-5$ proves this exactly, since all denominators are invertible there.

For each band interpolate the local $a_r$ and $b_r/\sin\theta_r$ by those harmonics, obtaining functions $A_r(X)$ and $B_r(X)$. The two components

$$
\Phi_e=\sum_r A_r(X)\cos(\omega_rt),\qquad
\Phi_o=\sum_r B_r(X)\sin(\omega_rt)
$$

solve $(\partial_t^2-\Delta_{S_R^3}+\mu^2)\Phi=0$. Read the first on even and the second on odd ordinals. The first four arrivals fix both components at each detector because $c_1\ne c_6$ and the two even cosine rows are independent. The code fits only those arrivals, predicts all 160 later means and checks the parity detector. Both models reproduce them within $10^{-9}$ packet units. Changing $k$ changes $(R,\mu)$ from approximately $(1.1355,5.0250)$ to $(0.8224,11.4491)$ without changing any integer-time prediction. Independent distances or calibrated intermediate phases could separate them.

A free quantum field on this supplied static background can have these one-point means via coherent displacement in finitely many modes. The same means allow a classical wave. The detector switching, synchronization, mass, covariance and commutator are not inferred from these records. The parity proof belongs to the discrete release, with no proof here of a protected continuum particle. The [curved joint chart](curved/README.md) is another construction, with a different time convention.

## A local tidal comparison

**2a and 2b · Supplied source.** One smooth interpolation of a home’s mean samples is

$$
f(u)=\frac12\sum_{r=1,6}\sum_{\omega\in\{\theta_r,\pi-\theta_r\}}
\left(a_r\cos(\omega u)+\frac{b_r}{\sin\theta_r}\sin(\omega u)\right).
$$

For a massless scalar $\phi=f(u)$ take the parallel wave metric

$$
ds^2=-2du\,dv+dx^2+dy^2+
\left[-4\pi G(f')^2(x^2+y^2)+b(u)(x^2-y^2)\right]du^2 .
$$

[tides.py](tides.py) checks the wave equation, Einstein equation and unit timelike central geodesic $x=y=0,v=u/2$. The transverse tidal entries are $4\pi G(f')^2\mp b(u)$. Every smooth $b$ gives the same central readings. Changing $f$ by a multiple of $\sin(2\pi u)$ also preserves the samples while changing the slopes. A flat test field fits if backreaction is omitted.

For any smooth interpolation, suppose the means measure $\phi_i=g m_i$ on a calibrated geodesic, with the specified minimal scalar coupling and no other sources. Then $\operatorname{Ric}(U,U)=8\pi G(d\phi/d\tau)^2$. Integral Cauchy–Schwarz gives

$$
\int_{\tau_3}^{\tau_8}\operatorname{Ric}(U,U)\,d\tau
\ge 8\pi Gg^2\sum_{i=3}^7\frac{(m_{i+1}-m_i)^2}{\tau_{i+1}-\tau_i}.
$$

[Focus.lean](lean/Focus.lean) proves the finite inequality on one interval subdivided into positive durations, assuming squared-rate coupling. The continuous version uses the integral argument. For home 0 on 321 the sum equals $773629789/4782969$ if each triplet is one time unit, or $9578184847/2238429492$ if each local write is one. These are alternatives. The measured test would integrate minus the sum of relative accelerations per separation of free probes along three orthogonal directions. No such probes were issued. See also the [three-range test](../RANGES.md).

A conditional extension takes the three incoming channels in the orthonormal directions $(1,1,1)/\sqrt3$, $(1,-1,0)/\sqrt2$, $(1,1,-2)/\sqrt6$ with smooth profiles $f,p,q$. For the last two use $F=du\wedge(p' dx+q' dy)$. This form is closed and divergence free because the determinant is constant and raising $u$ gives a $v$ index. The stress adds $T_{uu}=(p')^2+(q')^2$. Replacing $(f')^2$ in the metric by the sum of all three squared rates gives the same conditional field equation. With equal gains, for home 0 on 321 the sum of squared lane changes from ticks 4 to 8 is $848757932/1594323$. This construction prescribes the electromagnetic dictionary. The [OPH sky-current premises](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1597-L1625) still require their own measurements.
