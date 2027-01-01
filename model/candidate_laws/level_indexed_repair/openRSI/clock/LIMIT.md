# How far can the exact hold depart from the weak-field prediction?

**[PC-002475](https://openrsi.foundation/openrsi-physics/commons/p/PC-002475/) · 2a and 2b.** For the [quantized shell occupations](NESTED.md) we bound the difference in **any reported event probability** even if later controls depend on earlier readings. The estimate includes the local energies and finite cavity. Under the budgets below the full hold changes any probability from Newtonian order by less than $7\times10^{-15}$ and from first post-Newtonian order by less than $9\times10^{-48}$. These are sufficient bounds on this reduced dynamics. No inference about other theories or the detectability of quantum gravity in general follows.

## The signal and a null

The Newtonian mutual energy of nonintersecting concentric shells is $-G M_A M_B/S_j$ by the shell theorem. Its mixed difference is zero. The first nonzero term in $K$ from [the exact reduction](NESTED.md#the-reduced-theory) is

$$
 K_1=\frac{a^2 b}{2}\left(\frac1{R_0}-\frac1{R_1}\right)
                  \left(\frac1{S_0}-\frac1{S_1}\right).
$$

In fact $1\le K/K_1\le1+6w$ if $w=\max(a/R_0,b/S_0,(a+b)/D)\le0.01$. To see the sign and control the remainder, regard $e$ as a function of the gap mass $m$ and outer radius $S$. Set $x=m/S$, $y=b/S$, $q=\sqrt{1-2x}$, $p=\sqrt{1-2h/D}$ and $L=1-y/q$. Then $e_m=L/p$ and

$$
 e_{mS}=\frac b{S^2}\left[\frac{1-x}{q^3p}+
 \frac SD\frac{L(x/q+y/2)}{p^3}\right].
$$

The bracket is at least one since $1-x\ge q^3$. It is at most $(1+1.5w)/(1-2w)^2\le1+6w$. Integrate over $[m_0,m_1]\times[S_0,S_1]$. Thus even as the boundary recedes, the effect survives. A stationary inner source with identical gap mass in the two alternatives gives a strict null.

As an illustration take $M_A=M_B=10^{-14}$ kg, $R_0=100$ micrometres, $R_1=2R_0$, $S_0=4R_0$, $S_1=8R_0$, $D=16R_0$. With $G=6.67430\times10^{-11}$ and $\hbar=1.054571817\times10^{-34}$ in SI units, the rate is about $1.47\times10^{-39}$ rad/s. The ideal echo correlation $\langle Y_A Z_B\rangle$ is smaller than $7.4\times10^{-38}$ in magnitude after 100 seconds. A $\pi$ phase would require about $2.14\times10^{39}$ seconds. This is ordinary gravitational binding acting on quantum alternatives. It cannot by itself isolate a new ultraviolet effect.

## A bound without a phase subtraction

Consider any finite composition of static two-shell holds, with the same intervening quantum operations in the models being compared. These operations may include ancillas, adaptive choices and measurements. Allow either radial ordering at each fixed branch. Require no crossing during a hold. Suppose that

* each proper mass is at most $M=10^{-12}$ kg,
* every occupied radius is at least $r_*=10^{-5}$ m, with the wall outside,
* the sum of wall hold durations along every branch of the protocol is at most $10^{12}$ s, counting parallel uses separately.

All probes of the model difference must go through the hold channels. A model-dependent control or separate gravitational instrument would require its own bound. We compare unconditional output distributions, including all failures of any postselection. The bound need not apply to probabilities renormalized on a rare success.

Scale lengths of mass by $G M/c^2$. For the inner and outer masses write $u,v\le1$ in this unit, and $x=r_*/R,\ y=r_*/S,\ d=r_*/D\le1$. Put $\delta=G M/(c^2r_*)$. The exact dimensionless wall Hamiltonian entry $E/(M c^2)$ is

$$
 m=u-\delta u^2 x/2,\qquad
 h=m+v\sqrt{1-2\delta m y}-\delta v^2 y/2,\qquad
 B=\frac{2h}{1+\sqrt{1-2\delta d h}}.
$$

Taylor orders zero, one and two are rest, Newtonian and first post-Newtonian contributions for the static model. Explicitly, if $h_0=u+v$, $h_1=-u^2x/2-uvy-v^2y/2$, $h_2=vu^2(xy-y^2)/2$, then

$$
 B_0=h_0,\quad B_1=h_1+d h_0^2/2,\quad
 B_2=h_2+d h_0h_1+d^2 h_0^3/2 .
$$

In the nested geometry the only term mixing the two radii is $vu^2xy/2$. The finite-wall terms at these orders do not change $K_1$.

For complex $|\delta|\le1/16$, $|m|\le33/32$ and $|h|<2.14$. The square roots are analytic on their principal branches because both arguments lie in the open right half-plane. Hence $|B|<5$. Cauchy's coefficient bound makes the entire remainder after order $k$ at most

$$
 b_k=5(16\delta)^{k+1}/(1-16\delta)
$$

at the physical positive $\delta$. With $G\le6.68\times10^{-11}$, $2.99\times10^8\le c\le3\times10^8$ and $\hbar\ge1.05\times10^{-34}$ in SI units, $\delta<8\times10^{-35}$.

For a hold of duration $T$ the norm difference of unitaries is at most $TM c^2 b_k/\hbar$ by integration of the evolution equation. This bounds half the output trace distance including a reference system by expanding the difference on both sides of the input. Trace distance contracts under subsequent instruments with outcomes retained. For classical feedback at a node, first charge this hold's cost and then bound the remaining conditional cost by the maximum over continuations. Induction gives $10^{12}M c^2 b_k/\hbar$ for any event. A coherent control inside a single hold uses the largest branch norm bound, with the full common clock duration charged. Substitution for $k=1,2$ gives the announced bounds. A probability resolution of $10^{-10}$ even on the final aggregate record cannot separate the models in this class.

[Replay](nested.py) uses rational upper estimates and 190-digit arithmetic for the cancellation in the illustration. [Qian's comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/3113) treats a running Newton constant. Here the difference being bounded comes from the full spherical constraint and the chosen clock boundary. The bound does not cover additional terms from a different quantization or a change of the matter supports.
