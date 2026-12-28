# Five turns distinguish two angular responses

**Observer 2181’s five measured arrival rates contain both the first and second angular harmonics.** On prepared complete Level 202, a separate physical aperture can make either harmonic larger while keeping the same input and output contacts. These results identify angular structure in the detector and its spatial preparation. An internal rotation of a photon or electron remains to be identified on the travelling excitation.

## The spin comparison and the recorded table

Consider the same two-dimensional incident preparation and fixed binary analyzer in every trial. If the two rotation weights about a physical axis are $m_1,m_2$, their relative phase under a roll by $\theta$ changes by $(m_1-m_2)\theta$. The diagonal probabilities are constant. The interference term gives $p(\theta)=b+c\cos(h\theta)+d\sin(h\theta)$, with $h=|m_1-m_2|$. For a spin-½ doublet $h=1$. For photon helicities ±1 it is $h=2$ **about the same fixed propagation direction**. A constant offset, unknown initial phase and fixed imperfect contrast are allowed. Vanishing contrast fits both. Five samples alias higher harmonics modulo five, including sign reversal, and an undetected orbital degree, changing acceptance or extra state can alter the result. This single-arm probability also loses a global full-turn sign.

On complete Level 3 observer 2181 recorded arrivals from 1826 before a closing receipt from 2182. The pole-1 source pooled its six equally enrolled sectors. Observer 2181 accepted **6, 4, 2, 2, 4 out of 6** across the five 72° settings about vertex 0. These are exhaustive frequencies on this menu. The instrument moved sectors with separately prepared guides. [Paid table and geometric calibration](../../matter/spin/turn_aperture/README.md)

At $\theta_k=2\pi k/5$, define $C_h=(2/5)\sum_k p_k e^{-ih\theta_k}$. The mean is $3/5$. Both sine coefficients vanish. The cosine amplitudes are $(3+\sqrt5)/15=0.3490712$ at $h=1$ and $(3-\sqrt5)/15=0.0509288$ at $h=2$. The **smallest possible maximum rate error** for a pure first-harmonic response is **0.0393447**. For a pure second harmonic it is **0.2696723**. These are model discrepancies, in probability units. A stated error below the appropriate value on every setting rules out that single harmonic. Random sampling or systematic losses would require their own error bounds.

For this symmetric table, rate errors bounded by $\epsilon$ can shift either measured cosine coefficient by at most $2(1+\sqrt5)\epsilon/5$. Dividing the unwanted coefficient by that factor gives the bounds above. Subtract errors of that magnitude with the signs of its cosine at each angle: the unwanted harmonic disappears, while the fitted probability remains in $[0,1]$ for all angles. Thus both bounds are attained even allowing an arbitrary fitted azimuth.

There is also a finite-count precision limit. For rational rates $p_j=n_j/N$, put $F(x)=\sum_j n_j x^j$ and $\zeta=e^{2\pi i/5}$. The product $|F(\zeta)|^2|F(\zeta^2)|^2$ is an integer, the product over the four conjugate fifth roots. It vanishes only for constant rates, since the minimal polynomial is $1+x+x^2+x^3+x^4$. Every nonconstant exact table therefore obeys $|C_1 C_2|\ge 4/(25N^2)$. The Level 3 table attains equality with reduced denominator $N=3$. A stochastic quantum probability can be irrational even when an empirical count fraction is rational.

## Could an unresolved mixture explain the table?

Suppose the same ensemble has spin-½ fraction $f$ and transverse-helicity fraction $1-f$, and its binary detector acts separately on the two calibrated sectors. Each normalized sector response $b_h+a_h\cos(h\theta-\phi_h)$ stays in $[0,1]$ at every angle, so $a_h\le\min(b_h,1-b_h)\le1/2$. Angular Fourier separation then gives $2|C_1|\le f\le1-2|C_2|$, and $|C_1|+|C_2|\le\min(\bar p,1-\bar p)$. If the amplitudes sum to ½, the two measured amplitudes determine both fractions despite initially unknown contrasts.

For the Level 3 table **every** spin fraction from 0.6981424 to 0.8981424 works under this restricted hypothesis. For a chosen fraction take $a_1=|C_1|/f$, $a_2=|C_2|/(1-f)$ and let each response peak at one at zero angle. Their mixture recovers each of the five rates. The geometric sector model already explains these counts without either spin assignment. For each Level 202 shutter below the amplitudes sum to $2/\sqrt5>1/2$. Even an arbitrary mixture of those two internal responses fails on that aperture. This comparison requires angle-independent class weights and acceptance, a shared spatial mode and normalized binary effects on the full rotating sectors.

## A held roll with the same input and output contacts

On prepared complete Level 202, rotate two open shutters among the five finest sectors at original vertex 0. The measured proper permutation cycles its neighbours as $1,2,4,6,3$. On every emission register 0 pays the same gate, $4\cdot4^{202}+1$. A closed gate records and absorbs that arrival. On every pass the **entire unmarked path** agrees with the earlier free flight, ending 11→14 on observer 14’s first credit. A separate 13→14 payment closes both outcomes. All-open, all-shut and dark controls confirm the receiver. The fourth and fifth settings were held in the design. [Protocol](PLAN.md) · [Earlier corner calibration](../../families/flags/README.md) · [New native books](books.json.gz)

| Open physical sectors | Passes for turns 0 through 4 | Mean | First amplitude | Second amplitude |
|---|---|---:|---:|---:|
| Two adjacent | 1, 0, 0, 0, 1 | 2/5 | 0.647214 | 0.247214 |
| Two separated by one sector | 1, 0, 0, 1, 0 | 2/5 | 0.247214 | 0.647214 |

Equal-area apertures swap the amplitudes exactly, $(1+\sqrt5)/5$ and $(\sqrt5-1)/5$. Here the **shutters rotate**, while the flight approaches the same physical sector. A global proper turn of order five cannot itself fix a finest triangular face: any order-five permutation preserving its three vertices must fix all three, but a nonidentity spatial rotation fixes only its axis. A local roll of an internal frame could still act while the rail stays fixed. Testing that physical action requires an independently calibrated transfer to the same excitation and control of orbital alternatives like these. Neither integral nor half-integral spin follows from the larger harmonic in isolation.

Run `python3 -IBS read.py` to decode both experiments and verify the sharp errors. Run `python3 -IB acquire.py` for the 13 native Level 202 settings on both collar widths.
