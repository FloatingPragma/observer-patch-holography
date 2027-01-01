# Recovering both polarizations from round-trip clocks

**2a and 2b · [PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · free radiative sector.** The [change of clocks](TIDAL.md) uses tidal accelerations and normal derivatives on a surface. Here is a different way to supply its data. Each laboratory records only elapsed time between sending and receiving its own light. In the linearized model, two rounds with **five directions** at each site suffice. A third round gives a prediction independent of the unknown waves. We give both an all-mode result for an ideal distributed array and a finite-band instrument. The quantum version requires a coherent measurement of combinations of returns.

The [receipt test at 7](RELATIVE.md) has neither these range measurements nor a wave calibration. We specify exactly what the effective model adds. This section uses the reference congruence, not a clock assigned to the repair schedule.

## What a laboratory compares

Use the flat torus of period $2\pi$ and the nonzero transverse traceless modes of the [tidal calculation](TIDAL.md). Set light speed to one. Supply a freely falling reference array with calibrated separations, relative clock offsets and tetrad orientations. Use emitter trajectories $X$ and mirror trajectories $X+Ln$ at constant transverse traceless coordinates, with the indicated optical paths. Here $L$ is the unperturbed arm time and $n$ a unit vector. This selects a particular freely falling preparation. In this gauge their local proper clocks run at coordinate rate one. The origin of a common time label is arbitrary. Relative offsets used to combine records are a physical calibration.

Subtract $2L$ from the elapsed time for a pulse emitted at reading $T-L$. To first order the result is
$$
 d_n(T,X)=\tfrac12\int_0^L n^i n^j
 [h_{ij}(T-L+s,X+sn)+h_{ij}(T+L-s,X+sn)]\,ds .
$$
On each leg the null condition gives half the projected strain along the unperturbed ray. The first variation of the Euclidean path length vanishes at fixed spatial endpoints, so deflections do not contribute at this order. The shift of the reflection time in the second integrand multiplies an already first-order field. A change of coordinates must carry both worldlines and the reflection and emission instructions with it. The observed proper interval is invariant. Holding new coordinate positions fixed after a gauge change could select other worldlines. See [Lee and Zurek](https://arxiv.org/abs/2408.03363) for the proper-time formulation.

## Remove the finite travel time before reconstructing the wave

For spatial wavevector $k$, write $K=|k|>0$ and $q=k\cdot n$. The two legs combine into the same cosine for **both** signs of time frequency. Hence
$$
 \widehat d_n(T,k)=R(K,q,L)\,n^i n^j\widehat h_{ij}(T,k),\quad
 R=\int_0^L e^{iqs}\cos(K(L-s))\,ds.
$$
Complex conjugation pairs opposite spatial wavevectors. For $|q|<K$,
$$
 (K^2-q^2)R=K\sin(KL)+iq[e^{iqL}-\cos(KL)].
$$
The integral supplies the continuous extension to axial directions. With $v=q/K$, the modulus of the right side divided by $K$ is the distance between $(\sin(KL),v\cos(KL))$ and $v(\sin(qL),\cos(qL))$. Their length difference is at least $(1-v^2)\sin^2(KL)/2$, by taking the difference of squares. Thus, including the axial limit,
$$
 |R|\ge \sin^2(KL)/(2K).
$$

Take the two coordinate directions 1 and 2, then the three directions $(3e_i+4e_j)/5$ for $i<j$. Divide the five Fourier reports by their own responses. Trace freedom supplies the third diagonal. Subtract the two diagonal contributions from each mixed result and multiply by $25/24$ to recover that off-diagonal component. Transversality supplies independent consistency checks.

The second set of returns is centred at $T+\Delta$. The time derivative at $T$ is
$$
 \partial_T\widehat h(T,k)=K\frac{\widehat h(T+\Delta,k)-\cos(K\Delta)\widehat h(T,k)}{\sin(K\Delta)} .
$$
These are complete inertial radiative data. The wave equation gives $E=-\partial_T^2h/2$, its rate and the data on any [admissible clock graph](TIDAL.md). With the emitter and mirror labels unchanged, a withheld third reading must satisfy
$$
 \widehat d_n(T+2\Delta,k)=2\cos(K\Delta)\widehat d_n(T+\Delta,k)-\widehat d_n(T,k).
$$
This identity predicts individual returns for repeated deterministic waves. For the quantum field it relates linear observables, with no simultaneous assignment of their outcomes.

## A choice that loses no lattice wave

Take $L=\pi 2^{1/4}/2$ and $\Delta=3L$. For either $b=1$ or $3$, the fourth power of $z=KbL/\pi$ is $b^4 N^2/8$, with $N=K^2$ a positive integer. It cannot be the fourth power of an integer since that would make $\sqrt2$ rational. For the nearest integer $j$, $|z^4-j^4|\ge1/8$ while $(z+j)(z^2+j^2)\le C_b K^3$. Thus $|\sin(KbL)|\ge c_b K^{-3}$ for positive constants independent of $k$. The response inverse grows at most as $K^7$ and the extra derivative inversion costs at most another factor of order $K^4$. Smooth spatial test functions remain smooth under these multipliers. This proves invertibility on the ideal array. It is a poor high-frequency noise bound.

With an imposed band $K\le B$, $B\ge1$, take $L=\pi/(6B)$ and $\Delta=3L$. Both trigonometric factors now stay in their first quarter period. In the integral for $R$ each cosine in the real part is at least $\sqrt3/2$, so $|R|\ge3L/4$. An equally spaced grid with more than $2B$ sites per axis suffices for a strictly band-limited signal. Fourier errors at most $\epsilon$ per arm give component errors at most $4\epsilon/L$ after division, trace and mixing. Indeed in units of $4\epsilon/(3L)$ the third diagonal costs two and each mixed component costs at most $(25+9+32)/24$. The derivative error is at most $8B\epsilon/L$ since $\sin(K\Delta)\ge K/B$. Out-of-band contamination must be bounded separately.

**Failure control.** At $L=\pi$ a wave with $k=(0,0,10)$ has $q=0$ or 8 for the five directions. Every response vanishes. Use the specified light paths even when another path to the same mirror exists. No number of additional times recovers the missed polarization on these arms.

## What a quantum observer can read

Any smooth real linear combination of the two rounds defines a field quadrature $D$. Conversely the inverse above expresses every smooth linear radiative question as such a combination. In particular the test functions of a smooth spacelike graph give rapidly decreasing coefficients by the nonstationary phase estimate in [the tidal proof](TIDAL.md). The polynomial losses do not spoil this property. Work at finite band first or use spatial smearing. No pointlike quantum metric reading is required.

Supply a coherent two-arm meter. Assume it implements opposite linear source couplings to the free field, with integrated interaction-picture generator $\pm D/2$ and no uncontrolled record identifying an arm. These are stronger assumptions than the ability to timestamp separate echoes. For example discretize the linear functional into ordered contributions $D_j$ with a controlled sign, and take the meter through $\prod_j\exp(\pm iD_j/2)$ in the same order. In the free field all commutators are scalars, so the ordering phase is the same for both signs. Their relative unitary is $\exp(iD)$. A Ramsey measurement of the meter's two transverse components on fresh preparations gives the real and imaginary parts of its expectation, with the sign convention fixed by the meter. The finite-mode formula passes to smooth smearing by continuity of Weyl operators in the regular Fock representation. No independent marginal distribution of one return can replace this coherent comparison.

**A control against a random classical wave.** Select one canonically normalized standing oscillator with $[Q,P]=i$. Use the inverse to ask for $D=sQ+tP$. A setting-independent distribution of two real amplitudes and this calibrated linear response would give a characteristic function $\chi(s,t)$ satisfying
$$
 1+\operatorname{Re}\{\chi(2,0)+\chi(0,2)+
 [\chi(2,2)+\chi(2,-2)]/2\}\ge 0.
$$
Indeed this is the average of $|(1+e^{2iQ})(1+e^{2iP})|^2/4$. It uses only four settings. In the one-quantum number preparation,
$$
 \chi(s,t)=(1-\ell^2/2)e^{-\ell^2/4},\qquad \ell^2=s^2+t^2 .
$$
For example write $iD=\alpha a^\dagger-\bar\alpha a$ with $|\alpha|^2=\ell^2/2$. Normal ordering gives the Gaussian factor and only the constant and single lowering and raising terms contribute. The four-setting result is $1-2/e-3/e^2<-0.14$. The vacuum control is positive. Absolute error below $0.046$ in each real expectation still separates the ideal one-quantum value from zero. This is a [phase-space negativity test](https://arxiv.org/abs/2102.06193) applied to a specified gravitational mode. A classical setting-dependent detector could evade the test. No preparation of that mode or implementation of the signed meter is claimed. See also [Carney, Domcke and Rodd on graviton detection](https://arxiv.org/abs/2308.12988).

Run `python3 -IBS echo.py` for independent integration of the two legs for both signs of frequency, the five directions, recovery of two independent complex polarizations, the third-round prediction and the two controls. The apparatus, linearized dynamics and commutator are supplied. Neither a clock from the repair law nor an unrestricted nonlinear change of clock follows.
