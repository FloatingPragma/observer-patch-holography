# Can a moving exchange packet and light use one mass shell?

Two momentum calibrations give the same zero-kick limit $6/J$ for the candidate rest energy. At finite kicks the two inferences separate. **Neither calibration gives one exact positive shell on the ideal honeycomb exchange band.** A constant per occupied stock remains invisible to this experiment.

**Scope.** This is a calculation on the fully enrolled, flat, periodic continuation of the hexagonal chart in the [field specification](../../../SPEC.md#electric-seams). The [long-wave speed](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2393) concerns this geometry. The moving packet uses a supplied coherent exchange generator with the field omitted. The light meter uses a separate copy of the same geometry. The joint charge and field calculation below covers one synchronous write. No transfer from these calculations to a freely propagating charged packet in the registered journal is established. The electron rest-energy claim is on HOLD.

## The clocks and readings

Use two primitive translations $a_1,a_2$ between face centres of pitch $\Delta$, separated by $60^\circ$. Call the two owners of cell $(m,n)$ $A_{m,n}$ and $B_{m,n}$. Each A has three B neighbours, in its own cell and the cells translated by $a_1$ and $a_2$. Let $A_{0,0}$ count its continuing comparison records. Other stations compare equal counts under c3. Write $\tau=h$ times that count, $h=1/3$, and set the action unit to one. The long-wave speed is $c=\sqrt{3/2}\,\Delta$ per unit $\tau$, or $\Delta/\sqrt6$ per record. The causal support bound of one ring per step gives a different reading.

* On matched one-tag preparations the endpoints of each bond measure exchange parity. The sum of the odd probabilities times the supplied gain $J$ gives the work reading of $H=J\sum_b(I-S_b)/2$, where $S_b$ exchanges the endpoints. Evolution by $H$ uses the same $\tau$ by construction. A translation interferometer compares a replica shifted by one cell with an unshifted one, keeping a phase reference for two quadratures. These instruments require coherence.
* The position banks on separate preparations report which station receives the tag. Their full distributions give the mean projected displacement. Signed tilts reverse this displacement.
* The light calibration uses an independent coherent face wave of the same translation phase. A listener at $A_{0,0}$ compares three signed quadrature means $s_0,s_1,s_2$ on the seam to $B_{1,0}$. For a single mode the recurrence gives $\cos\theta=(s_0+s_2)/(2s_1)$ when the middle reading is resolved. The c2 bound fixes $0<\theta\le\pi/3$. The [echo comparison](ECHO.md) distinguishes the turn $\theta$ from $h\Omega=\sin\theta$ of the conserved quadratic energy calibration.

## A packet that moves

For translation phases $u,v$ let $\gamma=1+e^{iu}+e^{iv}$. The one-tag matrix has diagonal $3J/2$ and off-diagonal $-J\gamma/2$ and its conjugate. Its low band has work above the zero mode $K=Jx$, $x=(3-|\gamma|)/2$. The dual hexagon boundary matrix has
$$
 \lambda=6-2[\cos u+\cos v+\cos(u-v)]=9-|\gamma|^2=4x(3-x).
$$
These are statements about generators. To check motion along $a_1$, take $(u,v)=(2k,k)$, $0<|k|<2\pi/3$. Then $x=1-\cos k$. Write $\ell=2m+n$ and give A the profile $f_\ell$ and B the profile $f_{\ell-1}$. These stations project to $\ell\Delta/2$ and $(\ell-1)\Delta/2$. Substitution gives exactly
$$
 (Hf)_\ell=J\left(f_\ell-\tfrac12 f_{\ell-1}-\tfrac12 f_{\ell+1}\right).
$$

Take $f_\ell=g_\ell e^{ik\ell}$ with $g$ a normalized sine envelope on $L$ consecutive rows, $g_j=\sqrt{2/(L+1)}\sin(\pi j/(L+1))$ for $j=1,\ldots,L$. The transverse profile is uniform. The overlap with a one-row translation is $r e^{ik}$, where $r=\sum g_j g_{j+1}=\cos(\pi/(L+1))$. The work above the untilted envelope is $rK$. On the unwrapped stripe the centroid speed is $rJ\Delta\sin k/2$, by the position commutator. It stays constant because translation commutes with the generator. The mean squared chord distance of the translation phase from $e^{ik}$ is $2(1-r)$, tending to zero. A finite packet has a phase spread. The shell checks use sharp lines, obtained separately on the periodic strip.

The [replay](band.py) constructs every bond and oriented face of a 144 by 3 periodic array, propagates both sublattices with $L=31$ and checks every centroid through six records against the unwrapped formula within $10^{-11}\Delta$. The finite array can wrap at longer times. It also advances the actual c2 seam and face equations for the light calibration. Results below are calculated probabilities and means, with $J=1$, $\Delta=1$.

| Phase $k$ | Packet work | Drift in six records | Rest inference from photon turn | Rest inference from pitch |
|---:|---:|---:|---:|---:|
| $\pi/6$ | 0.133329 | 0.497592 | 5.748488 | 6.071990 |
| $\pi/3$ | 0.497592 | 0.861855 | 5.000328 | 6.329736 |
| $\pi/2$ | 0.995185 | 0.995185 | 3.837384 | 6.902203 |

At $J=1/2$ the same geometry, pulse, phase and clock give half the work and drift. The two inferred limits double. This dependence on the exchange setting also appears in the [six-address guide](../electron_weighing/free_scale/README.md).

## Two independent ways to assign momentum

The [finite recoil identity](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L34) asks for $(cp)^2=2E_0 K+K^2$ on the same positive shell. Test whether $[(cp)^2-K^2]/(2K)$ stays constant. Neither procedure assumes a shell to compute $K$.

**Photon turn.** Assign the same momentum to equal translation phases of the matter and light modes and set $|cp|=\theta/h$, with $\theta=2\arcsin(h\sqrt{x(3-x)})$. This assignment tests the hypothesis that the finite photon frequency gives $|cp|$. For $f=\theta/2$ and $0<x\le3/2$,
$$
 2xf'=\frac{3-2x}{3-x}\tan f <\sin f < f .
$$
Indeed $\cos^2 f-(1-x/3)^2=x/3$ and $(3-2x)/(3-x)\le1-x/3$. Thus $\theta^2/x$ strictly decreases, whereas the required $(cp)^2/K=2E_0+K$ strictly increases. Even two distinct positive work readings are incompatible for every positive gain and common conversion factor. The argument includes directions off the stripe.

**Geometric pitch.** Set $p=2k/\Delta$ by the translation phase on the direct axis and use the independently determined long-wave speed. With $z=2|k|$,
$$
 \frac{z^2}{x}=\frac{16\arcsin^2\sqrt{x/2}}{x}
 =8+\frac43x+\frac{16}{45}x^2+\cdots .
$$
The series is strictly convex for $0<x<3/2$ since the arcsine series has positive coefficients in each odd degree. The shell requires $z^2/x$ affine in $x$. Three distinct kicks cannot agree. At $J\le\sqrt2$ the inferred rest energy strictly increases from its limiting value. Fitting the first two entries by changing $J$ to 1.55188615 gives 3.85186027 for each, then 3.99386771 for the third. The [tests](test_band.py) also recover a common parameter on planted shell data.

Both calibrations give $(cp)^2=12x+O(x^2)$ and hence $E_0\to6/J$. The centroid velocity has the same low-momentum inertial coefficient $4/(J\Delta^2)$. Agreement of leading curvatures does not determine the energy above vacancy.

## What changes if the reference charges travel?

Take the lower stock at A in cell zero and the three colours at A in cells $a_1,a_2-a_1,-a_2$. Every corresponding B site is vacant. Compare exchanging the lower alone with all four exchanges at once. The [booked swap](../../../electric.py) writes $+3$ and, for each travelling colour, $-1$ on its own oriented seam. The code checks every divergence against the changes in the material readings. For a common translated path, the displacement is linear in the signed writes. In a wave of phase $(u,v)$ the joint radiative occupation relative to the single kick has factor
$$
 \left|1-\tfrac13(e^{iu}+e^{i(v-u)}+e^{-iv})\right|^2 .
$$
The constant and linear terms inside the modulus cancel, so the factor falls as the fourth power near zero wave number. At the three listed tilts it is 0.067522, 0.777778 and 2.222222. The probability of no radiative quanta, summing over all nonzero modes in the periodic array, changes from 0.957968 to 0.954713. The calculation uses the [single-write formula](ECHO.md) with $\kappa=18$ and the squared Fourier amplitudes of the actual curl. Harmonic and longitudinal readings are outside that vacuum test. The cancellation concerns soft radiation. A [joint release with all photon occupations](CLOUD.md) bounds the dispersion of a rigid neutral composite on a separate periodic array.

For a proposed translating dressed mode with $K=A x+B x^2+o(x^2)$, $A>0$, the zero-kick limit is $6/A$. The first correction decides a more sensitive comparison. The photon turn gives $(cp)^2=12x-8x^2/3+O(x^3)$ and the pitch gives $12x+2x^2+O(x^3)$. The shell therefore requires $B=-A(A^2+8/3)/12$ or $B=A(2-A^2)/12$, respectively. A uniform projection of each hop onto the radiative vacuum only rescales the hopping amplitude and leaves $B=0$. A full release can populate other modes and generate a different dispersion. The two-band calculation places no bound on that correction.

```sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.band
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_band.py
```
