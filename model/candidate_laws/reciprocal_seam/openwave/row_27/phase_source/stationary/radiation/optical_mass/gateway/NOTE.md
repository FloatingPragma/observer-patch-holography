# What one colour clock predicts about motion and light

**The local clock records predict all nine displacements and all sixteen pairs of time and direction readings.** At large radii on this chart a marker released without a kick starts inward with nearly inverse-square strength. The source is extended standing radiation and the apparatus sets how the hand couples to the light.

[Design](DESIGN.md) · [Routing](native.py) · [Release](read.py) · [Readings](readings.json) · [Survey](calibrate.py) · [Probabilities](clocks.json) · [Collider prediction](https://github.com/muellerberndt/large-defect-collider/tree/2c6342f6717bbaa5da949ca62cedbbd6eed61146/science/gateway_clock) · [Lean identities](Gateway.lean) · [Tests](test_gateway_readout.py)

## What the hand measures

Use A's [standing preparation](../../standing/NOTE.md) or the corresponding c5 blank on the regular chart of period 1024. Observers pair comparisons by c3 and count continuing records by c6. They use independent copies for the hand, the release and the [plane flash](../beam/NOTE.md). Write $v$ for local excess flux variance, $V=0.964147985\ldots$ for blank visibility, $\kappa=18$, $h=1/3$. All numbers here are calculated ensemble readings. No archived run enters.

A draw with probability $p$ enables one encounter at one face and count. The beam slab has $N$ equally likely slots. Use the largest slab, $N=5\,805\,791$, for **every** release. Changes are slopes per $\epsilon=p/N$ at zero, with the blank subtracted at the same exposure. The release reads the first comparison only. Later draws cannot affect it.

* On one honeycomb sublattice put a colour at each site. On the other alternate a spare colour and a lower in successive columns. The charges sum to $1+1+1-3=0$. Assign one of the three external links through the colour vertices of each face to its local hand by the same translation at every face. Draw a link uniformly. Use the hand on its own link and a spare blue on either other link.
* With field advance parked, permute whole stocks along fixed paths until the other ring sites and the outer neighbour hold identical lowers. The ten exchanges around the face return the stocks with net write $w=4$ for the circulating order and zero for the parked order. Restore the external order by direct exchange if required, retaining both exits. Reverse the preparation. The native test checks every edge, charge write and stock return for both orders and all three colours. The staging routes never query the hand colour.
* In the order basis write $P=\operatorname{diag}(1,-i)(I+i\sigma_x)/\sqrt2$ and $W=\operatorname{diag}(e^{-iwB/\kappa},1)$ at magnetic reading $B$. Use the [two-colour port word](../../../../../../row_26/vacuum_release/retarded/clock_pair/meter/NOTE.md) at conjugated angle $\pi/4$ for the phase of $P$. Apply $P$, the loop, the signed hand exposure, a balanced exchange, then the inverse loop and inverse splitter. Conjugate only the hand exposure by the red sign at the inner endpoint. The complete columns for blue and red are the first columns of
$$
 e^{-i(\pi/2+h)/2}\,P^\dagger W^\dagger
 e^{i(\pi/2\pm h)\sigma_x/2} W P .
$$
The scalar must be common to both colours. Two ordinary exchanges with different exposures would change that relative phase. Adjustable port exposures, idle hand advance and order reset are supplied.

Let $X=V^{w^2}\exp[-w^2v/(2\kappa^2)]$, $C=\cos h$, $S=\sin h$. Each idle comparison advances the blue against red coherence by $e^{ih}$. For a hit on the hand and a pilot of size $u$, summing the two exits and averaging the Gaussian gives
$$
 m=C+iSX\cos(wu/\kappa),\qquad
 J=\tfrac12 w C X\sin(wu/\kappa).
$$
Both colours give the same current. The pilot changes the hand only at second order. For $n$ comparisons without the pilot the hand retains coherence
$$
 e^{inh}\{1+n\epsilon(e^{-ih}m-1)/3\}.
$$
There is at most one hit. On copies stopped after each chosen count, read both quadratures using the four calibrated colour bases. The two stored frequencies are $(1+\operatorname{Re}m)/2$ and $(1+\operatorname{Im}m)/2$ for a single addressed hit. These are ideal probabilities. The test reconstructs the same quadratures by three-colour tomography.

## Why the comparison predicts the other readings

With $\Delta=X(0)-X(v)$ the fractional clock loss $s$, current change $-\chi u$ and excess slowness $\ell$ obey
$$
 s=\frac{SC\Delta}{3h},\qquad
 \chi=\frac{w^2 C\Delta}{2\kappa}=\frac{3hw^2s}{2\kappa S},
 \qquad \ell=\frac{\chi}{2h}.
$$
The scalar identities are checked in Lean. The ratio $s/\ell=4\kappa S/(3w^2)=0.490792045$ motivated the choice of four units and three links. Its proximity to one half is exploratory.

The [independent forecast](https://github.com/muellerberndt/large-defect-collider/blob/2c6342f6717bbaa5da949ca62cedbbd6eed61146/science/gateway_clock/forecast.py) takes 16,447 local pairs of probabilities, their blank and the apparatus settings. It sees neither the source profile nor its work. The above formula supplies the current on the entire slab to the finite beam recurrence. At B convert the blank arrival centroid $T_0$ into local hand units using independent stopped copies. The change is $\delta T_B=\delta T-s_BT_0$. This is a comparison of calibrated means. At $R=64$ and filter width 48 the change falls from 0.036721 paired counts to 0.023599 hand counts. The turn is $-0.000279077$ radians. Per unit draw probability this requires resolving $4.06\times10^{-9}$ counts and $4.81\times10^{-11}$ radians. The hand at mid-chord loses an additional $0.00004372$ per unit exposure relative to B. Both endpoints have equal rates.

Place one red marker among blue hands. Commission equal translation exposure on every bond of the triangular array. Exchange the endpoints through their shared neighbour by conjugating the middle exchange with a full swap. The intermediate returns and the equal charges leave no electric write. The homogeneous sum of $(I-\mathrm{swap})/2$ over bonds, in the product limit at exposure $h$, has one-marker dispersion
$$
 E(k)=h+h\sum_{b=1}^3(1-\cos(k\cdot b)).
$$
The first term comes from the idle hand. The long-wave mobility is $3h/2$, so its product with the gap equals $1/6=c^2$. The apparatus supplies equal exposures for translation, hand and field. Opposite kicks of 0.001 on the radius-six packet give mobility 0.4774632.

The red coherence at $x$ against unhit sites changes by $-\Delta_x S^2/3+i h s_x$ after removing idle phase. Diagonal probabilities are unchanged. For a real packet $\psi$ the initial excess bond current sees only the imaginary part. The free band's velocity commutes with the band, so on the infinite array the first displacement is
$$
 h^2\sum_{x,b} b\,\psi_x\psi_{x+b}(s_{x+b}-s_x).
$$
On the finite torus we also propagate both changes, including dephasing, to **all** output addresses and sum their positions. The maximum numerical differences between the clock forecast and the separate release, delay and bearing replays are below $2.2\times10^{-18}$, $2.6\times10^{-14}$ and $6.4\times10^{-17}$ respectively. These are calculation checks. They give no detector accuracy.

Along the horizontal radius the leading clock coefficient is $s_*=0.00280256$ in $s\sim s_*/r$. Dividing the inward displacement by the blank packet mobility times $h s_*/r^2$ gives 0.9701 to 1.0065 over nine ranges and agreement within 0.11% at 40 to 64. Changing the angular preparation changes the prediction. The long-wave coefficient $c^2s_*=0.000467094$ divided by the finite work 35.92372 gives $0.0000130024$ per unit exposure. This is a response to an extended, crop-dependent source. It cannot be identified with $G$ from this comparison.

## Which inference survives?

A weak effective description of this sector assigns a time factor $1-2\epsilon s$ to the squared clock interval and a spatial factor $1+2\epsilon(\ell-s)$ to squared distances. These reproduce the long-wave slowness and initial acceleration for this material. The choice of clock matters.

* Always address the hand. Its loss triples at fixed optical current. The endpoint change above becomes $-0.002646$. Averaging three separately rotated assignments restores the original loss for any distribution on the three links.
* Send both colours by the blue path and apply their idle phase separately. The pilot is unchanged. The excess hand phase and motion vanish. A uniform phase shift also gives zero motion.
* [Exchange sender and receiver](active/NOTE.md). The one-lap contrast points outward. [Mixed laps](active/mixed/NOTE.md) can reverse that sign. [Independent timing](active/mixed/INDEPENDENT.md) tests both clocks and motion without choosing the lag from the range.

These controls leave open the physical choice of hand, the persistent motion of free masses and the source of an unfitted coupling.

From RER with the Collider alongside it run

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway
python3 -B -W error -m "$p.read" --verify
python3 -B -W error -m "$p.calibrate" --verify
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m pytest -q -o consider_namespace_packages=true "$d"
file="$PWD/$d/Gateway.lean"
(cd Lean && lake env lean -DwarningAsError=true "$file")
~~~
