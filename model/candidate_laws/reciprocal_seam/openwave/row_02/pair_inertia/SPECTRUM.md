# Where does the two-charge bound mode dissolve?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../coupled/ELECTRIC_READERS.md)

On the closed 18-port exchange circuit, the adjacent two-tag preparation at translation phase $\pi$ has frequency one exchange unit. Bernhard's independently moving stocks have frequency two at that phase. One step away, at $8\pi/9$, the lowest pair has frequency 0.96984631. A joint position reading finds adjacent tags with probability 0.96984631 and mean short separation 1.03109 ports. At zero momentum the lowest pair spreads uniformly over all unordered positions and its separation energy vanishes. The change with phase can be read on matched translation, energy, position and current preparations. [Collider measurements at $\pi$](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/MATERIAL_EXCHANGE.md) · [All finite-mode predictions](spectrum.json)

Each active port carries one weak stock, with two lower-component tags against an upper-component background. The active links are equal-rate seams on one periodic circuit. Their Hamiltonian is $H=\sum_j(I-S_{j,j+1})/2$, with $S$ swapping the two stocks. The registered material circuits supply lengths 18, 24 and 30. Preparing a coherent two-tag mode on each length is a supplied intervention. The calculations below give the probabilities of the corresponding readers. The collider's acquired two-stock binding data concern the 18-port preparation at $\pi$. [Native material routes](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/colour_loops.py) · [Exchange and reader definitions](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/src/exchange_sector.rs)

## Relative separation and independent stocks

Let $K=2\pi m/L$. Translating both addresses forward multiplies the configuration amplitude by $e^{iK}$. An orbit of short separation $d$ has $L$ positions up to $D=L/2$. The antipodal orbit has $L/2$ positions and occurs only for even $m$. In the normalized separation basis the adjacent diagonal is 1 and every other diagonal is 2. Two outward moves combine to give the relative hopping $-\cos(K/2)$. Coupling to the normalized antipodal orbit acquires a factor $\sqrt2$. These entries follow by applying each seam SWAP to its complete two-tag word. [Basis and generator](spectrum.py) · [Full-word comparison at every momentum](test_pair_spectrum.py)

Two independent single-stock references with momentum indices $j,m-j$ have combined energy $2-\cos(2\pi j/L)-\cos(2\pi(m-j)/L)$. Put $q=|\cos(K/2)|$. The lowest such reading is $2-2q$ for even $m$ and $2-2q\cos(\pi/L)$ for odd $m$. A second criterion asks how the measured distribution varies with separation. Outside the adjacent seam, the relative equation has an oscillatory band starting at $2-2q$. Below this edge the separation amplitudes are decaying exponentials and their finite-ring reflections.

After absorbing the hopping sign in the basis, the amplitude per configuration at separation $d$ is proportional to $z^{d-1}+(-1)^m z^{L-d-1}$, with $0<z<1$. The adjacent diagonal gives

$$q=\frac{z+(-1)^m z^{L-1}}{1+(-1)^m z^L},\qquad E=2-q(z+z^{-1}).$$

Writing $z=e^{-t}$ gives $q=\cosh((D-1)t)/\cosh(Dt)$ for even $m$ and the corresponding ratio of hyperbolic sines for odd $m$. Each decreases with $t>0$. Thus an even mode has this profile for $q<1$, while an odd mode requires $q<(D-1)/D$. At $q=0$ the pair is exactly adjacent. The two criteria give different answers at finite volume.

| Ports | Independent-reference gap at $m=3$ | Decaying at $m=3$ | Adjacent probability at $m=3$ | Adjacent probability at $m=0$ |
|---:|---:|:---:|---:|---:|
| 18 | 0.03464813 | yes | 0.334387 | 0.117647 |
| 24 | 0.01395291 | no | 0.232362 | 0.086957 |
| 30 | 0.00691547 | no | 0.176168 | 0.068966 |

At $m=0$ the constant two-tag wave has $P(d=1)=2/(L-1)$ and zero energy. At $m=\pm1$ the pair reaches the lowest independently available frequency on each ring. As a sensitivity control, adding one unit to the Hamiltonian on adjacent configurations leaves the $\pi$ state perfectly adjacent but raises its energy from one to two, removing its independent-reference gap. Energy and location measurements distinguish these two laws.

## Exchange-phase response about $\pi$

Observers on matched preparations sum the local antisymmetric probabilities to read $E$. Each oriented current meter has positive, negative and zero outcomes. Half the positive-minus-negative probability is the tagged-stock flux at that seam. Summing these fluxes around the ring and dividing by two gives the mean forward velocity $v$ per tag in port steps per exchange time. The position and current experiments retain all separations and all zero readings.

With $h=2\pi/L$, compare the independently read energies and currents at $\pi-h,\pi,\pi+h$. The energy curvature is $C=[E(\pi+h)+E(\pi-h)-2E(\pi)]/h^2$. The current comparison gives $M=2h/[v(\pi+h)-v(\pi-h)]$.

| Ports | $1/C$ | $M$ |
|---:|---:|---:|
| 18 | −2.020432 | −2.041201 |
| 24 | −2.011462 | −2.023030 |
| 30 | −2.007327 | −2.014697 |

The sign comes from preparing the pair near a maximum of its band. On the infinite chain at fixed nonzero $K$, the boundary condition reduces to $z=q$ and $E=(1-\cos K)/2$. Its curvature at $\pi$ is $-1/2$. As $K$ approaches zero the localization length $-1/\log q$ diverges. Assigning the formal curvature at zero to a localized rest preparation would require a localization measurement there. These quantities use translation phase and the specified exchange exposure. An absolute rest mass requires an independently measured rest-energy reference and a physical momentum and clock calibration.

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.pair_inertia
python -B -O -W error -m "$p.spectrum" --verify
python -B -O -W error -m unittest "$p.test_pair_spectrum"
```
