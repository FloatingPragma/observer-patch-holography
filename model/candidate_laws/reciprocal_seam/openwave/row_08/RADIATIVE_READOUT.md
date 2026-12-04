# How much field energy can one distant observer recover?

On the three-face Level 202 aperture, seven consecutive signed readings at a single remote seam give the outgoing field energy after a strict contact clears both relative charge tags. Starting with a curl-free field, the energy is $35/408$ in the native squared-field unit. The clearing outcome has probability $1/2$. Both collar outcomes contribute. On the other half of the preparations, the charge excesses persist and the field stays static. [Complete conditional records](radiative-readout.json)

## Preparation and controls

The radius-7,904 electric release records a vacancy at 1557806150, a double at 1557806151, and an outward current of $-3$ thirds from the first station at rank 49. On fresh replicas of these enrolled links, use the lower weak single at the first station and the upper single at the second as the common restored material reference. The vacancy and double then have local charge excesses $(+e,-e)$. Three colour thirds balance the absolute source charge outside the contact. The controlled field aperture contains 16 edges and three complete hexagons. Its initial field is the curl-free solution of Gauss's law for the supplied stocks. The archive fixes the contact, its measured current and the wiring. The controlled field initialization and subsequent receiver series use Bernhard's collective-response experiment. [Rank-49 wiring and manifest digest](../row_30/collective-wiring.json) · [Original source and field acquisition](../row_30/COLLECTIVE_RESPONSE.md)

The ordinary strict branch with the archived current leaves the lower and upper singles in their reference locations. Every subsequent ordinary material contact on the aperture is quiet. With the opposite placement of the weak singles the strict current is zero. In that outcome the source still shows both charge excesses, although both material loads have become one. The receiver follows each branch on the independent native face clock, $h=1/3$. Its mate reports the opposite sign on the same seam.

## Energy in the released field

Measure oriented flux in units of $e$. Let $j$ be the signed unit current on the contact, $C$ the oriented face-boundary matrix, and $P=C(C^T C)^{-1}C^T$. On this aperture the three columns of $C$ span the entire divergence-free subspace. Put $j_\perp=Pj$, $j_\parallel=(I-P)j$. Relative to the restored curl-free reference, the initial field is $-j_\parallel$. The clearing current leaves $j_\perp$. The effective resistance across the unit-weight contact is $R=\|j_\parallel\|^2=169/204$. The initial relative electrostatic energy is $R/2=169/408$, and the outgoing wave carries $(1-R)/2=35/408$. A chart with additional independent cycles needs a separate account of any stationary circulation orthogonal to its active faces. [Source projection and potential-drop check](test_radiative_readout.py)

The absolute meter includes the three balancing stocks. At the clearing contact it moves from $301/306$ to $188/153$, an **increase of $25/102$**. Both fields share the gradient of the restored reference, which contributes a cross term to the difference between the absolute readings. The relative electrostatic excess, the energy in the outgoing wave and the change in total field energy are three distinct measurable comparisons. Connecting any of them to disappearing rest energy requires a calibrated material meter and its work balance on the same event.

Two controlled sources add opposite incoming circulations to the same charged input. They have identical total field energies $77/72$, initial endpoint charges and strict branch probabilities. Here $k$ denotes the multiple of $j_\perp$ added before the contact. Incoming magnetic readings are zero.

| Incoming circulation $k$ | Free wave energy after both tags clear | Free wave energy if the excesses persist |
|---:|---:|---:|
| $-1$ | $0$ | $35/408$ |
| $0$ | $35/408$ | $0$ |
| $+1$ | $35/102$ | $35/408$ |

For $k=-1$ the clearing branch restores the complete stationary reference field. For $k=+1$ the same branch doubles the radiative amplitude. Both controls use an incoming field with independently measurable circulation. The $k=0$ preparation has no incident wave.

## One remote seam as an energy meter

Station 1557806886 reads its seam to 1557806887. The curl-free source with service withheld gives a fixed reading. The clearing branch first differs from this reading by $+1/729$ at field tick three. The first seven differences **from the held control**, including tick zero, are $0,0,0,1/729,5/729,1028/59049,4996/177147$. The source-independent energy reconstruction uses the six **successive temporal differences** of the receiving seam on a single branch. Any static flux at that seam cancels.

Write the time-dependent part of the electric field as $Ca$ and the three magnetic readings as $b$. With $G=C^TC$, the updates are $b'=b-hGa$ and $a'=a+hb'$. The conserved wave energy on this chart is

$$
\mathcal E(a,b)=\tfrac12\left(a^TGa+b^Tb-hb^TGa\right).
$$

From the seven raw samples, six temporal differences give a square linear map on the initial $(a,b)$. Its determinant in the archived face orientation is $-68/3486784401$. Inverting the map at the remote seam gives the same positive quadratic energy as reading the entire aperture. Five differences leave a nonzero packet invisible against an unknown static offset. The independent test exercises all six initial directions and their pairwise sums. It also recovers the flux differences from the previously deposited magnetic readings. [Receiver construction](radiative_readout.py) · [Independent controls](test_radiative_readout.py)

Rounding each of the seven flux readings to the nearest $2^{-24}e$ gives a certified interval $[0.0856404,0.0859244]$ for the cleared, curl-free launch, with the displayed endpoints rounded outward. The interval propagates all seven half-bin uncertainties through the exact inverse and quadratic meter. This precision is a commissioned property of the simulated receiver. The readings measure classical field energy in this aperture. A photon-number or polarization assignment needs a detector for those outcomes.
