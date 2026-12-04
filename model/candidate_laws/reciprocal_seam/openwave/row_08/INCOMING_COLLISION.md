# A separated charge excess reaches the contact and leaves a measurable field

A mobile negative excess launched at 1557806194 and a positive excess held at 1557806150 can clear both material tags on one prepared copy. The incoming lead passes an eight-unit material-energy threshold with certainty. At the registered contact exposure, the joint probability of restored tags, zero lead energy and an outgoing field packet of $35/408$ squared-field units is **0.499985433 per launch**. The first signed difference at the distant receiver is $+1/729\,e$ on the third field update after contact. Seven readings weigh the packet. [Complete outcomes, missed contacts and controls](incoming-collision.json) · [Receiver calibration](RADIATIVE_READOUT.md)

## Preparation and clocks

The comparison uses three enrolled stations on the radius-24 Level 202 camera. Start at the double's rank-49 contact station 1557806151 and twice take the least-address enrolled neighbor outside the three active field faces and the used lead. The middle station is 1557806149 and the outer station is 1557806194. The edges had service ranks 45 and 33. Those ranks authenticate the wiring. The following exposures and gate appointment are commissioned. [Released aperture](../row_04/phase-aperture.json) · [Contact and far receiver](../row_30/collective-wiring.json)

In the restored reference all three lead stations hold an upper weak single. The other contact station, 1557806150, holds a lower weak single. The unchanged surroundings and three balancing colour stocks are those of the field measurement. Supply a vacancy in place of the lower single and a double in place of one of the lead's uppers. The local charge changes are $+e$ and $-e$. Signed swaps relocating the double from the mouth prepare the correct lead flux for each sharp launch. The zero-curl field on the three faces remains unchanged. The two lead links belong to no active face. All sites satisfy the absolute Gauss budget in every sharp position word.

Release the lead under the two fixed material terms, leaving the vacancy stationary. Other material links are shuttered. At the stated material exposure, stop the lead and service the target seam once. There is no intervening position measurement in the coherent arm. The face clock may be held during approach. On the specified phase-free lift its updates also leave every incident sharp word unchanged, so any number of such updates gives the same approach on this apparatus. The published historical service ranks supply no elapsed flight times for this preparation. [Electric phase convention and rival lifts](../row_04/RELEASED_PHASE.md)

## Predicting the collision appointment

Let the three double positions be mouth, middle and outer, in that order. Each position includes its signed lead pointers. Across each term the full exchange transports those pointers with the stock. A return to a position restores its complete field word. The load-contrast penalty is eight on each bond incident to the double, and the odd-exchange projector contributes the hopping and its diagonal. The three-position sector closes exactly, with

$$
2H=\begin{pmatrix}17&-1&0\\-1&34&-1\\0&-1&17\end{pmatrix}.
$$

The antisymmetric endpoint combination has energy $17/2$. The symmetric endpoint combination and the middle position have energies $(51\pm\sqrt{297})/4$. The even-sector beat period is $T=4\pi/\sqrt{297}$. For an outer launch, after $n$ whole periods there is zero middle amplitude. Interference with the odd endpoint mode gives mouth probability $\sin^2[\pi n(1-17/\sqrt{297})/2]$. Taking the nearest integer to $1/(1-17/\sqrt{297})$ gives the appointment $n=74$. A rational enclosure of the square root gives mouth probability greater than $0.999970$. A middle launch at $T/2$ has mouth probability exactly $4/297$. These predictions use the registered generator and clock. [Signed-word construction](incoming_collision.py) · [Parity-spectrum check](test_incoming_collision.py)

At service, only a double at the mouth can issue a strict receipt. Its two collar coins together give probability $1/2$ for the branch that restores both reference labels. Both lead pointers are then back at the restored reference and the contact writes one signed unit on the active chart. The other strict branch leaves a lower single at the mouth and an upper single where the vacancy was. Its current is zero. When the double misses the mouth, the vacancy meets an upper single and service is quiet. These mutually exclusive outcomes retain the missed and wrong-charge copies in the denominator.

| Source and service exposure | Both tags clear and remote packet is read | Both excesses persist after a strict contact | Quiet contact |
|---|---:|---:|---:|
| Outer, $74T$ | 0.499985433 | 0.499985433 | 0.000029135 |
| Outer, $37T$ | 0.251349413 | 0.251349413 | 0.497301174 |
| Middle, $T/2$ | $2/297$ | $2/297$ | $293/297$ |
| Outer, $74T$, lead pointer copied halfway | 0.249992716 | 0.249992716 | 0.500014567 |
| Outer, $74T$, mouth bond shuttered | 0 | 0 | 1 |
| Outer, zero flight exposure | 0 | 0 | 1 |
| Mouth, zero flight exposure | $1/2$ | $1/2$ | 0 |

At $37T$ a sharp flux read on the first lead bond distinguishes the two remaining endpoint components. Leaving a readable copy halves the subsequent arrival probability. Withholding the target service at $74T$ gives zero outgoing wave even though the same freely propagated double reaches the mouth with probability $0.999970865$. The positive yield requires both incident motion and a contact appointment for the separated preparation. Exposures are material exchange units, and the two launch distances count enrolled bonds.

## Which energies are read on the same copy?

An ideal spectral projection onto lead energies above eight preserves the entire incoming double sector. The lower edge is $(51-\sqrt{297})/4$. Every restored output has three identical uppers, where both lead terms annihilate the complete word. Its zero-energy reading is certain on the same restored copy. The quiet-contact outputs retain the high-energy double sector. On the other strict branch the remaining lower weak single moves among three uppers' reference sites. Its lead operator is one half the path Laplacian. The sharp lower at the mouth overlaps the uniform zero-energy mode with probability $1/3$. Thus a zero lead-energy reading by itself occurs in about $0.666647244$ of outer launches at $74T$. Requiring restored tags and a remote wave selects $0.499985433$.

The $74T$ outer launch gives mean outgoing wave energy $0.042890907$ per preparation, including all dark outcomes. At separation $d$ the stationary lead pointers carry $d/2$ extra squared-field units. During the outer approach their mean energy decreases by $0.999970865$ while the active faces remain curl-free. The material generator conserves its own mean during flight. The guide, strict service, field and work meters have specified operations and units. The measurements establish a finite conversion of observer readouts on this apparatus. A physical rest-energy fraction, a self-timed encounter and a photon count require additional calibrated records.
