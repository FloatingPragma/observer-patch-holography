# Row 8 method note: strict clearing of two conjugate charge readings and remote calorimetry of the outgoing field

**Scope**: The rank-49 strict contact of the Level 202 radius-7,904 shard of Reciprocal Seam (release
`20261203-electric-seams-v1`), on fresh replicas with the declared two-single reference, the supplied curl-free field
on a declared chart of three hexagonal faces and the declared step h = 1/3; the strict contacts of the complete Level 1
to 4 spheres and of the radius-24 Level 202 camera of the same release. Retrospective exact computation. Local grade
Partial; filing verdict HOLD. No photon count, positronium channel, species identification or conversion energy is
claimed.

## Equations

**Local update.** Stocks carry load n and charge q in thirds of e; on the four weak stocks vacancy, upper, lower and
double read (n, q) = (0, 0), (1, 0), (1, −3), (2, −3). The strict write of a (double, vacancy) contact has two output
orderings of the weak singles, each with two collar coins:

$$
|D,V;f\rangle \mapsto \sum_{c=0,1} \tfrac12 |U,L;f+3;c\rangle - \tfrac12 |L,U;f;c\rangle ,
$$

where f is the incoming outward flux from the double in thirds of e. A sharp flux reading gives the clearing ordering
(U, L) with probability 1/2, with a unit current on the seam, and the other ordering with probability 1/2 and zero
current. On the declared face chart with boundary matrix C the free field step is

$$
B' = B - h C^{\mathsf T} E, \qquad E' = E + h C B', \qquad h = 1/3 .
$$

**Observers and their instrument.** Owners 1557806151 and 1557806150 read their stock and compare it with the declared
reference (U at the former double, L at the former vacancy): relative charges −e and +e before the service, 0 and 0 on
the clearing branch. Owner 1557806886 reads the signed flux of its seam to 1557806887 at seven successive field ticks,
x_0 to x_6. With G = CᵀC, transfer matrix T on the radiative coordinates (a, b) of E = Ca + static part and B = b,

$$
T=\begin{pmatrix} I-h^2G & hI \\ -hG & I \end{pmatrix},\qquad
M=\begin{pmatrix} G & -\tfrac h2 G \\ -\tfrac h2 G & I \end{pmatrix},\qquad T^{\mathsf T}MT=M ,
$$

the six successive differences x_{n+1} − x_n are a square linear map A of the initial (a, b), independent of any
static flux at the seam. The observer's energy reading is

$$
\mathcal E = \tfrac12\, u^{\mathsf T} M u,\qquad u = A^{-1}\Delta x .
$$

**Observable.** With the unit contact current j, the face projector P = C G⁻¹ Cᵀ and R = |(I − P) j|², the clearing
branch of a preparation with incoming circulation k times Pj leaves a free wave of energy (k + 1)²(1 − R)/2; the
nonclearing branch leaves k²(1 − R)/2. For k = 0 the clearing branch gives (1 − R)/2. The material meter of the two
owners is H = 8(n_L − n_R)² + ½(I − S), where S exchanges the two stocks and writes their signed current.

## Terms and code

| Term | Research code | Package replay |
| --- | --- | --- |
| Strict write, its amplitudes and current | `model/candidate_laws/reciprocal_seam/electric.py`: `repair_terms`, `ElectricField.apply_term` | `headline.py`: `native_channel` reads the deposited histories and checks charges, Born weights and restoration |
| Face step h = 1/3 | `electric.py`: `ElectricField.step` | `headline.py`: `FarMeter` builds T from the chart |
| Chart C from the archived wiring | `openwave/row_30/collective_response.py`: `geometry` | `headline.py`: `aperture` |
| Split j = Pj + (I − P)j and R | `openwave/row_08/radiative_readout.py`: `report` | `headline.py`: `radiative` |
| Far calorimeter A, its determinant and the energy | `radiative_readout.py`: `FarMeter` | `headline.py`: `FarMeter.energy` applied to the deposited seven readings of every branch |
| 2⁻²⁴ e interval | `radiative_readout.py`: `FarMeter.rounded_interval` | `headline.py`: `FarMeter.interval` |
| Material meter H | `openwave/row_08/native_channel.py`: `energy_readout`, `compare` | `headline.py`: `native_channel` recomputes 8(n_L − n_R)² + odd probability for every sharp input |
| Conjugation J | `native_channel.py`: `hole_word`, `weak_conjugacy` | `headline.py`: `native_channel` checks J on the four weak stocks and on the arms |
| Contact census | `openwave/row_08/contact_survey.py`: `contact_outcome`, `report` | `headline.py`: `census` recounts from the raw endpoint rows |
| Lead generator and appointment | `openwave/row_08/incoming_collision.py`: `lead_sector`, `flight` | `headline.py`: `incoming` evolves the outer and middle launches |

Paths in the first column are relative to `model/candidate_laws/reciprocal_seam/`. The replay imports only the Python
standard library (`cmath`, `gzip`, `json`, `math`, `sys`, `fractions`, `pathlib`).

## Results beside their gates

| Gate | Result | Replay |
| --- | --- | --- |
| Restoration probability on the pair arm equals 1/2; single switches and withheld service give 0 | 1/2; 0; 0 | Recomputed from the deposited histories |
| Material meter on the pair: input 65/2, undisturbed strict output 1 | 65/2 to 1, decrease 63/2; pair excess over two singles 16 | Recomputed from loads and odd probabilities |
| G = [[6, −1, 0], [−1, 6, −1], [0, −1, 6]] and R = 169/204 | Equal | Recomputed from the wiring |
| Far energy of the clearing branch, k = 0, equals (1 − R)/2 | 35/408 | Recomputed from the seven readings |
| Six-difference determinant nonzero | −68/3486784401 | Recomputed |
| Opposite circulations at equal input field energy 77/72 | Clearing branch: 0 (k = −1), 35/102 (k = +1) | Recomputed from the seven readings |
| First far contrast against the held control | +1/729 e at tick 3 | Recomputed |
| 24-bit certified interval, k = 0, clearing | [0.0856404, 0.0859244] | Recomputed, rounded outward |
| Archive census | 161 of 302 on the complete spheres; 20 of 37 on the camera | Recounted from raw endpoint rows |
| Camera clearings with a remote signal; resolved by tick 64 | 17 of 20; 14 of 20 | Recounted from the receiver entries |
| Outer launch at 74 beat periods | 0.499985433 cleared; 0.000029135 missed | Recomputed from the generator |
| Middle launch at half a beat period | 2/297 | Recomputed |
| Absolute field meter change at the clearing contact, k = 0 | +25/102 | Read back from the receipt; the background gradient is not in `data/` |
| Exhaustive 49² reference classification | Two assignments | Read back from the receipt |

## Interpretation and what was not computed

The clearing branch is a record of both endpoint owners, and the far energy is a record of an owner that shares
neither endpoint. Field and face values enter the derivation; the observers hold seam readings. The field energy and
the material meter have separate calibrations. No ledger in the records puts them on one scale, so the package
claims no conversion energy. The following were not computed here or in the records: the matter and field ledger of
the [solution sheet experiment](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_08.md#the-experiment),
a changed law on this contact, a photon number or polarization detector, a bound conjugate pair with spin, and the
positronium channels. The package does not rerun the archive acquisition, the Collider or the Lean proofs.
