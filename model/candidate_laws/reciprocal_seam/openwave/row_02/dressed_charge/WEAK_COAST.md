# Can an electric impulse move the charged angular line at a measured positive speed?

**Yes, under controlled whole-chamber contacts.** The charged packet gives an impulse divided by mean velocity of **1.4914 to 1.5093** exchange exposures per squared contact over two exposures. Its impulse divided by the launch current gives **1.49948 to 1.50052** in the same units. Halving the contact gain doubles the launch value. The charged current reverses by eight exposures.

[Observer banks](weak_coast.py) · [Independent seam histories and impulse integral](test_weak_coast.py) · [Angular preparation](WEAK_GRADIENT.md) · [Whole-word parity](WEAK_WEDGE.md) · [Undriven release](WEAK_CORRIDOR.md)

## Which observers compare the motion?

Use replicas of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [support receipts](../light_balance/support/receipts.json) have SHA-256 `b9ab1456fadcd6cb4de9f6eff6dd9a6458d82513b3a516452cc083dcaad3b870` with LF endings. Their [source reader](../light_balance/support/measure.py) checks enrollment at both ends in block 1486. Use the union of complete faces for the thirteen contacts below. This is a finite calculation with simulated detector counts. The archive supplies the contacts. The preparation, joint mounting of the contacts, sharp fields, clocks, ordered gates and coherent controls are supplied here.

| Site $j$ | Ring observer | Supplier |
|---:|---:|---:|
| 0 | 1553752996 | 1553752999 |
| 1 | 1553753016 | 1553753019 |
| 2 | 1553752968 | 1553752971 |
| 3 | 1553752644 | 1553752647 |
| 4 | 1553752688 | 1553752691 |
| 5 | 1553752664 | 1553752667 |

Give each ring observer one uniform double D among eleven vacancies V. Each supplier sends $+3$ electric thirds toward its ring observer. Suppliers at sites 1 through 5 each hold three singles, one of each colour. The supplier at site 0 holds two uniform D and receives $+9$ from 1553752997 with three of each colour. All unused stocks and links are vacant or zero. Along the ring give every forward edge $j\to j+1\bmod 6$ a [supplied circulation](WEAK_THRESHOLD.md#can-the-field-do-zero-work) of $-3/2$. Every partner reads the opposite flux. Park face advance and unused services.

At site 0, receiver 1553752996 and supplier 1553752999 stage slots $(4,2,10)$ in order on their shared mouth with fresh collars. Select incoming DVV against VDD. Keep both coins of each strict service. For the charged trial require ULL against LUU. The signed changes at the receiver are $+3,-3,-3$, taking the supply from 3 to 6. For the neutral trial require LUU against ULL. All three changes vanish. Relative to D, both products add one load. Their **charge increments** are $-e$ and zero. The neutral product itself carries $-e$. Total load and charge including the donor are unchanged. The field bills $\sum E^2/36$ are $33/8$ before, $39/8$ after charged delivery and $33/8$ after neutral delivery.

At both ends select the [weak doublet on the lower angular four](WEAK_SPLIT.md) with $k=5-\sqrt{10}/2$. Both project the same minority-first triple with probability $p=.0156390598$ per end. The opening adds $2k$ in internal price to the joint preparation. The single charged column agrees with the sharp input of the undriven test after matching the chart. The aperture and release differ.

## What counts as one contact?

Stage each corresponding pair of logical slots at the booked mouths, make the [signed full exchange](../../../electric.py), then restore the local staging. Twelve such operations give an involution $S_j$ exchanging the complete words. Park other prices during the operations. The updates to that link telescope to the change in total charge at the left. The two identical D blanks are fixed as a pair. A tag moving forward writes $+3$ if charged and zero if neutral. The map carries **every** internal component with the same signed update, including on an input with a retained reference. The exchange of identical charts commutes with the sum of internal exchange prices. There is no final angular selection.

One contact of the ruler is the transfer of the marked load between successive observers in the table. On the charged branch let $n=6w+r$, $0\le r<6$. After any path ending at that signed displacement from 0, the forward crossing numbers are $m_j=w+1_{j<r}$. Indeed only the crossed edge changes on a step. Thus the final comparisons give

$$
 E_j=-3/2+3m_j,\qquad n=\sum_j(E_j+3/2)/3,\qquad
 V(n)=\sum_j m_j(m_j-1)/4=(6w(w-1)+2wr)/4.
$$

The single chamber of load three independently reports $r$. The charged configurations with different windings have orthogonal sharp flux readings. Keep them coherent until the final measurements. The electric excess $V$ vanishes from $n=0$ through 6 inclusive and rises beyond that interval. Neutral paths with the same $r$ restore **identical** material and field words. Sum their amplitudes. Assigning a winding record to them changes the instrument.

## Calibrating an impulse

From 0 coherently route the tag forward by 2, 3, 3 or 4 full transfers under a uniform four-label control. A uniform return gives amplitudes $(1,2,1)/\sqrt6$ at $2,3,4$ with probability $3/8$. The joint success from the supplied blanks is $p^2(3/8)/(12\cdot66\cdot8)=1.44756\times10^{-8}$ per branch. Keep every subsequent result.

To shift a packet at $a-1,a,a+1$ forward once, use the three forward swaps starting at $a+1,a,a-1$ in that order. Mirror the sweep to retreat. Six sweeps, a field exposure of $2|q|$ and the inverse sweeps return the charged stock and field to their initial placements with a phase. For $n=2,3,4$,

$$
 V(n+6)-V(n)=n/2,\qquad V(n-6)-V(n)=(6-n)/2 .
$$

Choose forward for $q<0$ and backward for $q>0$. The phase is $e^{iqn}$ up to a common factor. The field borrows a mean $3/2$ units at full winding and returns them on reversal. The neutral packet gets no tilt. For a separate matched neutral launch, use the [load comparison](WEAK_DRIFT.md#two-pushes-with-different-background-responses) against a fixed colour single at 1553752997. Apply $e^{-iqj(N-1)^2/3}$ to each slot of load $N$ at $j$, using angles modulo $2\pi$ and restoring all routing. The blank contributes twelve unit squares, the triple nine. The relative phase is $e^{iqj}$.

Read $C_d=\sum_n a_n^*a_{n+d}$ on separate launch copies by comparing $d$ forward sweeps with a hold in quadrature, taking the conjugate of the forward overlap. For $d=1,2$ there is no wrap of the initial support into itself. On the charged line the mean principal translation angle in $[-\pi,\pi)$ is

$$
 P(q)=2\Im C_1-\Im C_2=\tfrac43\sin q-\tfrac16\sin(2q).
$$

Integrate $p|\sum a_n e^{-inp}|^2/(2\pi)$ to obtain the first equality since all larger separations vanish. For the neutral preparation use this same local three-site lift only at launch. It gives no unwrapped momentum measurement for general states of the neutral ring. In unit action the impulse slope is $P'(0)=1$. This calibration depends on the zero of the launch spectrum at $\pi$. Reversing the central amplitude gives slope $-5/3$ by the same integral.

## Work, flight and endpoint checks

The [neutral dimer](RELEASE.md#source-and-clock) counts the electric exposures of the release. Transfer equal readings to the ring observers. One unit has sixteen repetitions of the following word, with $h=1/16$.

1. Give the electric price $h/2$.
2. On one matching of alternating edges give the odd parity of each $S_j$ phase $e^{-igh/2}$ by coherent parity read, phase and inverse. Give the other matching $e^{-igh}$ and repeat the first half.
3. Give the electric price $h/2$.

Choose the first matching by a fair coin once per flight. The dimer measures the summed field windows. Routing, preparation, detector operations and programmed parity pulses have separate duties. This clock supplies no continuous laboratory duration. Independent dimer and isolated whole-word transfer banks at sites 2 and 3 give probabilities $\sin^2(1/2)$ and $\sin^2(g/2)$. For the latter, route to site 2 only and thin with a $3/8$ coin in place of the packet return. Invert on the first half turn and divide angles to measure the gain $g$. Run at one and at half gain throughout the transport, with identical electric and detector settings.

For the work reader sample a uniformly random matching. The chance of odd parity is $(1-\Re C_1)/2$ on the launch. The sum of both matching prices is $g(1-\Re C_1)$. Relative to the untilted launch the work is $2g(1-\cos q)/3$. This is an opening price for the parity contacts. The controller supplies the field routing, angular selection and switching. There is no assumption of conservation of a simultaneous Hamiltonian during the pulse sequence.

For a current reading use a fresh random matching. Apply $(I+iS_j)/\sqrt2$ on its three edges and score the load-three chamber $+1$ if at a forward end and $-1$ otherwise. Averaging the two matchings gives $\sum\Im(a_n^*a_{n+1})$. Multiplication by $g$ gives the infinitesimal velocity for an additional release word. At launch its slope is the work curvature $2g/3$. For the independent mean velocity use the final signed field readings on fresh copies and divide the mean $n-3$ by the two dimer exposures. No half swaps enter this measurement.

| Setting | Impulse slope | Work curvature | Velocity slope at launch | Impulse slope divided by mean speed slope over two exposures |
|---|---:|---:|---:|---:|
| Charged | .99978 to 1.00021 | .66657 to .66674 | .66657 to .66676 | 1.4914 to 1.5093 |
| Neutral, electric only | −.00022 to .00021 | −.00007 to .00005 | −.00008 to .00007 | No impulse resolved |
| Neutral, matched tilt | .99978 to 1.00020 | .66659 to .66676 | .66658 to .66677 | No winding record |
| Charged, half gain | .99981 to 1.00023 | .33326 to .33341 | .33326 to .33342 | 2.9655 to 3.0355 |

At matched neutral launch the impulse to current ratio is 1.49946 to 1.50050. At half gain the charged launch ratio is 2.99872 to 3.00130. At two exposures the charged terminal ratio at ordinary gain is **1.50141 to 1.50246**, resolving a small departure from the launch value.

| Dimer exposures | Charged velocity at $q=.5$ | Matched neutral velocity |
|---:|---:|---:|
| 0 | .31958 to .31967 | .31957 to .31966 |
| 1 | .31958 to .31966 | .31958 to .31967 |
| 2 | .31918 to .31926 | .31957 to .31966 |
| 8 | −.21246 to −.21238 | .31957 to .31966 |

At two exposures the charged advance is .63595 to .64228 contacts. The chance of the tag at site 0 is .06051 to .06055. The matched neutral gives .09650 to .09654. Adding a coherent signed turn counter at the 5–0 seam during neutral flight gives **.05971 to .05975**, with the electric prices unchanged. This control distinguishes interference of returning neutral paths from adding probabilities over distinct turns.

## Resolution and scope

For any of these fixed readers the odd response in $q$ is $A\sin q+B\sin 2q$ because only three launch positions interfere. Measure half differences $f(x)$ at opposite signs. The slope is $2f(\pi/4)+(1-\sqrt2)f(\pi/2)$. Use the coefficients to predict the held-out half difference at .5. For the unscaled charged terminal signs at two exposures this gives .31918 to .31925 against .31919 to .31925. Every tested interval overlaps its prediction.

Run `python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_coast`. Seed 79044661258111 uses $2^{61}$ simulated attempts per bank with failures. For $N$ accepted attempts use the outcome range times $\sqrt{\log(8192/.01)/(2N)}+10^{-10}$. The charged calculation pads both sides by $6(\lfloor m/2\rfloor+2)$ for $m$ repetitions. No path moves more than $3m$ contacts, so the array end is unreachable. Use the whole array span for displacement errors. Propagate intervals through the linear combinations, angle inversions and positive divisions. The union bound gives simultaneous counting coverage above 99% for fewer than 4,096 tested scalar readings. The estimates assume ideal pulse ratios, field calibration and preparation. The independent computation sums histories by actual ring site and six signed fluxes.

This measures a positive packet response in the supplied apparatus. It depends on the shape, gain and clock duty. A uniform zero-price triple of the same inventory has exactly the same transport because the complete exchanges carry every internal word. The internal $k$ therefore cannot be inferred from this motion. These readings supply neither a free mass shell nor a physical length per contact. They do not determine an absolute price per load or identify the electron.
