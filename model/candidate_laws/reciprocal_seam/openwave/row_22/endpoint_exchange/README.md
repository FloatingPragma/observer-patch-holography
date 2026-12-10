# Two contacts return the middle stock and couple the colours at the ends

Observers 2 and 7 do not share a seam on the released Level 1 path through observer 5. Exposing **both** of those contacts for the same interval returns the middle stock exactly and gives the two end stocks a coherent partial exchange. Red and green exchange places with probability **3/4**. A separate read of their relative phase distinguishes that operation from a random swap. With a weak stock in the middle, a phase applied on just one electric seam reveals the signed relative charge of a colour. The observers infer **0.32621–0.33887 of the upper-minus-lower weak charge gap**, at simultaneous coverage above 99% in the simulated sampling model. They predict three further colour/upper-weak readings without using any of those phase counts in the inference. [Raw counts and controls](readings.json) · [Replay](measure.py)

## The endpoint interaction

The archived path contains three independently retained single stocks. On fresh copies put red at 2, blue at 5, and green at 7. Turn on the two enrolled contacts with equal, constant exposure. The material meter on a pair is the odd projector of the registered whole-stock exchange, including its signed electric write. The load term vanishes on every branch with three singles. The conducting interval, its equal rates and the colour and weak preparations are supplied. The time variable below is the calibrated material exchange exposure. Ordinary primary comparison on these inputs is quiet. Independent face advances are parked during the driven material interval. In the three-colour arm each occupied site carries the same electric charge at every instant. An independently evolving, uncoupled electric field would factor out on that arm. [Archived path and run digests](../../row_13/grouping_records/EXTERIOR.md) · [Contact Hamiltonian](../../row_13/TAGGED_COMPOSITES.md) · [Earlier sequential colour experiment](../../row_12/colour_transmission/README.md)

Let A exchange 2 with 5, B exchange 5 with 7, and M = ABA exchange the endpoints through the middle. On the enrolled path A² = B² = I and ABA = BAB for the joint material/link words. A given reordering fixes both seam writes by the two endpoint charge changes. The spectator links are held. The Hamiltonian is H = I − (A+B)/2. On the fully symmetric and fully alternating sectors its energies are 0 and 2. On the remaining permutation sector A+B+M = 0, so H = I+M/2. At T = 4π/3, these three statements give the operator identity

```text
exp(−iTH) = (I+M)/2 + exp(−2πi/3)(I−M)/2 .
```

The replay proves this identity by exact polynomial interpolation in the six-dimensional regular permutation representation and also checks the electric braid on all 125 three-single words. In the regular representation each group element sends the identity word to a different word, so equality there implies the group-algebra identity on every dressed representation of these permutations. When the end charges agree, M makes zero net write to either link for every middle label. After the interval, the middle stock and both links therefore return exactly; the endpoint gate works even if the middle stock was initially mixed or entangled with a reference. During the interval the exchange amplitudes pass through both contacts.

With colour labels red, blue and green at the three sites, observer 7 found red in **786,050 of 1,048,576** simulated copies after one interval. For a phase read on independent copies, 2 tests the equal red-plus-green superposition and 7 tests the two red-plus-or-minus-i-green settings. Their joint click probabilities are (2−√3)/8 and (2+√3)/8. The observed counts were **34,934 and 489,491** per 1,048,576. A classical mixture of identity and full swap with the same endpoint occupations instead gives 1/4 for both settings. Two intervals interchange the predicted phase-sensitive readings, and three return both stocks to their original positions. All periods are replayed. On a single active contact the other endpoint remains parked. The identical exchange identity also holds for other internal labels on the corresponding dressed words. The experiment establishes an interaction between separated endpoint colours mediated by two material contacts. It measures neither a static potential growing with separation nor a colour-specific string tension. [Earlier fixed-boundary colour spectroscopy](../COLOUR_CHANNEL.md)

## Use only the weak gap to calibrate a phase

Start with two outside stocks of the same electric charge and a distinguishable stock in the middle. In the colour/weak panels the outer stocks are red and green. In the weak reference both outer stocks are upper weak and the middle one is lower weak. After half the calibrated interval, apply a phase exp(iθ ΔE) on the 2–5 seam, then finish the interval. ΔE is the signed link reading relative to the initial sharp link. Each endpoint can calibrate this convention against its peer. The phase is a coherent operation on the link and leaves its value available to the matter exchange. Observer 5 reads only whether its original internal label has returned. [Existing phase apparatus](../../row_18/placement_flavour/README.md) · [Registered electric rule](../../../SPEC.md#electric-seams)

Let d be the outer charge minus the middle charge in the link units. The near flux changes by −d precisely when the original middle type reaches site 2. Write P for that event, R for a changed final middle type and V for the half-interval material evolution. Without the phase the middle type always returns. The amplitude for R after the phase is therefore (exp(−iθd)−1) RV P V applied to the initial word. The exact squared norm before the phase factor is 20/81. It is the same with two distinct outside colours or two identical outside weak stocks. Thus the local wrong-label probability is

```text
p(d,θ) = K [1−cos(θd)]/2,     K = 80/81.
```

The same half-interval calculation gives probability **4/9** that the middle stock reaches the first site. On separate copies use a one-bit squared-flux comparison at 2 and 5. Set its threshold to half the squared link change of a calibrated whole weak-unit transfer. The only squared changes on this panel are zero and d². This checks the size of a relative charge without asking the instrument to resolve a third. Squared change from the initial reading is the measured quantity; a physical work difference would also depend on the starting field.

Call the registered upper-minus-lower weak gap e and put x = (q_colour−q_upper)/e. The upper-weak/colour threshold yielded **0/12**, the weak reference **2/12**, and the lower-weak/colour control **6/12**. Every |x| > 1/√2 would give an upper-weak click with probability 4/9, independently of its size. Twelve misses then have probability (5/9)¹² < 0.000865. This single comparison removes arbitrarily high aliases of the phase dial.

On the first rising lobe use the weak reference to measure the dial angle φ = θe. Its 517,950 wrong-middle counts in 1,048,576 give φ between 1.56705 and 1.57506 radians. The lobe and orientation are calibration inputs. The lower-weak/colour comparison gives 776,306 wrong-middle counts on the same number of copies. Its cosine argument is (x+1)φ. The independently established bound |x| ≤ 1/√2 puts that argument strictly between zero and π. Inverting this one lower-weak fringe gives **0.32621 ≤ x ≤ 0.33887**, rounded out. With ideal probabilities φ=π/2 and p_lower/K=3/4, the unique solution is **x=1/3**. The [Lean proof](WeakCalibratedPhase.lean) needs only the weaker bound −1 ≤ x ≤ 1. The derivation uses neither the colour/upper phase counts nor an anomaly census.

| Colour/upper phase read | Forecast from weak standard and colour/lower fringe | Independent simulated interval |
| --- | ---: | ---: |
| One third of the calibration dial | 0.00722–0.00772 | 0.00558–0.00954 |
| Calibration dial | 0.06376–0.06801 | 0.06373–0.06769 |
| Twice the calibration dial | 0.23858–0.25330 | 0.24482–0.24878 |

The electric rule and ideal contact transfer are common to the forecast and the simulation. Each pointer bank uses independently drawn trials. The changes of setting are retrospective tests of a fixed apparatus on a known chart. Hoeffding bounds allow total error probability 0.009 across the sixteen phase banks. Adding the worst-case probability of twelve threshold misses gives coverage above 99% for the combined procedures. Finite phase error, imperfect contacts and misclassification of the threshold would require new bounds in a physical implementation.

## Which premise does this close?

The weak calibration, one coarse threshold and a lower-weak fringe determine a signed relative colour charge **within this charged-swap and link-phase interface**. Changing the electric assignment in the swap itself while keeping the weak calibration fixed changes the pointer. Assigning the colour +13 thirds instead of +1 reproduces both the training dial and its double. The one-third dial separates them. A colour of +37 thirds reproduces every sampled phase setting; the coarse threshold distinguishes it. A common offset to every load-one charge leaves every swap, link write and resulting pointer in this experiment unchanged. The exact result identifies the colour charge relative to the upper weak level; identifying an absolute physical vacuum needs a separate comparison.

These controls go beyond the [conditional trace-balance theorem](../../row_12/forced_response/README.md) and the [three-owner exterior composite](../../row_13/grouping_records/EXTERIOR.md) by measuring the relative response with a returned middle stock and making an independent weak-calibrated prediction. They do not explain why the registered electric write selects its charge differences. A different assignment is an executable alternative, and its different readings come from that changed input. On this evidence OW-12 retains its previous standing. OW-22 also keeps its standing while separated binding work and a calibrated tension remain open.

Release `20261203-electric-seams-v1`. The Level 1 manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The replay authenticates the local NPZ and, when supplied, the mounted release manifest. From RER run

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_22.endpoint_exchange.measure --verify \
  --manifest '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level1/manifest.json'
(cd Lean && lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_22/endpoint_exchange/WeakCalibratedPhase.lean)
```
