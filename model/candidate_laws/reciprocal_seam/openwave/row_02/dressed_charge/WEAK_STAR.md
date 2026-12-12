# Can two weighed lines give an exchange minus?

**Yes, on two resolved joint lines.** At the middle setting 609,444 of 609,716 accepted order comparisons give minus. An independent angular test finds a fast singlet and a slow triplet there. Two identical service outputs with no joint selection give zero minus flags in 5,273,141 arrivals. The sign depends on the angular preparation of the pair. It cannot identify either charged excitation as a fermion.

[Coherent transfer and counters](weak_star.py) · [Integer spectrum and independent checks](test_weak_star.py) · [Service source](WEAK_ZERO.md) · [Slow and fast signs](WEAK_TURN.md)

## Two independent sources

Use replicas at footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [booking verifier](weak_pair.py) checks the source contacts and the [aperture](open_recoil.py) supplies the backing graph. The preparations and comparisons below are on replicas. Park the faces, other services and free evolution during routing. Supply coherent controls, the local line tests and matched routing phases.

At A 1553752664 the three neighbours are B 1553752667, H 1553752688 and Z 1553752996. B and H each run the [three services](WEAK_ZERO.md#four-observers) with the intermediate singlet selection. Start B, H and Z on the zero-exchange sum of all 924 six-double fillings. At each source present logical positions 2, 8, 0 to these physical mouths in order, undoing each internal permutation.

| Source | First peer, V | Second peer, D | Third peer, D |
| --- | --- | --- | --- |
| B | 3 to 1553752665 port 0 | 1 to 1553752666 port 2 | 10 to A port 8 |
| H | 1 to 1553752691 port 2 | 10 to 1553752644 port 8 | 3 to A port 0 |

A starts with eight sharp doubles including the two indicated ports. The first and second peers each carry nine colour thirds in addition to the stated label, balanced over colours. The other backing sites 1553752998, 1553752689 and 1553753016 each carry twelve, 1553752968 carries three and Y 1553752999 carries nine with two reserved vacancies. All remaining stocks are vacant. The [opening calculation](weak_star.py) checks the backing fluxes and divergences. The inward readings at A from B,H,Z start at $(9,12,3)$ in electric thirds. After both charged preparations A has two uppers in place of its two active doubles and reads $(6,9,3)$. Send these neutral uppers to the two vacancies at Y by endpoint transpositions through Z, restoring Z by retracing. Select A's zero-exchange blank from the remaining sharp six-double word.

Each source has the [measured angular price](WEAK_ZERO.md#clock-comparison-and-control) $5-\sqrt{10}/2$ above its own blank, with an increment of charge $-e$ and load one. Keep the service copy with uniform spectator sums. The two preparations use distinct peers and slots even at A. Each succeeds with probability $p=0.00005859135\ldots$. From the three prepared blanks the combined probability including A's blank flag is $p^2/924=3.71531\times10^{-12}$. In a separate simulated bank of $2^{58}$ starts the successive B, H and A counts are 16,887,804,249,858, 989,484,340 and 1,072,676. The comparison banks below start with the successful preparations.

## How the order can be read

Compare these two sequences with equal incident amplitudes.

1. B delivers to A, A delivers to Z, H delivers to A.
2. H delivers to A, A delivers to Z, B delivers to A.

For each delivery the donor has five D, four V and a triple ULL. The receiver has six D and six V. Compute the three positions $T$ of the singles coherently. Accept when the receiver has exactly one D on $T$. Swap the three matched slots through the booked bridge using internal transpositions for access. Erase the temporary address from the received ULL. This is a partial permutation with amplitude one. All choices of the minority site, the double and the other fillings participate. Three slot exchanges are necessary here since three singles must leave the donor. Every accepted delivery gives the donor $+3$ electric thirds. Both orders end at $(9,12,0)$ at A. Compensate intermediate field phases and retain no order, slot or timing record outside the pointer.

Keep B and H on their original blanks and Z and A on the charged line at the end. Do not reset A between deliveries. Let $F_T$ be the effect of finding the three singles at $T$ on the four-dimensional service line. It sums the three minority placements. The effects are positive and $\sum_T F_T=I$. For a six-double filling $d$ define

$$
 M_d=\sum_{T:\,|T\cap d|=1}F_T,\qquad h=3{9\choose5}/{12\choose6}=9/22.
$$

On the first delivery, projecting the spent donor on the blank leaves exactly $h$ times the incident angular column at A. Indeed each triple permits three D positions and 126 fillings, all with equal spectator amplitude. On delivery from A to Z, fixing the six-double output $d$ of A gives $M_d/\sqrt{924}$ between angular inputs and outputs. The two uniform sums over the nine untouched positions cancel their normalizations. The final delivery has the same contraction at that $d$. Thus, in B,H input order and Z,A output order, with $S$ the interchange of the two angular factors, the amplitudes are

$$
 L=\frac h{924}\sum_d M_d\otimes M_d,\qquad R=LS.
$$

An independent count for two triples meeting on $r$ positions gives $r{6+r\choose5}+(3-r)^2{6+r\choose4}$ common fillings. The numbers are 135, 161, 182 and 378. Hence $L\ge h(135/924)I$ and $[L,S]=0$. Both histories transmit the full sixteen-dimensional space. The minus port has amplitude $L(I-S)/2$. An extra universal exchange minus would instead put $L(I+S)/2$ there, reversing the prediction on every symmetric or antisymmetric input. This is a comparison of the specified controlled deliveries. It includes the response of the stores.

## Select the pair by ordinary exchanges

Leave B's output alone. In the turned banks H applies the proper permutation `[1,5,6,2,10,0,3,9,4,11,8,7]` to all its positions. This takes its prepared vector to an orthogonal one. To resolve the pair, use a separate contact comparison before the orders. Choose one of the thirty internal edges in the common chart coherently and uniformly. Exchange the two matching slots between B and H through A, restoring A each time. This uses endpoint transpositions and the same signed writes. The operation $U$ controlled by the edge is an involution. Let $\Pi$ retain the uniform control, initial fluxes and the two charged lines. On the tree the net writes vanish whenever the original inventories return. The meter $M=\Pi U\Pi$ on that subspace is the average of the thirty compressed swaps.

The proper rotation type four has character $(4,0,1,-1,-1)$ on the identity, half turns, third turns and the two classes of fifth turns. Its tensor square contains each of $1,3,3',4,5$ once, by taking the square of the character. The antisymmetric character $(\chi(g)^2-\chi(g^2))/2$ contains $3,3'$. The two [orientation algebras](WEAK_TURN.md#how-to-separate-the-two-signs) identify the slow vector with $3$ and the fast vector with $3'$. Each two-level pair splits into a singlet and a vector. The double triplet gives $4+5$. Since $M$ commutes with the rotations, its values on these five spaces are scalars.

| Rotation type | Slow | Fast | Meter amplitude | Order sign |
| --- | --- | --- | ---: | --- |
| $3'$ | singlet | triplet | 0.14484354 | − |
| $3$ | triplet | singlet | 0.14691737 | − |
| $4$ | triplet | triplet | 0.15082728 | + |
| $5$ | triplet | triplet | 0.16514193 | + |
| $1$ | singlet | singlet | 0.17194908 | + |

For the exact calculation let $m_{ab}$ be the compression of the matrix unit between two local patterns on edge $(0,1)$. The untouched stocks force their multisets to agree. The swap compresses to $\sum_{ab}m_{ab}\otimes m_{ba}$. For a rotation $g$ on the line write $D_g$ for its matrix. Projecting by the character and dividing the trace by the dimension gives the value for type $j$,

$$
 \frac1{60}\sum_g \chi_j(g)\sum_{ab}
 \operatorname{tr}(D_g m_{ab})\operatorname{tr}(D_g m_{ba}).
$$

The [integer calculation](test_weak_star.py) counts the possible spectator fillings for each pattern and uses the [pair projector and lift](WEAK_ORBITAL.md#how-to-isolate-the-lines). Reversing the pattern permutes the corresponding pair coordinates. The two triplet numerators are $904846861+6845352\sqrt{10}\pm2945124\sqrt5$ over 6351048000, with plus for $3$. Comparing only one slot leaves both triplets tied with $4$ at $203719/653400$. The independent calculation traces over untouched slots on all 83,160 words and checks both singlet readers directly.

## Finite meter and controls

Use the supplied reflection about $\Pi$. With $W=(2\Pi-I)U$, a meter eigenvalue $a$ gives return amplitude $\cos(j\arccos a)$ after $j$ steps. This follows on the plane spanned by the input and its image under $U$. Superpose $j=0,\ldots,131071$ uniformly, Fourier read the address and retain the return flag. For bin $k$ keep $\cos(2\pi k/131072)$ within 0.0005 of the listed setting. The windows are chosen from the calculated spectrum. The finite calculation keeps leakage from all five spaces. Separate banks stop at the meter and compare the slow and fast singlet flags using $[I-\sum_x S_x\otimes S_x/4]/4$ and the corresponding fast signs.

| Setting | Order arrivals | Minus | Slow singlet fraction | Fast singlet fraction |
| --- | ---: | ---: | ---: | ---: |
| 0.1448 | 604876 | 604770 | 0.999793 | 0.000037 |
| 0.1469 | 609716 | 609444 | 0.000450 | 0.999144 |
| 0.1508 | 804731 | 43 | 0.000039 | 0.000008 |
| Same sources, no meter | 5273141 | 0 | 0.250016 | 0.249992 |
| Turned, no meter | 4954395 | 2443165 | 0.250022 | 0.250002 |
| 0.1469, current recorded | 610320 | 304506 | 0.000447 | 0.999151 |

In the changed evolution dephase the three incoming flux readings at A after the first delivery. This uses the same alphabet, routing and port symmetries. The two histories then have orthogonal records. Their individual probabilities and the total success probability are unchanged, and the two pointer ports are equally likely. The same loss of interference follows if an apparatus retains the first donor's name.

Use seed 79044661258025 and $2^{30}$ prepared pairs per comparison bank. The counters give all retention totals. For each binary fraction from $n$ retained events use radius $\sqrt{\log(256/0.01)/(2n)}+10^{-8}$ for simultaneous 99% sampling coverage over at most 128 rates. For the six minus fractions this is below 0.003. The bounds assume ideal routing, selectors and phase compensation. The comparison separates two kinds of angular antisymmetry at the same local price. Neither a universal statistics sign nor a charged-lepton family follows.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_pair" --verify-public
python -B -W error -m "$pkg.weak_star"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_star.py
```
