# An exchange minus from a mobile neutral pair

Observers **726, 727, 732 and 681** can read a minus sign when two lower stocks exchange. The sign follows a measured, independently switchable parity of one neutral upper and one vacancy. Each individual swap has amplitude $+1$. The odd preparation gives the complete two-position fermionic hopping signs on this junction. The same apparatus with an even preparation gives the opposite exchange fringe. These are [calculated replica readings](signed_fork.py).

## Preparing the same reference for three charge counts

Use [Level 4](FORK.md#which-records-are-original), seed 2026120113 of `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [journal](fork.py) records strict services at 726–732 and 695–692, with the negative result at 732 and 695 respectively. It contains no measurement of the following superpositions.

Write $H,A,B,C$ for 726, 727, 732 and 681. Open the three spokes from H and use two donor contacts from C to 686 and 683. Place colours 1, 2 and 3 along each of the branches 686–674–721–723 and 683–680–724–756. Retain the tail 683–682–693–695–692. These sixteen owners induce exactly that tree. Close its ten exterior contacts for matter and field. Start with doubles at 732 and 692 and vacancies elsewhere except for the colours. The gates, controls and background are supplied.

1. On a new strict comparison at 695–692 read the lower. Exchange to place it at 695 or wait if already there. Route it along the tail to 683. Keep the upper at 692. Both collars and both lower locations succeed.
2. Run the [coherent three-contact loader](FORK_PROBE.md#loading-one-occupied-leaf-coherently) at H, A and B through the selector reading. The upper outcome at H has probability $1/2$ and is a failure for this test. Require the lower at H. Either selector sign has joint probability $1/4$ with this result. The uniform outcome gives $(|U,0\rangle-|0,U\rangle)/\sqrt2$ on A and B, the alternating outcome gives the plus combination. The two charge histories have equal integrated phases at selection. Every later preparation swap carries the same current for the two terms.
3. Move the lower from H via C to 686. This is the blank. For one lower move 683 to C. For two, move C to H and 686 to C. Donor stocks and returns stay within the same apparatus. The odd blank is stationary under the release below, with energy above the symmetric ground level.

## Two comparisons of the sign

With lowers at H and C, each letter below exchanges H with the named neighbor. Compare `AAACBACCCB` against `ACCABCAACB`. Include one c4 step per exchange. The first schedule interchanges both lower origins and the two neutral labels. The second restores all four. Origin tags are used only on calibration copies. The arms have the same directed charge transfers counted per link and the same visit counts at all six charged placements. On this tree every link field is fixed by the downstream charge. Both arms restore the whole field and accrue phase $-739/108$. The control therefore gives minus probability **one for odd, zero for even and one half for a recorded neutral location**. The first schedule repeated twice restores both signs.

A second detector needs no coherent route controller. Release all three spokes together under the [calibrated exchange generator](RELEASE.md) and electric quadratic. Keep other material parked. A and B count a joint lower arrival at exposure 4 in unit-gain clock units. The [independent calculation](test_signed_fork.py) bounds the exponential remainder using integer powers through order 100.

| Spoke gains A, B, C | Odd neutral pair | Even neutral pair |
| --- | ---: | ---: |
| 1, 1, 1 | 0 | 0.34246840 |
| 1/2, 1/2, 1/2 | 0 | 0.02758566 |
| 1/2, 1, 1 | 0.00686541 | 0.16165602 |

At equal A and B gains the Hamiltonian commutes with their transposition. Two lowers at those leaves are even. The odd input therefore gives zero for every exposure. Weakening one contact breaks that cancellation while retaining the exchange sign. At unit gain, 256 independent accepted trials in each parity panel give simultaneous absolute error below 0.11 with probability above 99% by Hoeffding's inequality. This is a sample-size estimate. The [earlier filled junction](../../row_07/filled_junction/README.md) measured how the symmetry of two colours affects the sign.

## Which occupations carry the sign?

For a pair of lower positions $P$, order the two complementary sites by $H,A,B,C$. Use the normalized difference of the two ways to place $U$ and vacancy there. A swap transports these labels and gives the sign of the permutation needed to restore their order. A swap of two lowers gives $+1$, a swap of the two neutral labels gives $-1$. The two six-dimensional parity sectors exhaust all twelve words. The closed loop $HC,AC,AH,AB,HB,BC,HC$ has product $-1$ on the odd sector and $+1$ on the even one. Any phase change per placement cancels telescopically. A reciprocal one-body link phase also cancels since each directed transfer has a reverse.

For a direct check, multiply each odd basis vector by the ordering sign of $(P,P^c)$ times $(-1)^{[H\in P]}$. The ordering sign converts complementary exterior powers to charged exterior powers with a minus for a transposition. The hub factor removes that minus on hops. If $G$ is the weighted adjacency and $d$ its degree matrix, the odd two-charge generator excluding external constants equals the sum on two antisymmetric slots of

$$
h=-(d+G)/2+\operatorname{diag}(0,1/4,1/4,-3/4)
$$

plus the scalar $1+\sum_e J_e$. The check intertwines every column. The odd coincidence equals the squared magnitude of the $AB,HC$ minor of $\exp(-ith)$, including the unequal-gain case.

## Blank, one lower and two lowers

For $k$ lowers on the star the bridge cost is $[n_A+n_B+(k-n_C)^2]/4$, where $n_i$ records a lower. The emptied donors contribute $k/4$ and the fixed colour branches $28/36$. The table subtracts only the latter. The entries are the lowest **visible** energies on the odd preparation with all three gains equal. Parentheses give spectral weights.

| Gain | Blank | One | Two |
| --- | ---: | ---: | ---: |
| 1 | 0.500000 (1) | 0.910606 (0.628) | 1.397348 (0.780) |
| 1/2 | 0.250000 (1) | 0.623367 (0.772) | 1.101846 (0.845) |

Compare release with parking the prepared word at its measured electric cost in two quadratures. For exposure $n/3$ the overlap is $\sum_j w_j\exp[-in(E_j-E_{\rm parked})/3]$. The code returns both flag probabilities and isolates the visible lines by the first exact linear dependence of successive powers of $4H$ on the input. Its roots are four times the visible energies. At unit gain the first and second additions therefore cost 0.410606 and 0.486743. They include donor work and a change of the active sector. The polynomial bounds concern the generator. No experimental precision for a noisy spectral inversion is inferred.

There is a specific obstruction to extending the two-charge formula into a common scalar one-particle band. At fixed lower position the upper can occupy three other sites. Identify these three-component spaces by the actual lower hops from H. A scalar line at every position invariant under the generator must then use the same vector everywhere, since the nonzero intersite blocks are scalar times identity. At leaf $i$ the neutral exchange block at unit gain is $\sum_{j\ne i}(I-S_{ij})/2$ in these coordinates. The A and B blocks have a commutator of rank two with kernel the symmetric vector. The actual signed preparation has zero component sum. Thus the one-charge fiber retains internal records beyond one scalar per address. The experiment realizes a signed two-charge sector on a prepared reference. It supplies neither a universal fermionic occupation rule nor a spatial spin or family identification.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.signed_fork"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_signed_fork.py
~~~
