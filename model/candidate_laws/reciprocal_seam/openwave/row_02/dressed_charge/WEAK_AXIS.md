# Must the moving stock on the scale be charged?

**No. A neutral upper can carry the entire three-position signal while the negative remains in one fixed slot.** On successful interchanges every position, work and spin probability agrees with the charged experiment for a position push. A charge-controlled push separates them. On the neutral track the work and speed responses vanish while every measured spin comparison stays above two.

[Simulation](weak_axis.py) · [Exact interchange and rotation checks](test_weak_axis.py) · [Scale and flags](WEAK_SCALE.md) · [Neutral charge pointer](../charge_echo/README.md)

## Park the negative during the reading

Use the [same two releases and endpoint records](WEAK_SCALE.md#remove-the-endpoint-alternative) on replicas of booking 79044661257994 in `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 holds the reference. T 1553752644 keeps every direction on the received angular line. At 19 neutral exposures H 1553752688 receives one L across slots $(3,2,10)$ with the other moving stocks fixed. The second release lasts 38 exposures. Keep both electrically active.

Supply one additional U at H slot 6 on **both** preparations. This position is isolated through each release. Its electric charge is zero. It changes no field or active exchange, and the extra load is fixed outside the original cuts. During the pause park the release and its prices. The charged comparison leaves U at 6. The neutral comparison interchanges U and L before the scale, then interchanges them again before the second release. H checks only slot 6 at each interchange step, requiring the opposite single by charge and load. A zero charge alone could also indicate vacancy.

Slot 6 neighbours each track position. Use just those three contacts simultaneously for $2\pi/3$ neutral exposures. With the twelve placements of L and U on these four slots put
$$
 G=\sum_{j\in\{3,2,10\}}(I-S_{j6}),\quad z=e^{-it/2}.
$$
The exact test verifies the spectral projectors at integers 0 through 5. Restrict $\exp(-itG/2)$ from U at 6 to L at 6 or conversely. In either direction the three-position map is
$$
 M=sP+d(I-P),\qquad P_{ij}=1/3,\quad
 s=(1-z^4)/4,\qquad d=z(1-z^2)(3z^2+1)/8 .
$$
A single pass filters the column since $|s|^2-|d|^2=-\sin^4(t/2)/4$. After each successful pass apply the position phase $D=\exp(2\pi i X/3)$ with the [relay ruler](WEAK_RELAY.md#the-scale-and-its-work) $X=\operatorname{diag}(-1,0,1)$. The three conjugates of $P$ by the powers of $D$ are orthogonal and sum to identity. Hence
$$
 (DM)^3=sd^2 I,\qquad |sd^2|^2=(3/16)(21/64)^2=1323/65536 .
$$
This is one completed interchange. It retains an arbitrary quantum reference. Halving all three rates at the same duration changes success to $507/65536$. The simulated successes were 32,465,403,411 and 12,441,350,080 from separate banks of $2^{51}$ prepared launches, including midpoint refusals.

The two interchanges cost a factor $(1323/65536)^2$ in arrival probability. Between them only U moves. Every position phase, vacancy exchange and scale pointer acts identically on the two one-single tracks. Inserting the two scalar maps into the [joint probabilities](WEAK_SCALE.md#two-ways-of-reading-the-same-local-exchanges) therefore preserves all conditional spin distributions, including each work or position sign. The scale uses **every entry** after the first interchange regardless of subsequent refusal.

## Which push distinguishes them?

Use the same position pilot on both inputs. For the test push either apply $e^{iqX}$ to the occupied position or apply it only for charge $-3$ thirds. For the latter, shift a neutral three-bit pointer by each slot's charge modulo eight, apply the corresponding phase on residue 5, then undo the shift. Leave slot 6 alone. No charge or position record remains in the pointer. On L both pushes agree. On U the second operation is identity.

| Moving stock and push | Unit gain speed difference | Unit gain work | Unit gain inertia | Half gain inertia |
|---|---:|---:|---:|---:|
| L, charge | .04435 to .04467 | .0035677 to .0035698 | 3.5533 to 3.6049 | 7.0499 to 7.2514 |
| U, position | .04447 to .04456 | .0035684 to .0035688 | 3.5725 to 3.5860 | 7.1313 to 7.1843 |
| U, charge | −.000037 to .000045 | −.00000019 to .00000013 | Unresolved | Unresolved |

Use the [work and speed inversion](WEAK_SCALE.md#recover-the-response-from-work-and-speed-alone) at .16, with units of exchange exposures per squared slot. The .11 push gives 3.5696 to 3.5894 for U by position at unit gain. With the same settings and spin axes as the scale, the smallest CHSH lower bounds across both gains and all 100 sign groups per comparison are 2.0873, 2.0769 and 2.1737 respectively. The neutral position comparison gives 1,238,406 and 989,934 arrivals at zero push in the two unit-gain work groups.

## Can H rotate a spin independently of position?

A qubit carried by these three positions cannot have the same position law on every direction. For any isometric two-column encoding $V$ the three slot effects $V^\dagger|j\rangle\langle j|V$ have rank at most one. Their traces sum to two. At least one slot distinguishes two orthogonal inputs by probability difference at least $2/3$. The first two columns of the normalized three-point Fourier matrix attain that bound for every slot.

On separate copies R reads plus along normalized $(-3,6,1)$ or $(4,-5,-3)$ and H reads the moving position before pushing. We chose the two directions using the calculated launch columns. For the respective settings the conditional probabilities of slot 3 are .88494 to .88496 and .00119 to .00121 with L, and .88493 to .88497 and .00117 to .00123 with U. These are two reference selections, with no assumption that they prepare orthogonal inputs.

There is also a geometric control on L. Turn H's stocks by a proper port permutation about 6 using internal exchanges, with other prices parked. Keep the track fixed and read just membership in the track. The five rotations give one identity and the two partial shifts in each direction by one or two steps on $(3,2,10)$. Each one-step turn loses one end slot. On any two-column encoding the loss effects have rank at most one and their traces sum to at least one, since the centre holds at most one unit of trace. Thus at least one turn has an acceptance variation of at least $1/2$ between input directions.

Each two-step turn passes just one position. Even without registering which position, the reference and the surviving word factor. No later scale or arrival selection acting only on that word can recover a CHSH score above two. For both turns and both zero-push work signs all four simulated score intervals lie between −.981 and −.393. This tests rotation into a **fixed** three-slot aperture. Turning the apparatus with the stock or providing additional internal directions changes the test.

## Replay and scope

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_axis`. Seed 79044661258127 uses $2^{51}$ trials per calibration and separate slot bank, $2^{62}$ per charged or turned joint setting and 2,048 such blocks per neutral joint setting. The receipt includes missed midpoints, interchange refusals, scale signs, failed arrivals and all setting and sign counts. Use the [scale radii and derivative remainder](WEAK_SCALE.md#replay-and-uncertainty), and binary radius $\sqrt{\log(8192/.01)/(2n)}$ for each of the separate slot fractions. Fewer than 4,096 means give simultaneous 99% counting coverage conditional on the pilot and calculated probabilities.

The additional stock, contacts, phase controls and checks are supplied. Their work lies outside the isolated scale. The experiment distinguishes a mobile negative from a parked negative but shows why the position scale and terminal correlations alone cannot do so. It leaves intrinsic spacetime spin, exchange statistics, family identity and a free rest mass open.
