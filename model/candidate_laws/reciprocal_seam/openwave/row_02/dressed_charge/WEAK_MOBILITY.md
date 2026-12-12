# Can the whole charged angular tag move between three chambers?

**Yes, with a coherent address control and repeated checks of the occupied line and the blanks.** H starts with the charged tag. A and B have identical stationary singlets. After two contacts along the path, repeated in a common programme, the simulated probability of B receiving the original tag and H and A recovering their blanks is **0.999348 to 0.999366** per successful launch. Every refusal counts. The transfer preserves all four angular amplitudes, including correlations with a retained reference. The same exposure with just one final check gives exactly zero at B.

[Work, clock and position counters](weak_mobility.py) · [Integer and propagation checks](test_weak_mobility.py) · [Selected line](WEAK_ANGULAR.md) · [One-contact comparison](WEAK_CROSSING.md)

## Three positions and their electric readings

Use opening 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. In increasing position order H 1553752688, A 1553752664 and B 1553752667 use HA ports 3,0 and AB ports 8,10. The [contact check](orbital_passage.py) and [aperture](open_recoil.py) supply the links. The loading, fields, clocks, shutters and coherent controls below are replica settings. Hold faces, further repairs and outside contacts parked.

Each chamber starts with five V, five D, one U and one L in the [stationary slow singlet](WEAK_PAIR.md#a-lowest-singlet). For the twelve unit slow bearings $v_i$ choose $u_i=v_i\cdot v_0/2$. For U at $i$, L at $j$, the amplitude on each of the 252 remaining fillings is $(u_j-u_i)/\sqrt{24\cdot252}$. Call this blank $R$. It costs $(5-\sqrt5)/2$ internally. One can select it from the uniform fillings with U at the antipode of 0 and L at 0 by the slow singlet test, with probability $1/24$. Start the reported trials with the three blanks already prepared.

Supply twelve colour thirds each at 1553752691, 1553752996, 1553752666 and 1553752665. E 1553752644 holds nine and a double at port 8. Use equal numbers of each colour per owner. The following table gives oriented opening fluxes in thirds, with opposite reciprocal readings. Other links read zero.

| Route | Flux on each segment |
|---|---:|
| 1553752691 to H | 12 |
| E to H | 9/2 |
| E through 1553752968 and 1553753016 to 1553752996 | 3/2 |
| 1553752996 to A | 18 |
| 1553752666 to B | 12 |
| 1553752665 to B | 15/2 |
| 1553752665 through 1553752998 and 1553752999 to 1553752996 | 9/2 |
| H through A to B | −3/2 |

Run one strict service on E–H, retaining the positive contrast, both coins and U at E, L at H port 10. Select the lower weak doublet at $5-\sqrt{10}/2$ in rotation type four with uniform spectators. This charged space $C$ has five D, four V, one U and two L. It adds one load and one negative charge over $R$. The other degenerate copies are excluded by this selection. The E–H flux increases by three, costing one unit at the squared flux calibration $E^2/36$. The code checks every divergence. The HA, AB flux pairs for the three possible positions of $C$ are
$$
 (-3/2,-3/2),\quad (3/2,-3/2),\quad (3/2,3/2).
$$
A transfer of L into V writes exactly the required change. The three electric prices agree. So do the sums of internal prices, since every placement has one $C$ and two $R$. The same cancellation holds for any constant per load. No cost of rearranging unobserved spectators enters the translation frequency on this subspace.

## One contact in a superposition of directions

Each end presents a chosen port by a proper rotation, exchanges the two labels with the signed link write and undoes the rotations. Use [the same routing](WEAK_EXCHANGE.md) with matched path phases. Both port addresses are coherent. The input and tested output have the same amplitudes $\sqrt{G_{ij}}$ on addresses $i,j$, so the accepted swap is the weighted sum with coefficients $G_{ij}$.

Let $f_i$ be the four-component column after replacing V by L at $i$ in $R$ and projecting onto $C$, including the vacancy cost. The [integer check](test_weak_mobility.py) forms the columns by the pair projector and the minority map $Z$. Relative to the two-single calculation there is a factor $1/\sqrt2$ because 126 of 252 fillings remain. Put
$$
 p=\frac{11}{384}\left(1+\frac{7\sqrt2}{10}\right).
$$
The polar columns at 0 and its antipode vanish. Antipodal columns agree. On the cyclic five neighbours of 0 the matrix $X$ with columns $f_i$ obeys
$$
 X^\dagger X=(8p/5)P_1+(2p/5)P_2 ,
$$
where $P_j$ projects onto Fourier bins $\pm j$ of the pentagon. In particular $\|f_{10}\|^2=4p/5$. The strict launch succeeds with probability $2p/5=0.0228015\ldots$ per triple of blanks. The incoming angular direction is $f_{10}/\|f_{10}\|$.

Assign each nonpolar port to itself or its antipode on that pentagon. On the resulting five addresses use $D=P_1/2+2P_2$, a circulant with diagonal 1, nearest value $-(5+3\sqrt5)/20$ and next value $(-5+3\sqrt5)/20$. Extend by the antipodal rule, setting the polar rows and columns to zero. Set $G_{ij}=(1+\gamma D_{ij})/144$ with $\gamma=1$ normally. These are probabilities since $D$ has zero row and column sums and $0\le\gamma\le1$.

Only L into V restores both selected inventories on a crossing. Thus the whole transfer matrix is
$$
 \sum_{ij} G_{ij} f_i f_j^\dagger = (4\gamma/144) X D X^\dagger
 =(\gamma p/45) I_4 .
$$
No change of place requires equal labels at the two presented ports. At every nonpolar port the four marginal probabilities of $R$ agree across directions. The $D$ term consequently gives zero on the stationary blocks. The uniform term gives the dot product of the inventory counts divided by 144. This is $48/144$ for $C,R$ and $52/144$ for $R,R$, independent of the angular vector. The tests also contract the full 33,264 blank and 83,160 charged words directly.

## Turning work into a prediction of arrival

Use one controlled reflection $S$. Its address chooses the HA contact or the AB contact with weight $72/145$ each. The remaining $1/145$ takes a phase $-(-1)^{n_A}$, where $n_A$ counts **both** L and D at A. This phase is plus for the charged chamber at A and minus otherwise. It corrects the difference between one and two incident charged contacts. It is an added control.

At each check return the control to its initial vector. At each chamber test membership in the direct sum of $R$ and $C$ without recording which. The total load forces exactly one charged chamber. With only HA and AB able to write flux, their two readings follow from the three local charges. In this accepted space the compression of $S$ is
$$
 M=\left[\frac{49}{145}I_3+\gamma J
 \begin{pmatrix}0&1&0\\1&0&1\\0&1&0\end{pmatrix}\right]\otimes I_4 ,
 \qquad J=\frac{72}{145}\frac{p}{45}.
$$
For example the middle diagonal is $(72\cdot2/3+1)/145$, the end diagonal $(72(1/3+13/36)-1)/145$. The scalar angular action allows any superposition on the selected copy. Internal exchanges may remain parked or take identical exposures on the accepted placements between checks.

Measure the odd flag of $S$ on separate copies. Its mean reads $K=(I-M)/2$ in unit exchange exposures. A coherent phase on this flag followed by undoing the flag implements the short controlled exposure. The dimer calibration equates this programmed phase to the phase on an odd neutral exchange against its even reference. The clock counts accumulated comparison exposure. Routing, resets and filtering can require additional hardware time.

For a separate work and current test prepare the centre packet $(1,\sqrt2 e^{ik},e^{2ik})/2$ with the same tag. Whole-chamber swaps as in the [crossing preparation](WEAK_CROSSING.md#reading-the-current-without-selecting-arrivals) may supply these copies. No such swap is used in the subsequent propagation or the localized H-to-B test. Take $X_{\rm pos}=0,1,2$ from the three receiver flags. At full gain,
$$
 W(k)=\langle K\rangle_k-\langle K\rangle_0=\mu(1-\cos k),\qquad
 \langle i[K,X_{\rm pos}]\rangle_k=\mu\sin k,\qquad
 \mu=J/\sqrt2 .
$$
Thus the two odd probabilities at $\pi,0$ measure twice the positive centre mobility. They give **0.00043655 to 0.00045304** in this contact and clock calibration. The prediction below uses this measured interval. The clock setting was chosen using the design value $\mu$, so the target exposure itself is supplied.

## Finite checks and controls

For $N=2^{34}$ checks at total exposure $t$, each accepted interval has matrix
$$
 e^{-i\delta/2}\big[\cos(\delta/2)I+i\sin(\delta/2)M\big],
 \qquad \delta=t/N .
$$
This follows from $S^2=I$ before compression. The replay raises this matrix to its full power, retaining missing norm as refusal. For each eigenvalue $m$ of $M$ the bracket averages $e^{\pm i\delta/2}$ with weights $(1\pm m)/2$. The error from $e^{im\delta/2}$ is at most $(1-m^2)\delta^2/8$ by the second-order remainder about the mean. Telescoping contractions bounds the error from $e^{-itK}$ by $t^2/(8N)$ in norm.

Set the nominal duration to $\pi/\mu$. Compare groups of $2^{20}$ identical short phases on the neutral dimer, on the first rising sine arc. The measured total duration is 7063.290 to 7063.381. The ideal H-to-B amplitude has magnitude $\sin^2(\mu t/2)$. Minimize over the measured phase interval, subtract the norm bound and square. This predicts **at least 0.99757** joint success given launch, before reading any arrival.

| Programme | H | A | B | Refusal |
|---|---:|---:|---:|---:|
| Localized at H | 0 | 0 | .999357 | .000643 |
| Half address contrast | .249839 | .499678 | .249840 | .000643 |
| Uniform addresses | .999357 | 0 | 0 | .000643 |
| Omit parity correction | .987530 | .001264 | .010567 | .000638 |
| Keep only the last check | .785973 | <.000001 | 0 | .214027 |
| Packet $k=-\pi/2$, half duration | .999679 | 0 | 0 | .000321 |
| Packet $k=0$, half duration | .249920 | .499840 | .249919 | .000321 |
| Packet $k=\pi/2$, half duration | 0 | 0 | .999678 | .000322 |

The half-duration banks use half as many checks. Skipping the intermediate tests keeps one coherent control throughout. The final compression is linear in $I,M$ and has no H-to-B amplitude. This control distinguishes the monitored walk from a single uninterrupted exposure. Uniform addressing cancels the transfer although it retains the same physical contacts.

Seed 79044661258034 starts $2^{42}$ simulated attempts per bank. Each bank keeps the launch count and all H, A, B, wrong-tag and refused totals. The wrong-tag count is zero throughout. The first bank has 100,282,171,773 successful launches. Conditional on $n$ copies reaching a setting the simultaneous 99% binary radius is $\sqrt{\log(8192/.01)/(2n)}+10^{-9}$, below .0000083 for each arrival frequency. Propagate the dimer interval through the rising inverse sine. These bounds cover counting uncertainty on ideal instruments. They omit systematic phase and repeated-filter errors.

This is finite translation of the tag relative to one stationary medium with active controls. The energy comparison of the [first-change test](../../row_13/first_change/README.md) would require a separate commutation proof for the complete field on its active faces. The [unrestricted neutral band](../../row_26/vacuum_release/retarded/dispersion/recoil/NOTE.md) likewise uses a different release. Neither autonomous propagation nor a free mass or calibrated physical length follows from the three positions.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_mobility
python -B -W error -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_mobility.py
~~~
