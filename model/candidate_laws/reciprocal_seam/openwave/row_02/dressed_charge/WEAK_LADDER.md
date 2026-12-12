# Can another service distinguish the charged copies at one price?

**Yes.** On the [weighed line](WEAK_ZERO.md) the two five-double preparations have precisely the same charge, load, weak weight, angular response and internal exchange price. A coherent conversion at A has probability **zero** on the measured service copy and **1/484** on the other. The difference survives changing the angular input. It disappears when the apparatus keeps the slot addresses. Including the other inventories at the same charge and load gives five copies in two sequences of conversions. Two copies give zero. This comparison alone cannot name the electron.

[Instrument and simulated counts](weak_ladder.py) · [Integer and whole-word checks](test_weak_ladder.py) · [Two copies at fixed inventory](WEAK_ANGULAR.md#what-the-two-copies-measure) · [Tests of charged-lepton names](../../../particles/standard_model/LEPTONS.md)

## A current that returns to zero

Use the [zero-blank preparation](WEAK_ZERO.md#four-observers) on replicas of `20261203-electric-seams-v1/level202-r7904`, footprint 79044661257994, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep its balanced supports. A 1553752664 uses port 0 against H 1553752688 port 3 for the added lower. For the conversion A uses port 8 against B 1553752667 port 10. Present one of B's spare vacancies there by an internal exchange. Restore the chart afterwards. The archive supplies the contacts. Staging, the coherent address registers, spectral and inventory tests and compensation of routing phases are supplied here. Park faces, the untested services and the dwell. Keep the two electric histories coherent until their fields agree again.

Choose an ordered pair $i,j$ of distinct A positions in a uniform superposition over all 132 possibilities.

1. Swap $j$ across the bridge with B's reserve. Present $i$ to the same bridge. Retain the strict D,V service, including both coin values.
2. Swap the resulting B slot back into $j$. Undo all internal routing. Compare the output address register with the uniform input. Keep the common success flag.

On success $j$ was V. In the U,L order the [signed service](../../../electric.py) changes the bridge from $-6$ to $-3$ electric thirds. The return restores $-6$. In the L,U order the field stays at $-6$. The amplitudes are $+1/2,-1/2$ per coin. No sign is set by the controller. With the common coin factored out the accepted operator is $Q/(132\sqrt2)$, where

$$
 Q=\sum_{i\ne j} (|U_i L_j\rangle-|L_i U_j\rangle)\langle D_i V_j|.
$$

This operator commutes with every position permutation. It also intertwines weak rotations because D,V and the created antisymmetric weak pair are singlets. The conversion therefore preserves the full angular amplitude and the internal price on any transmitting copy. Retaining individual sharp addresses or measuring the intermediate field would implement different tests.

## How many copies can A resolve?

Stay on the four weak labels V,U,L,D. Against the zero blank take load increment one and charge increment $-e$. At $d$ doubles the counts are $(d-1,6-d,7-d,d)$, with $1\le d\le6$. Select a weak doublet, the four-dimensional proper rotation type, all-pair exchange sum 22 and internal price $5-\sqrt{10}/2$ at unit gain. The [pair calculation](WEAK_ORBITAL.md#how-to-isolate-the-lines) gives one four-dimensional space at this price on unordered pairs. Its symmetric amplitudes $w_{ij}$ have zero diagonal and zero row sums.

For two letters $X,Y$ let $[XY]$ sum $w_{ij}$ over unordered positions with those letters. The following table gives amplitudes per word, including its spectator assignment. The spectator reading sums $I-S_{ij}$ over unordered pairs of D or V positions only. It can be measured by a coherent test of the sum with a guard on both positions, leaving the location of every single unread. It is an additional detector, excluded from the dwell price.

| Copy | $d$ | Spectator reading | Amplitude |
| --- | ---: | ---: | --- |
| $G$ | 6 | 11 | $[DL]$ |
| $J$ | 6 | 20 | $9[DD]+5G$ |
| $S$ | 5 | 0 | $2[LL]-[UL]$ |
| $T$ | 5 | 9 | $9(2[UD]-[LD])-5S$ |
| $R$ | 4 | 0 | $36(3[UU]-[UL]+[LL])$ |

Here $S$ is the measured service copy. One can verify the spectator readings by exchanging each D with every V. For instance at six doubles the spectator operator takes $[DD]$ to $20[DD]+5G$ and takes $G$ to $11G$. All five amplitudes have zero total weak lowering. The tests check both statements by integer sums.

### Why the list is exhaustive on this selection

Filter the functions of an inventory word by how many positions they inspect. Functions of at most eight positions span the space because one label occurs at least four times and a sharp word is fixed by the positions of all remaining labels. For a function on $k$ specified positions, work modulo the functions on fewer. Transposing one specified position with every exterior position contributes $(12-k+1)I$ to the all-pair sum in this quotient. Indeed summing the substituted letter over the whole inventory drops dependence on the original letter. Removing the other specified positions also gives lower-order functions, while removing the position itself subtracts the original function. Thus the quotient action is

$$
 k(13-k)I+\sum_{i<j\ \mathrm{inside}}(I-S_{ij}).
$$

The inside sum is positive on the formal space of $k$-position functions and the evaluation on words is an intertwining quotient. For $3\le k\le8$ the first term already exceeds 22. Constants and one-position functions give 0 and 12. At $k=2$ only symmetric samples can give 22. Subtracting the constant and one-position terms leaves precisely the zero-row-sum pair coefficients.

Use the test vector $w_{02}=w_{13}=1$, $w_{03}=w_{12}=-1$ with other pairs zero. A combination of the label patterns vanishes as a map on all pair coefficients exactly when it vanishes on this vector. To see this, the inner product of any two such maps is an invariant form on pair coefficients. Its entries depend only on whether two pairs coincide, meet once or are disjoint. On zero-row-sum coefficients all three matrices act by scalars, by summing the incident pairs and then all pairs. Thus a zero squared norm on this vector implies vanishing throughout.

The [exact rank test](test_weak_ladder.py) evaluates every label pattern on all permissible assignments of the four positions. Subtract the corresponding multiplicity at weak weight $-3/2$ from that at $-1/2$. Every higher weak multiplet supplies both weights. For $d=1,\ldots,6$ the differences are $0,0,0,1,2,2$. This proves exhaustion on the chosen price and selectors.

## Predicting the next conversion

For an output word, sum over its choices of U and L. Take the incident amplitude with those positions replaced by D,V and subtract the amplitude for V,D. For example $QG=[UL]-2[LL]$ on the three-single words. The spectator terms cancel. The integer calculation sums over the eight untouched positions by multinomial counts. It gives

$$
 QG=-S,\qquad QS=0,\qquad QJ=T,\qquad QT=R,\qquad QR=0.
$$

On the test vector the squared norms in table order are 1008, 110880, 33264, 6652800 and 479001600. The invariant form argument extends their ratios to every angular input, including a retained reference. The squared strengths for normalized inputs are therefore 33, 60, 0, 72 and 0, before dividing by $2\cdot132^2$.

### Launching both sequences

To obtain $G$ and $J$, start with the same six-double blank at A and run only the service against H. Present all twelve logical positions coherently, retain L at A and return the address to the uniform flag. Each final word determines one successful position. Including the vacancy cost and both coins gives squared amplitude $1/(2\cdot12^2\cdot924)$ per word. Select D at positions 0 and 1 together without identifying the single. This extra reading supplies the pair dependence missing from the [uniform single-service control](WEAK_ZERO.md#clock-comparison-and-control).

The D,D amplitude on the projected pair space is $(J-5G)/9$. Select the spectator readings 11 or 20. With $p_{01}$ the 01 diagonal of the lower pair projector, the preparation probabilities are

$$
 \frac{p_{01}}{2\cdot12^2\cdot924}\left(\frac{700}{9},\frac{3080}{9}\right)
 =(0.0000379700,\ 0.0001670682).
$$

The test also builds both columns on all 5,544 six-double words. Use the $J$ branch and the next one or two accepted conversions to prepare $T$ or $R$. Their total probabilities are $2.87652\times10^{-7}$ and $5.94322\times10^{-10}$. For $S$ use the original three-service preparation with probability $0.00005859135$. A separate bank reaches the same copy through $G$, with 2,590,902,009 successes from 2,736,028,706,269 prepared $G$ inputs. The routes can leave different angular vectors and different records at the peers.

### Neutral comparison

On separate copies exchange one of A's twelve positions with H's retained U. Superpose the choices uniformly, keep H's L and return the address to the uniform flag. The A reading on AH goes from $-9$ to $-6$. The amplitude is total weak raising divided by twelve. On a lower doublet it gives the partner at unit norm before that division. Explicitly it interchanges U and L on the whole word with common sign $(-1)^{6-d}$, checked by summing the single-slot transitions. All five probabilities are $1/144$ and the partner retains both $d$ and the spectator reading. This supplies a neutral reaction at a known contact with a supplied donor.

## Counts and controls

The changed evolution dephases the intermediate electric current at B after the strict service on the tested conversion. It keeps both orders, all stock labels, routing and port symmetries. If $X,Y$ are the two sums entering $Q=X-Y$, the numerator on a normalized input becomes $\|Xv\|^2+\|Yv\|^2$. A separate control retains a copy of the ordered addresses. Exactly $d(d-1)$ choices meet D,V on each sharp word. Each then contributes one unit of service probability before the uniform address factors, giving $d(d-1)/132^2$. Neither control resolves the intermediate label during source preparation.

| Copy | Coherent conversion | Intermediate current copied | Addresses copied | Neutral comparison |
| --- | ---: | ---: | ---: | ---: |
| $G$ | 0.0009469 | 0.0017250 | 0.0017218 | 0.0069445 |
| $J$ | 0.0017218 | 0.0031247 | 0.0017217 | 0.0069444 |
| $S$ | 0 | 0.0021256 | 0.0011478 | 0.0069445 |
| $T$ | 0.0020659 | 0.0039963 | 0.0011480 | 0.0069438 |
| $R$ | 0 | 0.0034388 | 0.0006893 | 0.0069356 |

Use seed 79044661258033 and $2^{56}$ simulated starts per bank. Each bank counts source refusals and all conversion outcomes as success or failure. The entries condition on the $n$ prepared inputs. Use $\sqrt{\log(128/0.01)/(2n)}+10^{-10}$ for simultaneous 99% sampling coverage over at most 64 binary rates. The radii are below 0.000016 for the first four rows and 0.000333 for the last. The exact zeros follow from the amplitude calculation. The bounds omit preparation and phase errors.

These readings distinguish copies independently of the orientation signs. The [rank-three port band](../../../../../../Lean/Screen/A5FamilyBand.lean) requires a physical attachment to matter. The three successive copies $J,T,R$ here have equal internal prices, and a supplied service can move between them. Vanishing response to that service does not establish stability under free release. The [particle identification test](../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex) asks for a stable light spin-half line and independent mass or reaction evidence distinguishing heavier families on the same carrier.

```sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weak_ladder"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_weak_ladder.py
```
