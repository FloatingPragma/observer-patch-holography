# Can a wave reader detect the entropy change?

[Hinge Votes](README.md) · [Plan and follow-up](CROSS_PLAN.md) · [Four preparations](STOCK.md) · [Reader](crossing.py) · [Records](crossing.json) · [Checks](test_crossing.py)

**Home 5 can predict an entropy variation of home 15 using two columns of its own wave.** It needs no reference wave or opening signs. The comparison holds for a particular transfer of probability among four preparations, for every legal signing on this chart. Two other placements give the same alarm. Identifying a source from one alarm remains open. The final law remains open.

## 2a · What the wave can tell a receiver

Keep the [fixed total and sites](STOCK.md) $a,b,c,d=14,56,24,23$ on Level 2. Add probability $t$ to each of $ab,cd$ and subtract it from each of $ad,bc$ at a fixed signing. Leave other placements unchanged. We also consider the same change made at every signing with the signing weights held fixed. For an outcome $f$ write

$$
\delta f=f_{ab}+f_{cd}-f_{ad}-f_{bc}.
$$

Its mean changes by $t\,\delta f$. Every individual journal through version four has the same distribution in the two pairs of preparations. Each column arriving at version five comes from one such journal. Its distribution therefore stays fixed too. This holds for every receiver, including after rounding. Thus $\delta f=0$ for every sum of separate column readings, including the total incoming square. A comparison of columns can change.

### Predicting the fourth reading

Use pilots 14170982 and 14170992 for two fresh signings. Read all nine wave words $x$ at version five at each of the eight [previously identified homes](STOCK.md). For each signing make the prediction before running $ab$.

$$
x_{ab}=x_{ad}+x_{bc}-x_{cd}.
$$

For each column the unordered pair of answers on $ab,cd$ equals the pair on $ad,bc$. In particular at least one of the two differences from $cd$ vanishes there. The two full difference vectors have disjoint support. The squared departure from $cd$ at $ab$ is the sum of the two separate squared departures. Report one when the measured departure squared exceeds both calibration values. This measures a coincidence if both changes are resolvable.

All 144 withheld words matched at each precision. All sixteen calibrated tests gave $\delta f=1$ at 16 and 8 fractional bits. The smallest excess over threshold at 8 bits was one squared bin. At integer resolution all responses vanished. Reusing the first calibration on the second signing also gave zero at all eight homes even with the full executed words. The fitted threshold does not transfer.

## 1 and 2a · Removing the calibration at home 5

Take just incoming slots 1 and 2 at version five. Round each of the three words per slot to 48 fractional bits. Report $F=1$ if **both** columns have unequal entries, zero otherwise.

| Mark | Routes reaching home 5 by this version | Last incoming slots |
|---|---:|---|
| 14 | 1 | 1 |
| 56 | 4 | Three through 0 and one through 2 |
| 24 or 23 | 0 | None |

All listed arrivals are six contacts from an incident home. The first reception has version zero. For each tested slot there is a unique first approach from its designated mark. Any additional approach to an intermediate point early enough to affect the first front would extend to another such route in that slot. The [path check](test_crossing.py) uses the supplied contact chart.

In the absence of an arriving mark, the three corner words on a lane are equal. The routing permutes them and multiplies by a common sign. The reflection applies the same coefficients to the three corners. These facts preserve equality, including rounding. On the first affected lane the exceptional magnitude is three instead of two. At each subsequent first arrival along the unique approach all other inputs and both retained lanes still have equal corner entries. The [reflection](README.md) sends the spread $w$ onward as

$$
w'=\frac{2w}{3+2s^2},\qquad s=\frac{\text{local square}}{\text{launch square}} .
$$

This argument needs no periodic background. The incident homes of the two marks are disjoint in each preparation. Hence the launch square at one home lies between 60 and 75. At distance $j$ along the approach all contributions to the local input come from a neighbourhood of radius $j$. Its square is bounded by the initial square there. To see this, expand the region backwards one contact per reception. Routing takes a subset of the preceding outputs and reflection preserves the square locally. The graph has degree three, so the region starts with at most $3\cdot 2^j-2$ homes. Consequently

$$
w_6\ \ge\ \prod_{j=1}^5\frac{2}{3+2[75(3\cdot2^j-2)/60]^2}
\ >\ 6.9\cdot10^{-15}.
$$

After subtracting twice the [128-bit execution error](../hinge_ratio/PATCH.md) this still exceeds a whole $2^{-48}$ bin. The test uses an exact rational bound. Thus for any legal signing the detector gives $0,0,0,1$ on $cd,ad,bc,ab$ respectively. It follows that $\delta F=1$.

The two earlier signings and the fresh pilot 14171002 gave these answers even with eight fractional bits. The proof uses 48. Reversing the two slots preserves the answer. Using slots 0 and 2 on the fresh release gave $0,0,1,1$, so $\delta F=0$. Replacing corner 56 by 125 also raises the original alarm because it has one approach through slot 2. Even the pair 20 and 23 raised it on that release. A changed background population could imitate the signal.

## 2b · From the signal at one home to the entropy at another

Let $v_j$ be one if the receiving home can read corner $j$ in its complete prefix through version five and zero otherwise. Let $u$ count hidden sixfold corners. At the [full reference](WEIGHTS.md) the entropy derivative equals the negative derivative of the mean log exterior count. For a pair $ij$ the number of exterior mask choices is $\binom{u}{2-v_i-v_j}$. The number of sign choices cancels. Taking the four log counts gives

$$
\frac{d S}{dt}=(v_a-v_c)(v_b-v_d)\ln\frac{2u}{u-1}.
$$

These entropies use nats. Before running the withheld placement, the reader predicts the following coefficients from the chart. The check compares the exponential of each prediction with a ratio of integer completion counts from the delivered marks at **all 320 homes**.

| Receiver | Entropy derivative |
|---|---|
| 2, 5, 33, 34 | $\ln(109/54)$ |
| 13, 14 | $\ln(107/53)$ |
| 15, 35 | $\ln(216/107)$ |
| Remaining 312 | Zero |

In particular the wave event at home 5 and the [exterior coincidence](STOCK.md) of homes 53 and 129 both change in probability by $t$. Writing $p_5$ for the alarm probability, we get $\dot S_{15}=\ln(216/107)\,\dot p_5$ for this variation. The result uses repeated preparations and the declared transfer. It is independent of the calibration failure above. A single measured frequency without the comparison does not fix the transfer. No inference of physical stress, area or proper time follows yet.

## Replay

Each hash covers a full [native release](INTERFACE.md#replay) in the order $cd,ad,bc,ab$, followed on the last signing by the two alternative placements. The [independent replay](kernel.py) checks every wave through version five. Instrument settings and all placements here belong to Hinge Votes in OPH.

~~~sh
python -m model.candidate_laws.hinge_votes.crossing
python -m pytest -q model/candidate_laws/hinge_votes/test_crossing.py
~~~
