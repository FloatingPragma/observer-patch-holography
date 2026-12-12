# One source, a return signal and a growing record

**A single monitored source gives an exactly linear conditional history entropy on a calibrated material clock.** No supply of new sources is required during a history. With the same charge locations on every opening alternative, increasing the work by 0.686765 raises this entropy by 21.62675 nats at 42 face pitches and 28.32074 at 55. The extra uncertainty is produced by alternating two measurements. Repeating either measurement alone gives zero growth.

This is a commissioned instrument on the [isolated source](../../../clock_pair/shield/band/NOTE.md). It tests the radial dependence missing from a [single parity record](../ENTROPY.md). The [executable](monitor.py) predicts ensemble means from the regular chart and the calibrated c5 overlap. [All recorded probabilities and contrasts](readings.json) · [Tests](test_monitor.py)

## What the three observers do

Use [the shield's local indices](../../../clock_pair/shield/kinetic.py). Owner 1 is common to contacts 0–1 and 1–8. The two owners of the queried contact report its even or odd dressed exchange parity. Count a shared outcome once. Keep the entire string in order. The reader uses the two spectral projectors and copies only the sign. No unobserved pointer records the stock location, colour or link history. The free field and other contacts stay parked throughout the material instrument.

Every opening word has one lower on 0 or 1 and two colours on the remaining sites of this triplet. Use the three colour-uniform stationary modes and their mixtures. For each outside assignment, exchanging the two colour labels at fixed lower position preserves both amplitude and electric dressing. The minimum depends only on charges and every alternative has the same transverse vacuum. The replay checks the colour partners of all 90 words. A sharp measurement distinguishing the two colours would change the preparation.

Let $S,T$ denote the two dressed swaps in the stated order. On this two-edge tree the final lower location determines both net writes, even if a history leaves the 90 words. With both edges oriented along the path, moving the lower right writes $+4$ on the traversed edge and going back undoes it. Thus each of the three locations can be described relative to the electric record at the first. In this description $S,T$ simply permute the lower's three possible locations. For instance, in electric Fourier coordinates $k,l$ the three relative factors are $1,e^{4ik},e^{4i(k+l)}$. The [tests](test_monitor.py) apply the actual swaps to distinct and identical colours with both links retained. The reduction traces the initial unread electric records **after** this change of basis. It includes the single-hop visibility $F$ in the opening coherence.

The symmetric line $(1,1,1)/\sqrt3$ always answers even. In the perpendicular plane the odd lines of $S,T$ have unit vectors $(1,-1,0)/\sqrt2,(0,1,-1)/\sqrt2$. Thus, in that plane, alternating parity readings give the same sign with probability $1/4$ and switch with probability $3/4$ after every report. The [signed work](../NOTE.md) $D$ gives $\langle S\rangle=-D$. Write $p=(1+D)/2$ for the first odd probability, $e=1-p$ and $h(x)=-x\log x-(1-x)\log(1-x)$. The initial weight of the symmetric line is $u=(1+\langle S\rangle)/3=2e/3$, since the lower is absent from 8. Put $w=1-u=(2+D)/3$.

## Reading which sector contributes

First measure $S$. Before measuring $T$, apply the two partial exchanges
$$
 U=\exp(itP_S)\exp(-itP_T),\qquad
 P_X=(1-X)/2,\qquad \cos t=1/3 .
$$
The right factor acts first. Exposures $t$ and $2\pi-t$ implement the two operations. This is a fixed preparation of the reader, independent of range and source. The [exact matrix check](test_monitor.py) gives $(1-P_T)U(1-P_S)$ equal to the symmetric projector and $P_TUP_S=0$. The two signs, in order even-even, even-odd, odd-even and odd-odd, have probabilities
$$
 (u,e/3,p,0).
$$
Thus the initial two signs identify the sector without discarding any outcome. Continue alternating $S,T$ starting with $S$. Each step uses the **same three stocks**. For the next $n$ reports the conditional Shannon entropy, averaged over every prefix, is
$$
 S_n=H(\text{next }n\text{ signs}\mid\text{initial two signs})=n w h(1/4).
$$
The entropy of the complete string also includes $H_0=h(p)+e h(1/3)$. Conditioning means starting the entropy account after those recorded signs. It gives $S_0=0$ exactly and leaves the total cost of acquiring the prefix visible.

**Control without the extra pulses.** Read $S$ first, then $n$ alternating contacts starting with $T$. The symmetric sector is hidden only on the all-even string. Its probability is $e(2+4^{-n})/3$, including a fraction $4^{-n}/(2+4^{-n})$ from the plane. Hence the ordinary history entropy is
$$
 H_0+S_n-\frac{e(2+4^{-n})}{3}h\left(\frac{4^{-n}}{2+4^{-n}}\right).
$$
The two histories have the same limiting rate. For example, on the low mode the ordinary entropy at $n=0,1,2,8$ is 0.535039, 1.097374, 1.499890 and 3.206245 nats. The executable sums every word through eight further measurements for both protocols. A repeated reading of $S$ without changing contacts gives just $h(p)$ at any length.

## What fixes the stopping record?

On a **separate calibration copy** owner 1 sends a vacancy along an open rail of upper singles and records the first return. At range $R$ the rail has $2R$ edges starting at $(1,1)$ in the shield's third-pitch coordinates. Its sites alternate $(1+3j,1)$ and $(2+3j,2)$, ending at $(1+3R,1)$. Thus the endpoints differ by $R$ face pitches along the survey axis. In each material layer expose a disjoint matching to a full swap, alternating even and odd starting indices. The vacancy and upper have equal charge and the load phase at exposure $\pi$ is a whole number of turns. The vacancy advances to the end, stays there for one layer, then returns. The first return is layer $4R+1$.

Use the end of the launch layer as the baseline, pairing it with the final prefix sign. Supply the same calibrated material hand on the history copies and book one parity reading per subsequent layer until the returned reading. This gives $n=4R$ and elapsed exposure $4\pi R$ after baseline. At zero width the history ends at the prefix. This correspondence between two experiments is an apparatus setting. Neither the program counter nor a simultaneous field step supplies this clock. In particular the correspondence between this rail and the magnetic survey uses equal pitch in the declared regular chart.

For any two openings of the family the exact conditional contrast and its two-width comparison are
$$
 \Delta S_R=\alpha R\,\Delta D,\qquad
 \frac{b\Delta S_b-a\Delta S_a}{b^2-a^2}=\alpha\Delta D,\qquad
 \alpha=\frac43 h(1/4)=0.749780192825.
$$
The contrast is affine in the opening mixture, so the same formula gives its first variation. In the complete history the prefix contributes an additional radius-independent derivative $[\log(e/p)-h(1/3)]\,\delta D/2$. This intercept must be retained when asking about the entire record.

## Matched openings and what changes

With $s=\sqrt{1+2F^2}$ compare the highest uniform mode against a mixture assigning $(s-1)/(s+1)$ to the lowest and the rest to the middle. The replay checks identical diagonal probabilities on **every** opening word and $\Delta W=\Delta D=s-1$. The conditional history therefore predicts the same signed source used by the independent [magnetic survey](../../dual/NOTE.md). That survey gives leading shell change $0.00401341765\,\Delta D$ per drive. It uses fresh copies before the parity measurements.

| Contrast | $\Delta D$ | $\Delta S_{42}$ | $\Delta S_{48}$ | $\Delta S_{55}$ |
| --- | ---: | ---: | ---: | ---: |
| High minus matched addresses | 0.686765 | 21.62675 | 24.71628 | 28.32074 |
| High minus low | 1.093914 | 34.44818 | 39.36935 | 45.11072 |
| Matched mean work minus middle | 0.324264 | 10.21132 | 11.67008 | 13.37197 |
| Half high and half low minus middle | 0 | 0 | 0 | 0 |

For the first contrast the paired reading is 0.51492253 nats per pitch. At the interior reference $(3,2,1)/6$ on low, middle and high, the prefix adds −0.09194182 nats to the derivative at every radius. At 42 pitches the high mode gives 80.20563 conditional nats, 80.88485 including the prefix. The ordinary protocol conceals another $1.27\times10^{-100}$ nats there.

**What is preserved?** The symmetric weight survives the monitoring, but the original source does not. The probability of a lower at site 8 after the prefix is $(5-2D)/18$, initially zero. It becomes 0.217005 on high and 0.293312 on its matched comparison. Subsequent noncommuting measurements generate random signs even with no further information about the opening. If free field advance intervenes, the displaced field evolves and the past writes cannot in general be removed by the terminal lower location alone.

This establishes a return-timed history with a linear source-dependent entropy variation. It does not establish that this measurement entropy is the entropy of a proper ball of fixed volume, that the gain per pitch is forced, or that its boundary cost has the Einstein normalization. The [two-survey implication](../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) also needs a common stress, geometry and clock calibration.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.history
python3 -B -W error -m "$p.monitor" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}"
~~~
