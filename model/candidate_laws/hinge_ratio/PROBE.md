# Can neighbouring observers predict how much gets through?

[Plan](PLAN.md) · [Rule](README.md) · [Preparations](trial.py) · [Early reader](reader.py) · [Delayed reader](delay.py)

On Hinge Ratio more incident strength reduced the transmitted contrast in all eighteen matched comparisons. In one case the fraction stored **fell** too. A universal increase in storage is ruled out for this preparation. A local change of reflection accounts for the signals. The final law remains open.

## 1 · What went into the comparison?

Run the full repair on Levels 0, 1 and 2, with roots 7, 0 and 12 and reversed corner priority on Level 1. Recover a settled opening from the first incoming signs of a pilot. In that frame reverse a single tree side before a fresh settlement. The two homes on that side are the only ones whose launch counts change. The controller supplies the tree, addresses, preparations, common gain and slot alignment. The observers use only deliveries.

The central receiver $J$ has neighbours $A,B,C$. A source reaches it through $A$ in two contacts. The marked side joins $X$ two contacts away through $B$ to a home three contacts away. Independently switch the signs incident on the source and on $X$ before settlement. These frame changes preserve all reversal counts. Use all four settings at each placement. Read the responses at the three recipients, putting signs and slots back in the frame of $J$ using the first group and the contact correspondence.

| Trial | Seeds in level order | Centres per level | Hinge Ratio | Hinge Pairs |
| --- | --- | ---: | --- | --- |
| First transmission | 14130312–14130314 | 3 | [36 releases](ratio_probe.json) | [36 controls](../hinge_pairs/ratio_probe.json) |
| Later replies | 14130315–14130317 | 1 | [12 releases](ratio_return.json) | [12 controls](../hinge_pairs/ratio_return.json) |

Each file gives observer addresses, switch settings and the SHA-256 of each execution. Run the [Pairs control](../hinge_pairs/kernel.py) with its own integer rule. Divide its received words at delivery $t$ by $315^t$ before comparison. The index $t$ counts complete groups at a home. No conversion to elapsed time is supplied.

## 2a · What reaches C?

Write $x_{t,l}$ for the three words received at $J$ from neighbour $l$ and $y_{t,l}$ for those received by $l$ from $J$ in the same group. With $P_0=60$ the boundary account is

$$
P_t=P_{t-1}+\sum_l(\|x_{t,l}\|^2-\|y_{t,l}\|^2).
$$

The first arrivals have magnitude two. The next group from $B$ has a slot contrast because the launch at $X$ is a permutation of $(3,3,2)$. This adds ten to the square at $B$. Its first transfer factor on Ratio is $2/(3+2(70/60)^2)=36/103$. On Pairs it is $2/5$. These give the magnitudes of the nonzero consecutive differences $\delta=D x_{2,B}$. Both $A$ and $C$ deliver uniform triples.

Within each matched pair the source switch leaves the earlier exchanges and the entire probe unchanged. It changes the uniform input from $A$. The magnitude of the change in $P_2$ is $96/25$ or $96/5$. At this point the retained sum at $J$ is uniform too. Predict

$$
D y_{3,C}= k_2\delta,\qquad
k_t=\frac{2}{3+2s_t^2},\qquad
s_t=P_t/P_0 \text{ on Ratio},\quad s_t=1 \text{ on Pairs}.
$$

Each prediction succeeded in all 36 releases of its own law and failed on all 36 of the other. The fixed rule allows interference in a sum. It cannot change this difference in response to a uniform input.

## 2a and 2b · Where does the missing contrast go?

Let $U_t=\sum_l x_{t,l}$, $I_t$ be the internal sum and $K$ take the previous slot minus the next. The reported outgoing words obey

$$
y_{t+1,l}=Z_t-x_{t,l},\qquad Z_t=k_t U_t+v_t I_t,\qquad v_t=s_t k_t.
$$

Two internal turns give minus the original vector. Applying the turn twice gives the independent recurrence

$$
I_{t+1}=s_t K Z_t+2s_{t-1}Z_{t-1}-I_{t-1}.
$$

Start with $q=(2,2,2)$, $I_0=2q$, $I_1=Kq=0$, $Z_0=2q$, $s_0=s_1=1$. At group two $I_2=2q$. The next retained contrast is $D I_3=v_2 K\delta$.

* **Forecast.** Use only the boundary transfers through group $t$ to predict all nine replies at $t+1$. Across the fresh preparations each rule predicted all 324 words at groups three through five on its own law. Exchanging the rules missed every word. Dropping the retained contrast or reversing its turn first failed at group four, each missing 72 of 108 words on each law. At group five each missed all 108 on Ratio.
* **Independent inference.** Use $C$’s next reply with the registered inputs. Solve for $k_t,v_t$ on any two independent rows of $(U_t,I_t)$, check the third and require $3k_t^2+2v_t^2=2k_t$, $k_t>0$, $v_t\ge0$. Continue with $s_t=v_t/k_t$ without reading the strength account. These estimates matched the boundary prediction in 36 of 36 cases per law. They predicted all 216 withheld words at $A,B$ per law. Differences alone lose rank at group two because $I_2$ is uniform. At groups three and four they suffice.

For one incident difference, $A$ and $C$ each carry fraction $k^2$ of its square, $B$ carries $(1-k)^2$ and the two retained lanes carry $2v^2=k(2-3k)$. The last fraction peaks at $s=\sqrt{3/2}$. At Level 0 on seed 14130315 with the probe switched, switching the source raised $P_2$ from about 77.712 to 81.552. The retained fraction fell from 0.3323 to 0.3297. More of the incident difference was reflected.

## Limits and replay

These are exact conditional predictions of the next local response given current arrivals. The detector sees a controlled preparation. This does not identify a conserved physical energy, stress tensor, propagation delay, independent clock rate or gravitational field. The surface rule itself produces the full effect.

The largest numerator or denominator widths among normalized received words over the five groups were 2, 17, 124, 1,814 and 24,635 bits on Ratio. On Pairs they were 2, 5, 11, 16 and 21. A decimal trace exceeded the interpreter’s conversion limit. The [hexadecimal digest](README.md#independent-execution) records exact rationals. A finite alphabet for the full law remains open.

~~~sh
python -B -m model.candidate_laws.hinge_ratio.trial
python -B -m model.candidate_laws.hinge_ratio.trial --control
python -B -m model.candidate_laws.hinge_ratio.trial --late
python -B -m model.candidate_laws.hinge_ratio.trial --late --control
~~~
