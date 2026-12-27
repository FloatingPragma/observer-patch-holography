# Two reports prepare five homes

**With both reports decoded, the two inner comparisons gave .4204 and .4507. Ignoring the corrections gave .2053 and .2036.** The planned means were .3940 and .1970 respectively. The full five-home response requires the centre to coordinate two choices. Independent randomness on each contact alone would miss a much smaller correlation between the outer comparisons.

[Plan](FIVE_PLAN.md) · [Limits on private memory](MEMORY.md) · [Service](five.py) · [Readers](five_trial.py) · [Counts](five.json) · [Replay](five_replay.py) · [Tests](test_five.py)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests a preparation for OPH-04 and OPH-09. Both remain partial.

## 1 · What the centre supplies

Take homes 0, 4, 12, 15, 13 in order on the 80-home chart. The two outer contacts open together on page 0. The left and right inner contacts open on pages 1 and 2. Repeat those two inner openings on pages 3 and 4 with fresh orientations. Each [opening](CONTACT.md) has two private signs whose product equals the product of the public masks. Conditional on the public openings one independent fair sign per contact use remains.

Home 12 draws two flags together. On pages 5 and 6 it sends the left and right flags as signs, each multiplied by its own fresh private sign from the corresponding repeat. The two reports are uniform even given the flags and all earlier public messages. Home 4 can recover the left multiplier from its own private sign and the two masks on page 3. Home 15 can do the same on the right using page 4. In the cut control both take the reported signs literally. Every other operation before the probes is the same. In particular no common draw between homes 4 and 15 is needed.

This is a preparation using the law's private registers. The public reader does not see those registers. The log we test is conditional on the public prefix through page 6. Conditioning also on internal flags would change it. The complete prefix now couples the remaining private sources. The independence assumption in the [end comparison bound](MEMORY.md#2a--why-separate-private-sources-fail-even-with-unlimited-memory) no longer holds.

## 2a · Work backwards from the proposed log

Use the [planned axes and signs](FIVE_PLAN.md). After absorbing contact signs, the log is $h(P+Q+R+S)$ up to a constant. Write

$$
g=1/\sqrt5,\quad h=\operatorname{atanh}g,\quad
b=\tanh(\sqrt3 h)/\sqrt3,\quad a=(g+b)/2,\quad e=(g-b)/2,\quad d=gb .
$$

For the five-site path adjacency $T$ with unit entries, the nonzero eigenvalues are $\pm1,\pm\sqrt3$ by the tridiagonal determinant recurrence. Thus $\tanh(hT)=(g+e)T-e T^3$. The [two-index calculation](MEMORY.md) gives successive contrasts $a,b,b,a$ and both third-neighbour entries $e$. The two four-index pairings give $a^2-e^2=d$ and $ab+be=d$. Telescoping three consecutive generators gives the third-neighbour entry with a minus sign. Hence

$$
32\rho=I+a(P+S)+b(Q+R)+d(PS+PR+QS)-e(PQR+QRS).
$$

No other terms occur. Ordered products with an odd number of adjacent pairs are antisymmetric in the real path frame. They cannot enter the exponential of a symmetric matrix. The remaining ordered products are the ones displayed.

### Forward check from the native inputs

Write $s=(1+g)/2$, $U=\sqrt s$, $V=\sqrt{1-s}$, $D=(U-a)/s$ and $x=U-D$. Both flank flags have probability $s$ of zero. Their joint weights are $p=s^2-e^2/D^2$ for 00, $q=s-p$ each for 01 and 10, and $1-p-2q$ for 11. Before applying opening signs the flank vectors are $(x,U,0)$ and $(U,0,V)$. The centre uses the following mean inputs.

| Flags | Centre |
| --- | --- |
| 00 | $(t,t,0)$ |
| 01 | $(y,0,-z)$ |
| 10 | $(0,y,z)$ |
| 11 | $(0,0,0)$ |

Here $t=(bU-d)/(DpU)$, $y=(d-bx)/(DqU)$ and $z=e/(qUV)$. They are approximately .60269, .73638 and .29479. All these inputs are mixtures of real port addresses. For example, on 10 take port 11 with weight $z/U$, equal parts of 4 and 5 with total weight $(y-Vz/U)/U$, and equal parts of the opposite ports 0 and 3 for the remainder. The [tables](five.py) give all the mixtures. The [checks](test_five.py) enclose every branch weight above zero and verify the full density matrix independently for all 16 opening parities.

At each interior home multiply the two contact components by their respective local opening signs, and the third by their product. Average over the four independent sign choices left by the first openings. An unmatched sign has zero mean. For each surviving word the two ends of each selected contact supply its public parity. A run of two adjacent contacts needs a third component at the common home.

The two outer coefficients are $sx+(1-s)U=a$, with product mean $a^2-e^2$. The inner coefficients are $U(pt+qy)=b$ and the disjoint inner and outer coefficients are $U(xpt+Uqy)=d$. Both consecutive triples give $-UVqz=-e$ with their Pauli signs. All other words vanish. In particular $PQ$ would need the left flank's third component together with the centre's first, and $RS$ requires the right flank's third with the centre's second. Neither pair is supported. $QR$ needs both zero flags with a nonzero third component at the centre. The same support exclusions kill $PQS$ and $PRS$. The full word needs both flags one, where the centre is flat. This proves the claimed log from the actual reset mixture in the ideal ticket model.

Given the public prefix, each outer cut depends across it only on an opening sign. Each inner cut needs the opening sign and the corresponding flag. Conditioning on these labels separates the two sides. This attains the [minimum label counts](MEMORY.md) of 2, 4, 4 and 2. The claim concerns the joint table for arbitrary independent local questions. The nine measured means alone would not certify that rank.

In the cut runs the reported signs, averaged over histories, choose fair independent flags at the flanks, independently of the centre's draw. Each outer mean becomes $A=(x+U)/2$. The centre's mean first and second components before applying signs are $b/U$, giving $b/2$ on the inner contacts. Its mean third component vanishes. This gives the cut forecasts. A fixed public history in this control would instead fix the flank flags.

## 2b · What the homes can compare

Each home answers on page 7. On page 8 each flank forwards the end answer times its outer parity. From these reports, its two inner parities and the three interior replies, home 12 returns one to three signed products on pages 9 through 11. Homes 4 and 15 independently read the signs on delivery. To identify the products they use the [five scheduled settings](five_trial.py). For example, XXX and YXX both give the centre tag X. Both copies agree with the audit from the five original probes. The same comparisons used 14 other disjoint paths. The page labels specify order, without a clock conversion.

| Comparison | Prediction | Ordinary | Cut prediction | Cut |
| --- | ---: | ---: | ---: | ---: |
| $P$ | .4206 | .4098 | .5535 | .5076 |
| $S$ | .4206 | .3778 | .5535 | .5911 |
| $PS$ | .1762 | .1182 | .3063 | .3227 |
| $Q$ | .3940 | .4204 | .1970 | .2053 |
| $R$ | .3940 | .4507 | .1970 | .2036 |
| $QS$ | .1762 | .2427 | .1090 | .1236 |
| $PR$ | .1762 | .2036 | .1090 | .0791 |
| $-PQR$ | .0266 | .0133 | 0 | .0418 |
| $-QRS$ | .0266 | .0009 | 0 | −.0044 |

Each mean has 1,125 signs. The simultaneous 95 percent radius is .10816 rounded up under the [planned independence assumptions](FIVE_PLAN.md). All 18 intervals cover their predictions. Both inner comparisons exclude the other arm's forecast in each direction. Only the two intervals for $R$ are disjoint among the inner comparisons. The predicted end covariance $-e^2\approx-.000709$ is far below resolution. The preparation proof establishes that value conditional on the model. The observed signs alone do not measure it.

**Correction caught by the matrix check.** The [first run](five_port9.json) used port 9 in the first branch of centre 10. Its third coordinate is negative. This reversed the sign needed for $-PQR$, even though the count intervals allowed the planned values. The corrected [run](five.json) uses port 11, exactly the planned positive coordinate. Both receipts use the same bookings and forecasts. They are dependent. To reproduce the first run replace only the 11 in the centre 10 row of the service table by 9. Each receipt records the atlas hash, first seed, release count, digest over ordered full books and negative then positive sign counts. The audit verifies the native replies, all deliveries and one booking per arm under all three orders.

This is a construction with designed probabilities, shared orientations, a supplied path and a detector schedule. It does not derive the reference from unrestricted repair, show autonomous modular motion or produce proper time, gravity or mass. The [three-neighbour exclusion](TRIVALENT.md) still prevents attaching every contact at this strength using the same product inputs.

~~~sh
python -B -m model.candidate_laws.janus_balance.five_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_five.py
~~~
