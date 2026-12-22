# Can a clock travel with a payment?

These predictions are conditional on the supplied Born probabilities and measurement updates of Duet and the coherent memory attached to the packet.

**The fraction of ready answers can fall below the rate of every stationary clock.** One extra bit per answer restores calibration for these two prices. Recording a stay also changes the chance of arrival.

[Plan](PLAN.md) · [Rule](memory.py) · [Execution](run.py) · [Predictions](reader.py) · [Records](packets.gz) · [Clock and ruler](ruler/README.md)

Duet Watch adds memory to [Duet Cycle](../duet_cycle/README.md). The bare control uses Cycle with a local launch. A [separate balance](balance/README.md) measures the payment and the local rate on that control. These tests concern a supplied instrument at level 0. The final law remains open.

## 1 · Substrate

### Can the original five slots carry a turning hand?

Take the uniform sphere at either price in the [Cycle experiment](../duet_cycle/PLAN.md). Use no contact twist. At 0 encode an unknown two-component complex hand isometrically in the five packet slots. At 13 retain every arrival. Require the same chance of arrival for every orientation at each stop. Otherwise the detector itself selects orientations.

**Only the plane of contact amplitudes summing to zero works, and its direction never advances.** This holds for every integer payment from 0 to 32 halves. Match the contacts of 0 to those of 13 by opposite homes. The order 1, 4, 6 matches 12, 14, 18.

Write $K_n$ for the five by five transfer from 0 to 13 after $n$ exchanges. Two [permutations](test_watch.py) fix both endpoints, commute with exchange and generate all contact permutations in these matched frames. Thus the contact block is constant on the diagonal and constant off it. Both idle slots couple only to the sum. The transverse plane carries a scalar for every $n$. The complementary space has the symmetric contact direction and the two idle slots.

For the converse the real effects $K_n^*K_n$ have just seven possible independent entries, one transverse value and six entries of a symmetric three by three matrix. The [interval calculation](certificate.py) propagates the four required columns. At stops 5 through 11 those seven rows have determinant of absolute value above $3\,10^{-20}$ for every positive payment and both backgrounds. At zero the odd idle slot stays at home. Stops 5 through 8 span the remaining four entries and the identity supplies the missing projector. Thus the span includes each rank-one projector on the three complementary axes. Its compression to the proposed code must be a scalar matrix by the arrival condition. Its rank is at most one, so this scalar vanishes. The code lies in the transverse plane. A global sign cannot turn the hand. Filtering, a reference path, another endpoint and extra memory fall outside this result.

### What changes in Watch?

Keep the [Cycle reflection and exchange](../duet_cycle/READINGS.md). At 0 launch opposite equal amplitudes on the contacts to 1 and 4. In the hand experiment start with $(1,0)$ and turn by the local angle $\theta_j$ on either idle slot after each exchange. In the word experiments start empty. A stay appends a letter with the local upper hand amplitudes

$$
u_j=(p_j^{1/2-\mathrm{i}},\sqrt{1-p_j}).
$$

The first entry carries the phase $-\log p_j$ of a ready answer. The other entry is the wait amplitude. A crossing leaves the memory alone. In the price experiment each letter also records whether the price exceeds its minimum. Different words are orthogonal. Appending a normalized letter preserves the inner products of all prefixes on a given idle slot. Crossings occupy separate slots. The complete exchange preserves norm. The supplied blank tape has room for the entire run.

The prices apply after debit and before credit. Write $h_j=p_j^2\,\mathrm{sinc}(\theta_j)$, $c_j=2h_j/3$ and $d_j=2(\cos\theta_j-h_j)$ on contact shell $j$. Here $\theta_j=p_j w/64$ for a packet of $w$ halves and $\mathrm{sinc}(x)=\sin(x)/x$. Use the four interior shells and put $C=\prod_j c_j$.

* At five exchanges there are six shortest paths. Each pair of distinct initial and final contact indices occurs once. The off-diagonal incidence matrix acts as minus the identity on the transverse plane. Launch contributes another minus sign. Each interior turn to a new contact contributes $c_j$. Hence arrival amplitude is $C$.
* At six, routes without a stay repeat shell 2 or 3. Each choice gives the same incidence matrix. Their combined amplitude is $A=C(c_2+c_3)$. A stay on a shortest path replaces one turn through a home by two turns through its idle slots. The even slot contributes $2(1-h_j-b_j)$ relative to the direct turn, the odd slot contributes $-2b_j$, and $b_j=\sin^2(\theta_j/2)$. Their sum is $d_j$. The endpoints have no such term because the transverse plane has zero coupling to a stay.
* Put $B_j=C d_j$. The bare amplitude is $A+\sum B_j$. The two real hand components are the real and imaginary parts of $z=A+\sum B_j e^{\mathrm{i}\theta_j}$. The plus detector has unconditional probability $(\Re z+\Im z)^2/2$. For the word instrument the empty amplitude is $A$ and the one-letter amplitude is $\sum B_j u_j$. With the price bit sum separately at each price before squaring.

These predictions use short paths. The executable evolves every slot and every prefix on all twenty homes.

## 2a · Observer measurements and effective fields

Home 0 sends one payment. Each home has one load and an upper hand. All seams start blank. After debit each home has six halves, with 19 extra each at the three homes of shell 1 or 4 in the changed preparations. The twelve stationary face questions each run 4,096 times per preparation, giving 12,288 answers per home. Home 13 counts arrivals, the hand signs and the complete words. All other homes keep their counts too. The exchange count sets the stop. It gives no elapsed time.

At six exchanges on the uniform sphere, 29,656 of 55,485 hand readings were plus for 16 halves. For 32 halves only 7,616 of 20,101 were plus. The simultaneous intervals are 52.51–54.39% and 36.38–39.42%. A classical mixture of zero and one forward turn has plus probability at least one half. The signed contributions explain the discrepancy without assigning a negative duration. At five the hand gave 10,025 plus in 20,240 arrivals.

For 32 halves, writing the answer changed the uniform arrival count from 18,844 to 31,689 per 1,048,576 releases. At 16 it changed from 55,913 to 42,020. In either case put $B=\sum B_j$. The interference term $2AB$ becomes $2AB\,\Re\langle m_0,m_1\rangle$ for normalized markers of zero and one stay. As $AB\ne0$, keeping the bare chance exactly requires identical markers in this scheme.

With 32 halves the following rates refer to words with one letter. Intervals use exact binomial tails of $0.01/2000$ each, covering the registered comparisons together with probability at least 99%.

| Homes with extra work | Ready without price | Interval | Ready with price | Interval | Lowest stationary lower bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1, 4, 6 | 1,768 / 2,870 | 57.52–65.57% | 3,654 / 4,864 | 72.30–77.80% | 70.27% |
| 12, 14, 18 | 1,860 / 2,936 | 59.35–67.23% | 3,512 / 4,772 | 70.70–76.36% | 70.35% |

The proposed clock without the price fails even allowing arbitrary nonnegative weights on the stationary clocks. At the two prices the stay amplitudes have opposite signs. The two ready amplitudes cancel more strongly than the wait amplitudes. The intervals for the stationary rates and both price groups overlap at the respective predictions, 0.97641 and 0.72561. At 16 halves the mixture without price labels stays inside that range.

**Why the bit suffices.** Fix any received price sequence and any final slot. Every contributing path has the same tensor product of answer vectors, in order. Factor it out before adding paths. After summing over final slots and conditioning on that price sequence, the answers have the product distribution of independent local questions. This holds for any finite tape long enough, for fixed rates per recorded class and no later interaction with the answers. It leaves interference between paths with the same sequence intact.

There is also a lower bound for a stronger requirement. Demand calibration at both rates and a ready fraction between them for *every* coherent superposition of their two marker vectors. On their span the ready effect then has both vectors at extremal Rayleigh quotients. The rates differ, so the vectors must be orthogonal. The two native answer vectors have nonzero overlap. One orthogonal binary label achieves the bound for a separate marker. Several prices in one class would invalidate the argument for this instrument.

## 2b · Shared readings

At six exchanges the formulas give identical arrival and hand or word probabilities at 13 for both placements at fixed payment. The order of two prices can distinguish them at seven. Two stays then leave exactly five crossings, so the path visits the shells in order. The extra price appeared first in all 171 mixed pairs for shell 1 and last in all 173 for shell 4. The opposite orders had zero counts. This direction test arose on inspection. The registered comparison of the two answers within each observed order agrees with the product probabilities above.

The bit reports a local question in an added memory. It does not reveal a unique path. A record of stays leaves open how to compare a traveller with an independent moving clock. A price gradient on this known graph still permits a material explanation. Proper time, gravitational redshift and a particle mass remain open.

## Replay

[Execution](run.py) used the OPH Python extension from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). It uses the Python law directly. There is no separate Collider kernel for Watch. Each identical release distribution runs once per setting, with the full terminal credit and settlement checked for each of twenty recipients. The 33,554,432 detector draws use fresh copies without feedback. These are repeated draws on six preparations. Each home publishes its face bits and counts with the total credit. Digests cover ordered little-endian 32-bit detector indices, home first in the flattened table. All homes received identical books. Windows and Linux gave the same uncompressed SHA-256, f2d21d8ad101814cbefecee34428af45a77c46cc14722ffafc8cd8866b765b36.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_watch.run 6
python -B -m model.candidate_laws.duet.experiments.duet_watch.reader
python -B -m model.candidate_laws.duet.experiments.duet_watch.certificate
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_watch
~~~
