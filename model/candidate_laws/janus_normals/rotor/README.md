# Can an observer undo a turn?

**Janus Normals · reversible service · 1, 2a and 2b.** Yes, for the chosen contact experiment. The signal returned with its original contrast when the second comparison reversed the first. Reading the signal halfway reduced the contrast. Either effect can be measured by the sender from the returned pages. The final law remains open.

[Plan](PLAN.md) · [Exact search](search.py) · [Local comparison](service.py) · [Collider](service.mjs) · [Reader](measure.py) · [Records](records.jsonl) · [Tests](test_rotor.py)

[Changing the reference](ORDER.md) · [Reading longer sequences](WORDS.md)

## 1 · What is special about the two tie planes?

Home 8 sends its signed answer $v$ to home 0, which has a first answer $p$. Home 0 can change its answer on a private normal perpendicular to either direction. On all other normals it uses the usual sign against $v$. Can this restriction alone accommodate a reversible change in the predictions? Keep the reference projection along $p$ and the length of every pure input in the qubit description. The [earlier paired answer](../PAIRED.md) lost contrast.

For oblique $p,v$ each tie plane contains five unoriented normal lines. They share one line. For each of the nine lines allow either fixed sign relative to that line's orientation, or a fair answer. Reverse the mean sign on reversing the pole. The first sign may use the two saved answers and the pole. It cannot separately use the new question $q$. The second sign still compares $q$ with the pole. The [two projection magnitudes](../RESULTS.md) and their use in the private draw are supplied.

For each of 120 ordered oblique pairs there are $3^9=19,683$ tables. **Five** pass the two conditions. Three give the identity. The other two give opposite turns of $\pi/5$.

### Integer check

Write $\phi=(1+\sqrt5)/2$, $A=1/\sqrt{2+\phi}$. Let $D_{qj}=q\cdot u_j/A$ for the 15 oriented representatives $u_j$. The entries are $0,\pm1,\pm\phi$. Each row has five of each nonzero magnitude. Write $G$ for the request Gram matrix. The script certifies $G^2=4G$, $GD=4D$, the column norms and both zeros identifying each normal line. For a sign table $d$, averaging the product of signs at each fixed question gives

$$
 m_q=\frac{(Dd)_q}{5\phi^2}=q\cdot R.
$$

The tight frame gives $\sum m_q^2=4|R|^2$. Keep $m_p=p\cdot v$, then require $\sum (Dd)_q^2=100\phi^4=200+300\phi$. All sums use integer pairs with $\phi^2=\phi+1$. The surviving nonidentity numerator at $v$ is $3+5\phi$, so $v\cdot R=(1+2\phi)/5$. The transverse cosine is $(v\cdot R-1/5)/(4/5)=\phi/2$. This gives the angle. No angle entered the sign search.

### Which rule do the homes run?

With $u$ the oriented private pole, use these cases in order for oblique inputs.

1. If $v$ has a nonzero projection and either $p$ does too or the projection of $v$ is large, use the sign of $v\cdot u$.
2. Otherwise use the sign of $(v\times p)\cdot u$. Reverse that sign if the projection of $p$ is large.

The orientation is a choice. Aligned inputs use the original comparison. The new response $R$ has two equally preferred native questions. One is $v$, the other is its next neighbour around $p$ in the chosen sense. Move to that neighbour to continue or back to $v$ to reverse. The Python service finds the pair from the table. The Collider carries the pair by adjacency. Keeping this pair when the signal goes unread is an added memory rule. At a fixed reference there are ten distinct responses before the sequence repeats.

The two ways of approaching a midpoint disagree on **three of fifteen** private signs for every oblique pair. Their difference lies in the kernel of $D$. Thus the public page probabilities agree for every fresh question. Pole reversal also makes the individual signs equiprobable at fixed verdict. Reusing the same private pole across questions could distinguish the implementations. No such reuse occurs here.

All incoming first replies are available before they are needed. No answer depends on another home’s middle or last verdict. The [return settlement argument](../RETURN.md) therefore still applies. Without a return contact, the middle question reads the first answer and the last reads one turn of the middle answer around the first. Seeds, preparation, actuators, prefixes, seals and complete book delivery follow the [normal probe experiment](../RESULTS.md).

## 2a · What the sender sees

The [four services](PLAN.md) use the second signs from the two first pages. In the first three services the intermediate question reads the reference alone. With a fresh uniform question the mean signed output of any comparison is $R/3$, since the request frame has second moment $I/3$. A read of the signal followed by resetting to that signed output costs a further factor of three.

In the transverse coordinates of the plan the predictions are $(0.24120,0.17524)$ for one turn, $(0.09213,0.28355)$ for two, $(0.29814,0)$ for reversal and $(0.03071,0.09452)$ for an intervening read. The signed axial score is 0.14907 except after the read, when it is 0.04969.

| Contact | Service | Oblique | X | Y | Z | Half-width | Certain returns |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| small | once | 5955 | 0.24367 | 0.18589 | 0.13918 | 0.05266 | – |
| small | forward | 5885 | 0.07812 | 0.28686 | 0.15410 | 0.05297 | 983 |
| small | reverse | 6047 | 0.29610 | -0.00027 | 0.16512 | 0.05226 | 1044 |
| small | read | 5956 | 0.03423 | 0.09692 | 0.04781 | 0.05265 | – |
| 8 to 0 | once | 5086 | 0.24284 | 0.18594 | 0.14849 | 0.05698 | – |
| 8 to 0 | forward | 5202 | 0.10022 | 0.27920 | 0.15335 | 0.05634 | 837 |
| 8 to 0 | reverse | 5163 | 0.29375 | -0.00141 | 0.14613 | 0.05655 | 863 |
| 8 to 0 | read | 5013 | 0.03579 | 0.08390 | 0.06419 | 0.05739 | – |
| 4 to 12 | once | 5054 | 0.22841 | 0.16824 | 0.14308 | 0.05716 | – |
| 4 to 12 | forward | 5076 | 0.10169 | 0.28307 | 0.13474 | 0.05704 | 822 |
| 4 to 12 | reverse | 5178 | 0.30387 | 0.00262 | 0.14519 | 0.05647 | 850 |
| 4 to 12 | read | 5170 | 0.02763 | 0.07874 | 0.05476 | 0.05651 | – |
| others | once | 112504 | 0.23912 | 0.17454 | 0.14956 | 0.01212 | – |
| others | forward | 112873 | 0.08982 | 0.28321 | 0.15204 | 0.01210 | 18900 |
| others | reverse | 112365 | 0.29968 | 0.00104 | 0.14876 | 0.01213 | 18899 |
| others | read | 112714 | 0.03105 | 0.09482 | 0.05065 | 0.01211 | – |

The small panel has seven disjoint pairs on 20 homes. The other panel has 22 disjoint pairs on 80 homes in addition to the two named contacts. Of 618,496 pairs, 103,255 aligned inputs have no transverse axes and remain in the records. The 96 planned component predictions, including the middle answers, all lie inside the simultaneous 95 percent intervals under the stated independent draw assumptions. The table widens the limits for rounding. There were no errors in 43,198 oblique cases where the final request asked along an axis with a certain answer. The phase sign in the reader was checked against direct coordinates before scoring. The stored triple orders $p,v$ while the positive transverse axis uses $v\times p$.

## 2b · Clock comparison and limits

The forecast for the second turn at 4 to 12, from the first turn at 8 to 0, gives $X$ in $[-0.083,0.246]$ and $Y$ in $[0.160,0.489]$. In reverse the bounds are $[-0.073,0.233]$ and $[0.127,0.432]$. Both predictions cover the measured means. These bounds are broad. At both contacts the forward and read intervals for $Y$ are disjoint, as are the forward and reversal intervals.

Every one of 28,672 complete Collider books matched the independent settlement, including first and last collectors. One of three ready orders was used per release. The two collectors see copies of one experiment. The tests separately compare all three orders on a fixed seed at each size.

This checks the composition of a reversible response before measurement. A classical record of the input and switches can give the same answer directly. The preparation switches give different experiments. They do not provide three shared events on two independently calibrated clocks. Whole extra cycles and idle waits are invisible. With independent first inputs the average incoming qubit at fixed $p$ is maximally mixed. Its modular flow is trivial. On the acute oblique subset the input mean is $p/\sqrt5$, with modular gap $\log((3+\sqrt5)/2)$. Choosing that subensemble changes the reference. The data supply no preferred conversion to proper time or evidence of gravity.

## Replay

Set KERNEL as in the [original experiment](../RESULTS.md#replay). Use a complete pinned kernel. The independent Python implementation also runs the original contacts through [settlement](../return_net.py). The saved digest includes every Collider output line before selection.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals
python -B -m "$m.search"
python -B -m "$m.measure" "$KERNEL" | diff "$d/rotor/records.jsonl" -
python -B -m "$m.measure"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d"
~~~
