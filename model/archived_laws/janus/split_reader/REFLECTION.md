# Can fresh pages transmit a whole recorded direction?

**2a · Proposed comparison using Janus v1 signs.** Seven replies can transmit any of twelve directions exactly with the smallest possible joint entropy of the pole axes. With that entropy budget, six cannot. The price is visible. Two equally mixed opposite pairs that agree on every [ordinary fresh page](../MEASUREMENTS.md) become perfectly distinguishable. Use this instrument for an already public record only. It fails as a replacement for a single quantum preparation.

This is a finite design calculation. Janus v1 updates after each answer and uses independent poles. No settlement here implements the new comparison. The final law remains open.

[Reader](reflection.py) · [Controls](test_reflection.py) · [Length check](test_length.py) · [Five pages with arbitrary correlations](FIVE.md) · [Mixture test](AFFINE.md) · [Independent comparisons](CONTRACTION.md)

## One retained record across a contact

Home 0 retains a label $p$ from the twelve signed directions. For example, take the axis and verdict on its last shared page. Home 4 on the 80-home screen asks seven ordered questions. It sees just the seven pages, with no copy of that earlier record. Each page uses the [ordinary sign operation](../law.py). The input stays fixed for the contact. No elapsed time or global order is supplied.

Choose a central port $c$. Its five neighbours form a pentagon. Agree on a directed edge to number them $a_0,\ldots,a_4$ cyclically. The questions are $c,a_0,\ldots,a_4,c$. This order and the agreement on orientation are public. The whole list is independent of the label. Draw a single private **axis** with the usual pole probabilities for $c$. Its choice is also independent of the label.

* With probability $1/(1+\sqrt5)$ the draw is central. Use the requested pole axis in every slot.
* Otherwise the draw is $a_j$. The two central slots use pole axes $a_{j+1}$ and $a_{j-1}$ in that order. At position $j$ use $c$. At each other rim position $t$ use the reflected axis $a_{2j-t}$. All rim subscripts are modulo five.

Independently give each pole a fair orientation. The cell sends its two signs as usual. For any slot with request $q$ and pole $k$, reversing $k$ reverses both signs and leaves their product
$H_{pk} H_{qk}$ unchanged. Here $H$ is the [sign of the port comparison](CANCELLATION.md).

Every column of the six possible lists uses the requested axis on the central draw and each other axis once on the five remaining draws. Indeed $j\mapsto 2j-t$ permutes the rim and the fixed hit at $t$ is replaced by $c$. Thus for **each** slot given the public list and the retained input, the pole probabilities and the entire page law are exact. Conditioning also on earlier replies can change these probabilities.

The seven verdicts give **72 distinct words** for the twelve inputs and six possible draws. The [check](test_reflection.py) enumerates all 120 directed frames, verifies the marginal weights as integer pairs and checks both pulse signs on the 300 directed contacts of the two supplied screens. It also checks all pole orientations through the contact service from 0 to 4. A reader can enumerate the same table in advance. It needs no hidden draw. In fact it learns the draw as well as the label.

## Cost of retaining that information

Consider any fixed public list with these per-slot pole probabilities. Require the joint pole axes to be independent of the input, with independent fair orientations conditional on the axes. Their joint entropy is at least one axis entropy. At equality the entire list is determined by its first axis. Each column must then permute six values, since each has full support. The unique higher probability forces one row to follow the requests everywhere. The other five rows use every off-axis choice once per column. Orientations contribute no information to the receiver beyond the verdicts.

Joint recovery of the draw and label needs seven bits just by counting. What if only the label is needed? The following finite elimination covers that case too.

1. Repeating a slot with the same axis draw and fresh orientation extends any shorter solution to six. In a six-slot solution every row must contain at least five distinct pole axes. Omitting two gives a collision even for a fixed draw, as shown in the [five-page argument](FIVE.md).
2. In particular the row following the requests uses either all axes or five with one repeated. Slot permutations and axis orientation flips preserve collisions. The [check](test_length.py) enumerates axis permutations preserving all triangle sign products. These act transitively on ordered pairs of repeated and omitted axes. Equality of triangle products suffices because switching representatives to match the first row then matches every entry.
3. For each of the two menus try all $5^6$ off-axis rows. Drop a row if it confuses two labels internally or with the row following the requests. Two surviving rows are compatible when they share no pole axis in a slot and no verdict word across **different** signed labels. Count unordered mutually compatible sets by appending only later compatible rows.

| Requested axes | One row | Two | Three | Four | Five needed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Six distinct | 1,355 | 93,670 | 177,040 | 1,400 | 0 |
| Five distinct | 1,181 | 71,598 | 123,608 | 2,196 | 0 |

With more private randomness the [five-page impossibility](FIVE.md) still applies. The six-page case with more randomness remains open here.

## What breaks

* Keep the questions and the retained input but redraw each pole independently. Summing over all verdict words gives the following probabilities for the same decoder. The two signs alone add no information.

| Input axis | Correct | Wrong | Rejected |
| --- | ---: | ---: | ---: |
| Centre | 34.31% | 16.58% | 49.11% |
| Rim | 22.24% | 24.51% | 53.25% |

* With the public order $0,1,7,10,11,5,0$, privately exchanging the endpoint poles at $j=0$ makes input 4 read as 2. A single altered verdict among all $72\times7$ possible changes gives 304 rejected words and 200 wrong labels. Those counts give each word equal weight. The responses are exact only on the specified noiseless contact.
* With the same menu, compare a fair mixture of ports 0 and 3 against a fair mixture of 1 and 2. Both have mean zero. The decoder separates them without error. The [affine bound](AFFINE.md) rules out this behaviour for one preparation that retains the equivalences of the fresh page.

A home may instead make one ordinary measurement **first** and transmit only its signed result by this procedure. In that case the seven replies conditioned on that result know nothing further about the original input. Propagation of this classical decision leaves open a new field response, a clock calibration and particle identity.
