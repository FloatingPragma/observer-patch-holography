# Can a single home see which way the signal came from?

[Predictions](BEARINGS_PLAN.md) · [Reader](azimuth.py) · [Lane test](bearings.json) · [Observer comparisons](registration.json) · [Clock test](INTERLEAVE.md)

A receiver on a prepared [Hinge](../README.md) patch can give a displacement in its **own** frame. With two suitable shared reports a second receiver can predict that displacement in the other frame. On ninety new releases the nineteen receivers identified each other's reports in independently shuffled records. A planar wave accounts for the direction information, including the differences that survived [two indistinguishable range readings](SURVEY_PANELS.md). The final law remains open.

## 2a · Predict the three lanes

Use the [signed field calculation](FIELD.md) on the regular disk. Each receiver counts its own incoming triples. The launch has equal entries on all three lanes. A reversed tree side adds one count at both ends. At a receiver in the first half, only the end in that half contributes on even arrivals. In the following calculation take just this unit increment at $s$, denoted by $\delta$. The [range filter](RANGE.md) removes the quiet background separately at each lane. The test operates on one received history at a time.

Write $M_t$ for the raw sum, $A_{hg}$ for the incoming sign from $g$ to $h$, $B=A^2+3I$ and $z$ for a formal shift by two triples. Then $M_0=3\delta$, $M_1=AM_0$ and $M_{t+2}=2AM_{t+1}+9M_t$. Splitting into even and odd series and putting $d=1-6z+81z^2$ gives

$$
E=\sum_{l\ge0} M_{2l}z^l=3\,\frac{1-(3+2B)z}{d-4Bz}\delta,
\qquad
O=\sum_{l\ge0} M_{2l+1}z^l=3A\,\frac{1+9z}{d-4Bz}\delta .
$$

At the doubled sites $(2a,2b)$ reverse the frame by $(-1)^{a+b}$. Here $B^2=6I-T$ with $T$ the sum of six shifts in the cyclic directions $(1,0),(0,1),(-1,1)$ and their negatives. One $B$ step from the doubled sites reaches only intermediate sites. Put

$$
D=d^2-16z^2(6I-T),\qquad
U=\frac{d(1+9z)}D\delta,\qquad V=\frac{4z(1+9z)}D\delta .
$$

Thus $O=3A(U+BV)$. At a doubled home $h$ the lane from $g$ sees two adjacent directions. Denote the sum of their shifts by $T_i$. In $A_{hg}(A(U+BV))_g$ the return through $h$ gives $-U_h$. Each of the other two paths from $h$ through $g$ ends halfway to a doubled neighbour. The $B$ step back has the same sign as the path there, giving $+V_h$ each time. The step onward has combined sign $-1$ by the coefficient of that neighbour in $B^2$. No other doubled site is one $B$ step from that midpoint. The result is $-U_h+2V_h-(T_iV)_h$.

Write $X_{i,l}$ for that raw lane at arrival $2l$. Eliminate the intervening reflection to get

$$
X_{i,l+1}+9X_{i,l}=6M_{2l,h}+2 A_{hg}M_{2l+1,g}.
$$

Substitution, with $X_{i,0}=\delta_h$, gives the predicted series on the doubled sites

$$
X_i(z)=
\frac{1-9z+(51+16T-24T_i)z^2-243z^3}
{1-12z+(102+16T)z^2-972z^3+6561z^4}\delta .
$$

Only coefficients whose whole region of dependence fits in the disk are used. The chart and the preparation enter this proof. A test receiver gets its three recorded streams.

## 2a · Invert three successive departures

Filter each lane by $1-12z+70z^2-972z^3+6561z^4$. Require a zero triple before the first departure. Let the displacement **from the receiver to the source** use $a,b$ steps in adjacent directions $u,v$ in cyclic order. Write $n=a+b\ge3$. The [two ratios of sums](SURVEY.md) give $n$ and $ab$, hence the unordered pair.

The first possible term is at $z^{2n}$. The term from the scalar inverse denominator cancels the $16T$ in the numerator there. Lane $i$ has coefficient $-24(-16)^{n-1}N_i$, where $N_i$ counts shortest paths starting in its pair of directions. There are $N=\binom na$ paths. If the two steps use different lanes, the observed fractions are $a/n,b/n$. Two different occupied lanes have just one common boundary in the cyclic partition. This fixes both directions and their weights.

When only one lane is occupied, take $u,v$ to be its two directions, allowing a zero count. Two paired samples later subtract the preceding lane from the following lane. All scalar terms and lower differences cancel. A path beginning outside the pair now has one extra step. Of the four possible initial directions, only $v-u$ and $u-v$ can leave a shortest continuation of length $n$. Their path counts are $N b/(a+1)$ and $N a/(b+1)$. The extra shift contributes $-16$. Dividing by the first total therefore gives

$$
16\left(\frac a{b+1}-\frac b{a+1}\right).
$$

This distinguishes the two orders unless they already agree. An unknown common signed gain cancels. The [finite check](test_bearings.py) covers all 108 displacements with $3\le n\le6$ in all twelve lane frames. For the nine filtered entries divided by the first total, the smallest maximum-coordinate separation between directions and ranges in one frame is 8. The largest absolute entry is 1,584. An error below 4 in each **normalized** entry therefore allows nearest-template discrimination given the correct front. The exact reader uses equalities. This bound gives no tolerance on raw words near cancellation or a mistaken front.

## 2b · Reserve sixteen source rows

On Level 5 the controller uses the [nineteen homes](rings.py) in a regular disk of radius 42 around 4095 and records thirty triples per home. Root 0 and the periodic frame procedure use the first received signs of a pilot. The [first test](bearings.py) uses the anonymous equality table of the range survey at seed 14130218. It takes the centre and two adjacent members of its six-member orbit as axes. The resulting homes are 4095, 3163 and 3239. Only these three source rows supply lane calibration. The two possible partitions into adjacent pairs and the three nonconstant sign characters modulo two leave one shared solution. Each home has one permutation of its lanes in that solution.

On a new pilot 14130220 the plane predicted **304 of 304 reserved profiles** and all 57 calibration-source profiles. Each profile has eleven signed filtered triples. Interchanging two lanes preserves all 361 sums but only 35 full profiles. The local inversion recovered all 270 eligible displacements, also with the parity label removed, variable signed gain and up to one initial triple omitted. No shorter off-diagonal link was accepted. On 14130221 the same calculation predicted all sixteen profiles in the four paired ambiguities. All eight listener comparisons had equal sums and different lane records.

## 2b · Match independently shuffled records

The [second test](registration.py) starts without the range table. The choice of lane names and which pair comes first is a local convention. Any two conventions differ by a rotation or reflection of the six directions. The mapping between stations also has a translation. Two labelled common releases fix it if the difference of the two reported vectors is off all reflection axes. Only the identity preserves that nonzero difference. A withheld release should then agree in both frames.

* On 14130222 all 342 ordered station pairs had such a calibration. The remaining 2,898 common reports agreed. All 969 triangles gave the identity on the origin and a basis.
* On 14130223 the controller used ninety new single sources at step counts 4 through 6 about 4095. Each home received its own shuffled book. Of 1,710 possible reports, exactly the 876 in the receiver band passed. The first 28 triples sufficed, with up to the first one removed. All 876 gave the correct departure ordinal and predicted the normalized lane triple following the three used for the displacement. For the longest lines this check uses triple 30.
* All 7,728 eligible ordered comparisons found the right report uniquely. Keeping only the destination squared range gave zero unique matches in these books. Swapping two destination lanes gave 300 correct matches and 2,928 wrong ones. On 14130225 none of 456 reports from 24 sources outside the doubled lattice passed.
* The comparisons reuse the same releases. Repeating an identical setting gives a tie in the [matching test](test_registration.py). This measures the shared location of a preparation. It leaves the identity of a moving particle, a third direction, proper time and an independent physical metric open.

## Replay

Run from the root with assertions enabled.

~~~sh
python -m model.candidate_laws.hinge.packet_clock.bearings
python -m model.candidate_laws.hinge.packet_clock.registration
~~~

[Lane receipts](bearings.json) and [frame receipts](registration.json) give the SHA-256 for each pilot and its releases. Each digest takes the concatenated compact JSON arrays in run order, with words in arrival, home and lane order before any reader permutation. The one-corner and one-home execution is checked against the separate array repair and step at every release. The reader seeds are 14130219 and 14130224. These are local Hinge replays.
