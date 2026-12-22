# Locating the source from paired journeys

The [experiment](README.md) runs native Duet on a settled L0 opening. All quantities here are expectations or probabilities. The final law remains open.

## 2a · Observer measurements and effective fields

### Two journeys remove the launch and receipt

Write $H^a_{ih}$ for the expected number of questions at home $h$ while it holds the spare, during an excursion from $a$ whose first transfer is to $i$. Exclude the launch and include the payment back to $a$. Count all stays at $h$ and put $H^a_{ia}=0$. Define

$$
 V_{ai,h}=H^a_{ih}+H^i_{ah}.
$$

These are two different trials. There is no assumption that one history is the reverse of the other. On the first excursion the net outward count at each home, excluding the initial launch, is the vector $e_i-e_a$. On the other it is $e_a-e_i$. Thus the sum has zero net count at every home, even before taking means.

The upper hand approves at rates $d,q$ when empty and holding. Set $w=2dq$. On any contact with two upper ends, a particular direction has weight 2 out of 1,200 before the replies. Conditional on the full past with the half at $h$, the probability of a transfer on this direction out of $h$ is $w/1200$. The probability of a question at $h$ is $165/1200$. The expected number of these transfers therefore equals $w/165$ times the expected holding questions. This follows by conditioning on each next offer before receipt and summing. The expected stopping time is finite. At every history a route of at most five transfers to the sender has probability bounded below by a positive constant.

Take the measured contact Laplacian $L=3I-\mathrm{adjacency}$. At any home $h$ outside the source $b$ and its three partners, all three contacts have two upper ends. Hence

$$
  (V_{ai}L)_h=0.
$$

This remains true for a candidate location that touches one of the launches. Conditional selection of that launch cannot change the upper rates. This mean-value equation concerns counts during possession. It gives no law of motion for free material bodies.

### Five readings locate the source

Use $a=6,i=16$. The five numbers below were selected after examining the calculated contrasts. Neither the senders nor these five listeners share a pair or face with home 13.

| Listener | 2 | 7 | 15 | 0 | 1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sum | 56.5871820418180 | 56.5871825663754 | 56.5871822762426 | 56.5871822948120 | 56.5871821514423 |

For each proposed centre $b$, leave its value and the three values at its partners arbitrary. Extend by the mean-value equation everywhere else. Uniqueness follows from the maximum principle on this connected graph. The [reader](location.py) multiplies the extension matrix by 27 and checks all resulting equations in integers.

Restrict this matrix to the five listeners. For any row $u$ annihilating the restricted matrix, a competing set of readings $x$ must change in at least one entry by

$$
 \frac{|u x|}{\sum_j |u_j|}.
$$

Take the largest of the bounds from the cofactor rows, each checked by exact multiplication. For the other nineteen centres this exceeds $6.37\times10^{-9}$, with the smallest bound at home 12. The correct centre fits exactly by the mean-value equation. Each bound changes by at most the largest error in a reading. Errors at most $3\times10^{-9}$ therefore leave a strict separation. The first four readings alone admit arbitrary linear interpolation with a centre at any one of those four. This last tie concerns unconstrained linear fits.

With 13 identified, the values at 2, 7 and 15 are obtained from the values at 12, 14 and 18 by multiplying by

$$
 \frac1{27}\begin{pmatrix}6&8&13\\13&6&8\\8&13&6\end{pmatrix}.
$$

Invert this matrix and extend harmonically. The largest absolute row sum of the inverse is $203/39$. The subsequent averaging cannot enlarge the maximum error. Three readings therefore predict the other sixteen outside the centre, including the three partners. The [check](certificate.py) withholds these sixteen on every one of the 21 edges joining two admissible senders. The centre value is absent from every exterior equation.

### A control independent of the contact geometry

Suppose the next receiver and the duration of a stay have one fixed joint law at each holder, independent of how it arrived. Allow any irreducible transition matrix $K$ on the homes and any finite mean holding count at each home, including dependence of that count on the next destination. Every arrival renews this law. With the launch omitted, let $v$ be the row of expected visit counts in the two opposite journeys combined. Flow balance gives $v(I-K)=0$. Thus $v$ is proportional to the stationary row. Multiplying each column by the fixed mean count per visit preserves proportionality across journeys. Every matrix of these paired sums has rank at most one. Fixed changes of clock unit at individual homes make no difference.

Duet has **rank three** on the exterior. Use edges 1–5, 3–4 and 6–16 as rows and homes 2, 7 and 15 as columns. The determinant is $3.48356634\times10^{-11}$ to the digits shown. All nine homes are outside even the shared faces of 13. At the three listeners, replacing holding questions by ready ticks multiplies the columns by $q$. Using visit counts multiplies them by $3w/165$. Both replacements preserve rank. Three is the exterior upper bound by harmonic extension.

Adding the centre gives **rank four**. Use rows 0–4, 8–17, 9–19 and 10–11 with columns 12, 14, 18 and 13. The determinant is $1.63996138\times10^{-11}$. Four is the full upper bound by the same argument. Both nonzero tests survive absolute error $10^{-10}$ in every paired sum in the selected matrices. The [interval calculation](certificate.py) checks this after subtracting the first row and column from the others. The minors were selected after solving the model. Rank here counts independent mean profiles. It has no implication for spacetime dimension. A process with memory or with a different initialization on arrival remains possible.

## 2b · Observer comparison

### Predict every relay from one sender

Let $G$ be the inverse of $L$ grounded at sender $a$, with zeros restored on its row and column. The [integer check](reader.py) verifies $60G$ by multiplication. Write $E,F$ for the three coordinate columns of the sender's partners and the source's partners, respectively. Define $P_0=E^\top G E$ and $T=E^\top G F$. In these units $P_0=(27I+11\mathbf1\mathbf1^\top)/60$. For every admissible sender $T$ is invertible.

Let $P$ be the conditional return matrix, $N$ the sender's three mean ready counts, and $U=w H^a/165$ the scaled matrix of relay questions. At the three launch partners $U E=P$, since only their payments back can end a trip. In the grounded equations for $U L$ the only deviations from $E^\top$ lie at the four places touching the source, including the centre. Eliminate the centre by replacing its value by the mean of the three partners. This changes only the equations at those four places. It leaves three unknown residuals per row supported on $F$. Thus the modified matrix must be

$$
 \widetilde U=E^\top G+(P-P_0)T^{-\top}F^\top G.
$$

Restore the missing value by $H^a_{i b}=N_i/d-\sum_{h\ne b} H^a_{ih}$. Indeed the sender is empty throughout each excursion until receipt, and at every offer one home holds the spare. Its probability of a question equals the sender's probability of a question. The sender's ready count therefore has mean $d$ times the sum of all the relay means.

With calibration fixed, put $C=T^{-\top}F^\top G$. An absolute error $\epsilon$ per port probability changes an exterior estimate at $h$ by at most $(165/w)\epsilon\sum_j |C_{jh}|$. At the centre the corresponding bound is $(165/w)\epsilon\sum_j|\sum_{h\ne b} C_{jh}|$ plus the sender mean error divided by $d$. These are bounds on means at a stated calibration. Uncertainty in $d,q$ must also be propagated when estimated.

### Can a single fixed response serve all senders?

Test an exterior with uniform transfer weights and a fixed linear correction $F K F^\top$ to the ordinary grounded equations after eliminating the source. It may be directed. Require a unique solution with every sender grounded. Also allow a fixed linear relation between the source residence and the three neighbouring residences. Thus the model has a matrix and three weights to learn at sender 0.

The inverse identity for this correction gives $P=P_0+T M T^\top$ with $M=-(I+K F^\top G F)^{-1}K$. Both observed return matrices have unit row and column sums by [stationary balance](../radar/REVERSAL.md#why-the-means-agree). Since $T^\top\mathbf1=\mathbf1$, $M$ has zero row and column sums. The same holds for $K$ by inverting the identity. Between two projections off constants, $F^\top G F$ is independent of the ground. Indeed changing the ground adds a row and a column constant, equivalently a different potential offset for the same zero-sum currents. Thus $M$ is common. It is fixed by sender 0 since $T$ is invertible. The three residence weights are fixed by solving $(H^0 F)c=H^0 e_b$. The inverse exists by the interval calculation.

The [withheld predictions](README.md#one-source-different-journeys) fail. With fresh independent gates of the same single-question rate at 13 the same calculation agrees to within $10^{-9}$ throughout. A discrepancy in $P$ alone cannot be repaired by assigning longer holding times. The [common memory calculation](INVERSE.md) predicts both direction and timing.
