# Can an observer calibrate an interval by comparing arrivals?

**Two payments suffice for a comparison.** On [level-indexed repair v0.1](../../SPEC.md), one observer records which branch arrived first, or that both arrived before it could pay. Another observer can read that answer from one payment. At Level 202 we compared 241 settings of an 80-stage instrument. A single comparison gives an order. Repeating the delay at different places also constrains a ratio.

The ratio concerns the **sum of the delay changes** when the instrument advances from A to B, then from B to C. In any timing description with the local repeatability and monotone response specified below, the second sum divided by the first lies strictly between \(39/40\) and \(40/39\). There is no assumption of equal duration per contact. Proper time, the rate of a moving clock and the final law remain open.

[Small comparison](sweep.py) · [Contacts](paths.json) · [Native replay](acquire.py) · [Readings](trials.json.gz) · [Reader](balance.py) · [Tests](../../test_interval_balance.py)

[What can this instrument detect?](PASSAGES.md) An earlier payment changes a later comparison. A preset door can imitate the change. Two releases separate the two causes within a specified family of preparations.

## 2a · Give the receiver something to compare

In the [earlier exchange](../collective_current/two_remaining/EXCHANGE.md#when-even-both-endpoints-miss-the-difference), the entire journals at 0 and 11 agree even though a return takes a different route. Keep the door at 31 set to 0. Compare doors 0 and 2 at 18.

One control adds an extra unit at 6 and sets the initial door at 12 to 0. Observer 3 now sends a signal to 0. Its route starts outside the exchange. The journals at 3, 6, 9, 12 and 21 agree in both openings, as do Bea's journal at 11 and Ada's journal at 0 through her request. In the first opening Ada receives Bea's reply at credit 2 and the signal at 3. In the second those receipts reverse. The comparison survives reversed priorities. If the time between request and outside signal repeats, the second reply takes longer. The order itself needs no such assumption.

A second design starts both signals at Bea. It uses the same three extra units as the original experiment. On the first reference setting Bea pays along 11 → 14 → 13 → 2 → 7 → 8 → 5. The answer reaches 5 via Ada. On the short and long settings the entire journals at 0, 11, 14, 13, 2, 7 and 8 agree with the original five source locations. Yet 5 receives Ada first in one and last in the other, paying in between. An explanation using only those seven books cannot predict that order in both cases. This is a new preparation, including a different first door at 31.

### Why a coincidence need not mean equal times

Change the response setting \(i\), reference setting \(j\) and detector position \(d\), each from 0 to 2. At Level 0 the detectors are 5, 8 and 7, with outside readers 16, 25 and 20 respectively. A coincidence means two receipts before the next issue. It remains a coincidence when receiver priority reverses. A separate setting puts one label on each arm. The first payment out carries either arm's label or both, allowing the outside reader to distinguish the three results.

Code the response arriving first as \(-1\), a coincidence as 0 and the reference arriving first as \(+1\). The prediction was

\[
 \operatorname{sign}(i-j+d-1).
\]

Here is a calibration that uses six coincidences. Suppose for this calculation that zero means exact equality of \(s_i-r_j+o_d\). Use \(s_0=r_0=0\) and set \(s_1=1\) by choosing units, with the positive orientation from the reading at \((1,0,1)\). The triples 001, 111 and 221 give \(o_1=0\), \(r_1=1\) and \(r_2=s_2\). The triples 100, 210 and 012 give \(o_0=-1\), \(s_2=2\) and \(o_2=1\). This predicts a seventh coincidence at 122 and all remaining signs. The apparatus was designed for this comparison. The table agrees in all 27 settings at each of Levels 0 through 4, including ordinary and reversed priority with and without the chosen labels. Levels 1 through 4 use separate rings with only two extra units.

Now let any difference of magnitude at most 1 give a coincidence. For **every** \(0<t<4\) use

\[
 s=(0,t,4),\qquad r_j=2j,\qquad o_d=2(d-1)+1-t/2 .
\]

The difference is \(2(i-j+d-1)+(-1)^i(1-t/2)\). The final term has magnitude less than 1. Every reading survives and \((4-t)/t\) can be any positive ratio. The small comparison alone cannot establish equal intervals.

## 1 · Repeat the change along one path

Use one resident unit at each working register and just two extra at the fork. Set its first two doors to launch down disjoint paths. All other working registers start with no spare. There is no further grant, hold or control action. On the test path choose \(2n\) separated stations. At each station the three settings mean

* A sends straight on.
* B pays a neighbour that sends back, then sends on.
* C uses the same neighbour, which first pays a second neighbour and hears back before returning the payment.

In B and C the side door immediately precedes the onward door. The neighbour has the corresponding order for C. All these side contacts are distinct and outside both paths. Each extra return is funded by the arriving payment itself. The test path has \(4n+2\) contacts before any returns, the reference \(8n+2\). Replacing A by B or B by C adds two contacts. Equal numbers of A and C therefore balance the two lengths.

This also gives a finite prediction for arbitrary settings. Until the first arrival at the join, each branch has one extra unit. Every next receiver on that branch pays at its next opportunity. The lanes alternate, so the shorter chain arrives first, and equal lengths give a single intake. In a strict comparison the join's first payment goes out before a second intake. Thus the sign is determined by the number of C settings minus the number of A settings. This deduction uses the service rule to predict the records. The observer reads no service index. The test checks the construction and its predictions. It supplies no independent physical duration for a service.

At each size use all B, and all cyclic shifts of three words. The middle word has \(n\) A followed by \(n\) C. For the early word replace the first C by B. For the late word replace the last A by B. Each measured imbalance is just one return. The exit has four free contacts, so the first outward payment cannot come back before the second arrival. The two pulses carry distinct labels from the first working registers along their branches. Three other labels stay away from both paths during the comparison.

## 2b · What the two observers agree on

The join uses incoming slots, payer identities and whether it issued between receipts. The outside reader uses the labels on the join's first outward payment. Both readers see the same classification for every setting. The reader always receives a payment, including for a coincidence. No selection on successful detections is needed.

| Level | Fork | Join | Outside reader | Stages | Early / together / late | Open interval for the ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 1 | 1 | 149 | 150 | 4 | 4 / 5 / 4 | 1/2 to 2 |
| 2 | 1 | 615 | 612 | 8 | 8 / 9 / 8 | 3/4 to 4/3 |
| 3 | 1 | 2439 | 2436 | 16 | 16 / 17 / 16 | 7/8 to 8/7 |
| 4 | 1 | 9735 | 9732 | 32 | 32 / 33 / 32 | 15/16 to 16/15 |
| 5 | 1 | 36869 | 36892 | 64 | 64 / 65 / 64 | 31/32 to 32/31 |
| 202 | 114405 | 115315 | 115318 | 80 | 80 / 81 / 80 | 39/40 to 40/39 |

### Which timing descriptions do the records constrain?

Use one local comparison scale at the join. The argument needs two conditions.

1. For a transfer before the join, its contribution on that scale repeats when the directed contact, both local openings and both local histories repeat through issue and up to acceptance. Handling can depend on the sender's history. Include it with the outgoing leg. Stop at the last issue on each branch.
2. With the reference and terminal contacts fixed, later release on the test branch cannot give an earlier category at the join. The boundaries between categories can be unknown and asymmetric. Nothing requires a coincidence to mean identical release times.

The first condition permits different costs at every station and dependence on prior receipts, holdings and local hand. The replay checks which inputs actually repeat. No installed reader mark or pair page enters either branch before the join. In each traversal the checker matches the incoming and outgoing entries from the start of each book. For every transfer it compares the sender's prefix through issue and the receiver's prior prefix. At each end the opening hand is included. Other opening data are fixed. Every transfer touches at most one adjustable stage. The list of inputs for a stage depends only on its setting. All remaining inputs repeat unchanged. Thus under condition 1, adding consecutive time differences along the path gives a constant plus one contribution per stage. This argument would fail for a local oscillator advancing in silence, an unrecorded change to a contact or a conversion to the join's units that varies with other settings.

At stage \(k\) let \(a_k\) be the change from A to B and \(b_k\) the change from B to C. Write \(X=\sum a_k\) and \(Y=\sum b_k\). Relative to all B each A subtracts \(a_k\) and each C adds \(b_k\). By condition 2 every early word gives a strictly negative difference, every late word a strictly positive one. Summing each set of rotations gives

\[
 (n-1)Y-nX<0,\qquad nY-(n-1)X>0 .
\]

These imply \(X,Y>0\) and \((n-1)/n<Y/X<n/(n-1)\). No comparison of clock origins across releases enters the sums.

**The interval is sharp.** Take every \(a_k=1\) and every \(b_k=r\). Let \(z=n(r-1)\). The two observed ties are at 0 and \(z\). The early and late words lie at \(z-r\) and \(z+1\). A monotone detector can fit all four readings exactly when the two ties lie strictly between the outer readings, which gives the same open interval.

**One stage can still be arbitrarily uneven.** Set every increment to 1 except \(a_1=\epsilon\) with \(0<\epsilon<1\). A word's difference from all B is its number of C minus its number of A, plus \(1-\epsilon\) if it starts with A. A detector accepting the interval \([0,1-\epsilon]\) gives every observed result. The first stage's ratio is \(1/\epsilon\).

### Allowing imperfect repeatability

Let \(X>0\). Suppose the difference from all B includes a residual of magnitude at most \(E\) in each early or late release. This can include a change in the reference. Each sum of rotations changes by at most \(2nE\). Under the same monotone comparison the necessary interval becomes

\[
 1-1/n-2E/X < Y/X < \frac{n}{n-1}(1+2E/X).
\]

The rotation experiment does not bound \(E\) in physical units. For example, take any compatible dates with the reference at zero. Keep the negative dates and multiply all positive dates by ten. Every comparison of event order survives. An identical process assigned a duration on one side of zero and then on the other can differ by a factor of ten. A fixed detector response with its acceptance interval transformed by the same increasing map gives the same categories. Such an assignment violates repeatability. More orders alone cannot exclude it.

The order and the matching reports are measured. The bound describes a class of reconstructions of those reports. Testing repeatability in one proper clock scale and separating handling from propagation still require independent instruments. Increasing the number of stages narrows the interval here. The data give no dependence of a physical constant on sphere level.

## Domain and replay

The [path list](paths.json) gives the test route, reference route, station triples and outward route in that order. Each address is twice the triangle name plus its lane. The first five preparations settle whole spheres. At Level 202 use the [interior contact certificate](../collective_current/two_remaining/joint_sphere.py) around home 65535. Give every working register outside the apparatus its resident unit only. Use the same physical collectors and protect the selected working sources. Exterior hands are immaterial.

Both absorbing regions, of radii 144 and 150, settle. The farthest issuer in every run is at distance 129. No issuer can touch a truncated edge. By induction on service, the exterior has no spare to send, the interior uses exactly the complete opening's contacts and the two runs agree with the extension until settlement. This proves the reading on that prepared Level 202 sphere without evolving the inactive exterior. It says nothing about typical initial conditions there.

Run these commands here with Python, NumPy and a C11 compiler.

* `python -IB sweep.py` repeats the small comparisons.
* `python -IB acquire.py` repeats all 618 settings, reverses work order and receiver priorities for the second run, checks the local histories and compares the saved bytes.
* `python -IBS balance.py` checks the archived readings with the standard library. The uncompressed SHA-256 is `54103027072d63fb59bda7a7ffdf4b4f305df18562e951216c0de1ea2c4a31e8`.
