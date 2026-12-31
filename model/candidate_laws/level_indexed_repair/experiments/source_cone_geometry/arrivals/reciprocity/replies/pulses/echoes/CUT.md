# Can one comparison of last doors date a payment?

**Yes, when both trees of payments are present.** From triple 103 as reference, the two paths date 146 of 500 later appointments exactly at either priority. They decline the other 354. A follow-up using at most four successive calls recovers all 500. The calculation uses no phase fitted to the interval and no running count of all intervening calls.

This is level-indexed repair v0.1. The final law remains open. The clock reads relative appointments on the [funded preparation](BRANCHES.md). Its signal is a comparison made from several books. It does not give 527 a new entry or measure proper time.

## 1 · What is available

[Plan before extracting the internal books](CUT_PLAN.md) · [Reader](cut_clock.py) · [Replay](cut_settle.py)

The complete Level 3 openings, seed 61081, placement one and both priorities are those of the [two path test](BRANCH_PLAN.md). The [additional prefixes](interior.json.gz) have SHA-256 `42f6703ecc4e43e41ebe84b1a61d0e3354e4e02a94655866c419cea0833e229c`. The replay compares both traversals, all four original settlement fingerprints and the three original books byte for byte.

## 2a · Select events by the payments themselves

Root the left tree at 520 and the right at 524. Their common parent is 527. Just before a triple of issues at 527 find the root's payment in the preceding intake. Match its issue by contact, ordinal and payload. At the root find its batch of issues containing that ticket. Ask for the payment of every child in the immediately preceding intake. Follow each back in the same way. Stop at the leaves. An absent ticket refuses that tree.

For each matched batch keep only its **last issue door** and **which children it paid in that batch**. Remove the ordinals, payloads and local dates before computing the phase. Each site on a tree begins with one resident, spends every incoming unit above that resident on its next visit and has at most three such units. Thus consecutive issues form just one batch. A matched parent payment implies a nonempty batch. Its preceding intake was the immediately preceding opportunity on the other lane. A silent visit cannot carry that match.

## 2b · A phase at a boundary of shared events

Use the [harmonic weights](BRANCHES.md#why-these-particular-rates-follow-from-the-repair) \(x=(3I-A)^{-1}e_j\) for the first or the second site \(j\) in path order from collection. Give exterior destinations weight zero in the following **fractional** calculation. The chosen exit's unit weight in the conservation proof makes no difference modulo one.

At each site \(u\) include its entries through the end of the matched batch. If its last door was \(b_u\), and \(v(u,k)\) is the destination at door \(k\), read
\[
 P_j=\sum_u\sum_{k=0}^{b_u}(x_u-x_{v(u,k)})
     +\sum_{u\to v\ {\rm outward\ in\ the\ matched\ batch}}x_v
     \pmod 1 .
\]
Outward means from a parent to a child on the device. All the quantities after matching come from the retained reports and fixed contact table.

**Why the outward payments count.** The selected ends form a cut through the books. An internal child has reached the end of the batch that supplied its parent. The parent has received that batch's payment. The parent's last batch can itself pay the child, but the child's selected end precedes this receipt. On this edge the only unmatched internal issue in the cut is exactly that last outward payment, if made. The child has received all earlier outward payments by its selected end, since its selected visit immediately precedes the parent's. The spendable stock at each selected end is zero. In the conservation sum \(H\) the missing credit must therefore be represented by the child's weight in transit. The first sum is the correction for the next door, since a whole turn of three doors contributes an integer.

**What cancels.** Select two complete trees \(N\) appointments apart. Every site lies at a fixed depth in this comparison. Its two matched batches are \(N\) local opportunities apart even when it misses intermediate visits. Every exterior working contact therefore sends \(N\) inputs between its cuts. Internal payments cancel with the in-transit terms, and each selected exit subtracts an integer. The two readings satisfy
\[
 P_j(\mathrm{later})-P_j(\mathrm{earlier})=-N x_1\pmod1.
\]
Only the proof uses the alternation of lanes. The measured endpoints are found by ticket matches. Nothing here assumes a time per lane visit.

### Availability and errors

Among the first 990 appointments at 527, each priority gives the following counts.

| Preparation | Both | Only left | Only right | Neither |
| --- | ---: | ---: | ---: | ---: |
| Active branches | 275 | 280 | 251 | 184 |
| Straight control | 212 | 343 | 344 | 91 |

The first joint report in the calibration interval is 103 in each opening. Compare every complete tree through 940 except that anchor, once per weight choice. On the active branches all 2,050 phase comparisons agree. Omitting the in-transit terms breaks 388. In the control the figures are 2,106 and 288. These counts are per priority.

Matching uses the original ticket numbers. The [reserve check](RESERVE.md) shows where those numbers carry the date and how losing exterior payments can misdate an interval. At [527 alone](OUTSIDE.md) the detector can instead use a stretch of payers from an unknown starting call.

Lookup by the four phase differences gives \(N\) modulo 15,408 with the active branches and modulo 144 in the control. For appointments 441 through 940 take the smallest positive answer. With the branches all 146 joint readings are correct. In the control all 107 joint readings wrap and give a wrong answer under this convention. The calculation has no information about whole periods before the first reading.

### How many calls must the reader keep?

This check follows inspection of the gaps. Keep only the first-site charge from each arm. At the requested end give the reader the last four calls, with missing reports marked. Each arm uses its last success. If it is \(k\) calls old, add \(kx_1\) to the elapsed phase for that arm. The two successes need not coincide. The two denominators 144 and 107 are coprime. The resulting pair dates all 500 requested intervals at each priority. With three calls the same method refuses 19 and dates 481 correctly. In the control four calls cover all 500 but the decoder wraps on every one. The rule uses the age within this short list, the initial reference and the stated bound on the interval.

## 1 · Can the readable component disappear on longer devices?

There is a uniform lower bound for each arm considered separately on the ideal family in [the rate calculation](BRANCHES.md#what-changes-in-a-longer-family). It is conditional on the specified tree and external supply, including enough previous visits to trace the entire depth. It makes no claim that both trees must succeed together or that a given sphere supplies arbitrarily long paths.

For a tree of \(s\) sites let \(p=(3I-A)^{-1}e_1\). On any \(N\) complete turns the number of missed payments along **any one** directed door of site \(i\) differs from \(Np_i\) by at most 12. To extend the earlier conservation proof to an internal door, use \(x=(3I-A)^{-1}e_i\) and add one to the destination value used in the correction for that door. Each traversal costs one in the sum regardless of whether it leaves the device. The degree-three sites may include the target, so their weights sum to at most \((1+2)/3=1\). The others sum to at most one as before. The bound \(6\sum x_u\le12\) follows.

For each root appointment, failure requires at least one of the \(s\) inward payments, at its depth offset, to be absent. Count every such absence even if an earlier failure hides it. By the union bound the successful fraction is at least
\[
 1-\sum_i p_i-12s/N .
\]
The sum on a finite device is bounded by the infinite sum, because extending the tail increases each continued fraction. On the left this sum is \(\alpha/(1-\alpha)<0.619\), with \(\alpha=(3-\sqrt5)/2\). On the right put \(z=(4-2\sqrt2)/3\) and \(y=1/(8/3-z)\). The second site has weight \(z/(3-z)\), each following even site has \(zy\) times the preceding even weight, and each odd site beyond the first has an extra leaf at one third of its weight. The sum is
\[
 \frac1{3-z}+\frac{z}{3-z}\frac{1+4y/3}{1-zy}<0.670.
\]
Thus as \(N/s\) grows, each arm separately provides a nonvanishing phase comparison. In detail let \(Z_t=\exp(-2\pi i P_j(t))\) for a success, zero for a refusal. Multiplying by \(\exp(-2\pi i t x_1)\) aligns all the nonzero terms exactly. Their mean has magnitude equal to the success fraction. This proves a line for the **matched reports**, distinct from the single incoming bit whose limiting Fourier amplitude was left open.

### How much of the tree matters?

For the first-site charge \(x=p\), every successive spine ratio is below \(1/2\). Beyond spine position \(r\ge2\) the total weight, including the attached leaves, is at most \((4/3)2^{-r}\). Each omitted door correction has magnitude at most \(3x_u\) using the integer exit convention in the conservation proof. Each omitted outward term costs at most the receiving site's weight. If a complete report is available, discarding the tail including transfers into it changes the phase by at most \((16/3)2^{-r}\) cycles in circular distance. This is a precision bound for a truncated reading. It does not make an unsuccessful full match a success.

The [three individual receipts](INTAKE.md) distinguish the input weights even when the fractional phases agree at complete turns.

Run `python -IB cut_settle.py` for the native replay and `python -IBS cut_clock.py` for the comparison and its controls.
