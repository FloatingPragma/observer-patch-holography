# Which comparison survives an exchange of roles?

**2a and 2b · Same q97 prefix through U86.** Keep 16 and 33
paying three at every opportunity. Change which neighbours can
keep up. Here are three successive blocks in each of four books
on the [two short sources](README.md), with no restart.

| Neighbours kept supplied | Receipts at 16 | Receipts at 33 | Issues at each |
|---|---:|---:|---:|
| 7 and 29 | 255 | 219 | 255 |
| All four | 255 | 255 | 255 |
| 52 and 54 | 211 | 255 | 255 |

These are additional preparations, with a new initial purchase at
both readers. Replaying both sender orders and independently applying
the payment rule give the same two local books in each case.
This is a follow-up after calculating the counts independently.

## A conditional uniqueness result

Each observer's receipt clock still advances once per incoming
payment. Consider how the two observers might compare the duration
between the last receipts of successive intakes. Use only their
own cumulative receipts C and issues D, in a fixed affine reading

    origin + p [ β C + (1−β) D ].

Allow different positive scales p and different fixed weights β,
free origins and bounded errors per close. Require the comparison
to respect the order of every matched payment for **every finite
length** of the three blocks below. Then **the two prices agree
and both receipt weights vanish**. Up to a common unit and origins
the comparison must count issued payments at these closes.

This result concerns checks at the ends of intakes with all three
issues occupied. It gives no clock between the entries. A finite
sample alone permits other weights. A varying rate, history-dependent
phase or different clock observable lies outside the assertion.

## Construction

Start just after U86. For blocks of n exchanges give each of 16
and 33 **9(n+2)** units once. At each designated neighbour in
the table, top up only the shortage to stock four before it can
pay. Then run the ordinary rule. At every other working station
outside the measured pair the holding is bounded by the larger
of four and its initial holding. Each pays up to three extras,
keeps one and receives at most three before its next opportunity.

Write Xᵢ = U(86+i) and Wᵢ = V(85+i). V85 already precedes the
purchase by three local issues at 33. The next intake starts with
a payment from 16. Each measured reader issues a triple even when
its other neighbours fall short. Thus every exchange gives

    Wᵢ < Xᵢ < Wᵢ₊₁ < Xᵢ₊₁.

Count blocks between indices 0, n, 2n and 3n. At 33 shifting
each boundary past its following triple leaves both interval
counts unchanged. For stock accounting include the grants on
the corresponding side of the cut. The local identity is

    D = C + grants − change of stock.

This is the singleton case of
[Network.balance_books](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/PayRule/RegionBalance.lean).
The [grant rule](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/PayRule/Settlement.lean) permits finite
natural amounts. The [service ledger](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/PayRule/Service.lean)
tracks the lane payments with no extra messages inserted.
There is no infinite run in the argument. Each preparation uses
a finite budget and clears after funding stops. Arbitrary n refers
to the mathematical rule. The native engine has finite stock
and tape limits.

## Why each shortage must grow

Use the following paths in the [saved roster](books.json.gz).
The reader checks the doors and the empty incoming slot at 229.
Only the first path is needed in the first block and the second
in the last. None of their intermediate sites gets a top-up
in the block where it is used.

    33 ← 54 ← 75 ← 104 ← 137 ← 102 ← 139 ← 178 ← 225 ← 182 ← 229
    16 ← 29 ← 48 ← 73 ← 50 ← 77 ← 106 ← 143 ← 182 ← 229

Between two cuts just after the odd lane has paid, count n
opportunities at each site. This counts operations only. Let
mᵢ be the number of missing payments toward the previous site
on the path, out of n possible. Use n for the missing input
at the far end. Site i starts with stock Sᵢ. Its cycling hand
and the one retained unit imply

    3(n−mᵢ) − 2 ≤ issues at i ≤ 3n − mᵢ₊₁ + Sᵢ − 1.

The left inequality follows because each complete triple pays
every door once. See the [cyclic counts](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/PayRule/Stop.lean).
On these paths Sᵢ ≤ 4. Hence 3mᵢ ≥ mᵢ₊₁ − 5 and

    m₁ ≥ n/3ᵈ − (5/2)(1 − 3⁻ᵈ),     d = 10 or 9 respectively.

The stock bound and the two paths suffice. This conservative
bound becomes informative at larger n. At n = 85 the two
measured shortfalls are already 36 and 44.

## Why the weights are fixed

The difference between corresponding dates Wᵢ and Xᵢ is bounded
independently of n. Indeed Wᵢ < Xᵢ < Wᵢ₊₁ and the last gap spans
three issues, one to three receipts and bounded errors. One extra
return is funded at the end. Thus durations of corresponding
blocks differ by a bounded amount for all n.

In the middle both nominal durations are 3n times the respective
prices. Therefore the prices agree. In the first block the
nominal durations then differ by p times β at 33 times its
shortage. That shortage grows without bound, forcing β at 33
to vanish. The last block forces the same result at 16.
Conversely put Wᵢ at 3i and Xᵢ at 3i+1. All other events can
be inserted in causal order. This proves compatibility with
free positive delays. It imposes no global clock.

The counting argument here is a deduction from the service
rule and the verified paths. The linked Lean results cover
ledger and service identities. The timing deduction is given
above in ordinary mathematics. Assigning a physical duration
or extending prices through [incomplete groups](../../counts/README.md)
requires a separate test.

Run `python3 -IBS blocks.py` for the [purchase lists and local
records](blocks.json.gz) or `python3 -IB blocks.py --native`
for both native sender orders through settlement.
