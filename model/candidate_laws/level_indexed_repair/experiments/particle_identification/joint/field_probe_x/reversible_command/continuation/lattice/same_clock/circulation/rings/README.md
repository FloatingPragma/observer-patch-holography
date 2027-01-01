# Two current loops in ordinary settlement

**2a and 2b · Level-indexed repair v0.1, complete Level 1.** The two observers on a shared contact each date two loop currents by their own receipts. Squaring and adding the currents fails a reflection test at **all 102 contacts shared by two six-edge circuits on all 22 openings**. Grouping receipts in threes passes the short pooled test but fails a wider one. The [predictions on eight new openings](PLAN.md) held at the opposite intake priority.

## The reading

Start every working register with four units. There are no subsequent grants, inserted marks or selected return waits. Compare the [ordinary books][archive] by matching the issuer, recipient and ordinal of each payment, checking its payload. The contact table gives 54 simple six-edge circuits. Of 234 working contacts, 102 belong to two such circuits, 120 to one and 12 to none. For example, observers 0 and 7 share the circuits through 0–7–2–13–14–9 and 0–7–4–19–22–17.

At each receipt of observer 0 take its book through that entry. Follow the latest incoming payment on each side of the chosen circuit back to the matching issue. Continue backwards from each prefix found this way. At each register keep the longer of the two prefixes reached from opposite sides. A repeated vertex cannot extend an earlier prefix. The [reader](check.py) checks that every included receipt along the circuit has its issue included. Other contacts contribute to local order but are excluded from these paths.

For every register on the circuit count issues in this prefix to the next register minus issues to the preceding one. Sum over the circuit. Full door turns cancel. Call the two sums $J,K$ and set $Q=J^2+K^2$. Observer 7 conducts the same comparison starting from its own receipts. Comparing the books is retrospective. There is no shared origin or price per receipt.

## Reflect a difference

Let $D_i=Q_{i+d}-Q_i$ on one observer’s book. Reflect through the receipt halfway between $i$ and $i+(k+1)d$, for odd $k$. If the square is a time-even scalar on this grid, the reflected difference is $-D_{i+kd}$. A stationary reflection-positive description requires the average of **$-D_i D_{i+kd}$** to be nonnegative. For example, observer 0 on opening 2942 reads $1,2,1,1,2$ at receipts 3–7. At $d=1,k=3$ this contributes $-1$.

Use every complete window once at both endpoints. The entries below give sums of reflected products. All three possible starting offsets enter the stride-three tests.

| Openings | Windows at $d=1,k=3$ | $d=1,k=3$ | $d=3,k=3$ | $d=3,k=7$ |
|---|---:|---:|---:|---:|
| First six archived | 624,449 | −5,104,754 | +217,193 | −51,396 |
| Other eight archived | 829,964 | −6,924,044 | +317,335 | −80,152 |
| Eight new | 830,323 | −7,532,424 | +301,833 | −38,278 |

**Changing the loop weights.** At stride one and lag three, for each contact pooled separately within each panel, every nonzero real combination of $J^2,K^2,JK$ fails. Write $L=D_i$ and $R=-D_{i+3}$. The reader checks positive leading minors of the three-by-three matrix for

$$
-2\sum LR-\frac1{32}\sum(L^2+R^2).
$$

The strict negative reflection sign also holds for every such quadratic of the **changes** of the two currents over a receipt gap. Here the gap reading is treated as time-even under reflection about the central gap. For $J^2+K^2$ itself the margin above holds even on each individual contact and opening, combining its two endpoints.

These are exact exclusions for the specified finite window distributions. Windows overlap, and longer books contribute more starts. A finite empirical average alone cannot exclude a stationary stochastic source with sampling fluctuations. A different sampling measure, a clock with unequal intervals or a different action of reflection on a causal history needs a separate test. The results give no particle energies.

Run `python3 -IB check.py` with NumPy for the archived panels. Add `--native` with a C compiler to settle the new panel in memory and compare each run against the scalar reference implementation.

[archive]: ../../../../../../../../../collective_current/two_remaining/tickets.json.gz
