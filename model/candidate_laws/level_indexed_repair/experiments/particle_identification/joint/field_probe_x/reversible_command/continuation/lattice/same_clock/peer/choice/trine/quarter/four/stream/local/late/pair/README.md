# Two readings for three units with immediate grants, four with uncertain timing

**2a · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-bits-local) · [First trials](books.json.gz) · [Joint test and controls](follow.json.gz) · [Audit](check.py)**

Observer 0 can ask either of two questions about four preparations. Each question gives one bit and hides the other, even when 0 keeps every payment entry and the reports from 5. **A third schedule reads both in one run.** The direction of two payments is enough. A single qubit cannot represent this full comparison.

**Timing matters.** The split grants below follow the named entries immediately. A delay invisible in 0’s book can change both answers. [Four units together](../WAITS.md) restore the two readings without a timing signal and are optimal if two silent half-visits are possible.

## What 0 can do

Use [preparation A](../../FORECAST.md#what-was-withheld) on bounded Level 202 with seed 1478. After clearance, grant two units at the sites in one row and let them clear. The laboratory knows the row. The grants cause no entry at 0. The same 87,706 earlier entries, including the marks received from 5, precede every question.

| Sites receiving the two units | First answer X | Second answer Y | Joint record at 0 |
|---|---:|---:|---|
| 19 and 19 | 0 | 0 | pay, **pay**, receive, pay, **pay**, receive, pay |
| 19 and 29 | 0 | 1 | pay, **pay**, receive, pay, **receive**, pay, pay |
| 19 and 23 | 1 | 0 | pay, **receive**, pay, pay, **pay**, receive, pay |
| 23 and 14 | 1 | 1 | pay, **receive**, pay, pay, **receive**, pay, pay |

Count 0’s entries from the first new payment. A receipt means 1 and an issue means 0.

* **X alone.** Give 0 one unit, then another just after the first entry. Read entry two.
* **Y alone.** Give both units together. Read entry four.
* **Both.** Give one unit at the start, one after the first entry and one after the fourth. Read entries two and five. The two funding cuts inside the question are completed issues on every trial.

The last question pays 3 twice, 5 twice and 7 once, with one receipt each from 3 and 5. Every channel total stays fixed across the four preparations. Both priorities and both service traversals give the four answers in the table. Reversing priority can change the order of two arrivals on the Y-only question. The direction at the specified entry survives.

**Example.** On 19 and 29 the joint record begins with payments to 3 and 5, a receipt from 3 and a payment to 7. Next 0 receives from 5. On 19 and 19 the first four entries agree, then 0 pays 3 before that return. With X fixed, 0 can still measure Y. Conversely, at either Y there are two different X readings.

## Why two units cannot read both

Allow positive whole units at 0 only. After starting, each grant can be triggered by any new local entry. No separate duration, remote report beyond the registered readings or signal of silence is supplied. With one unit the complete record at 0 is identical across all four choices. It has five entries. Consequently feedback with a second unit reduces to choosing a fixed one of those five entries, or giving both together. Randomizing over these options adds no perfectly identifying schedule.

| Two-unit schedule | What the full reply distinguishes |
|---|---|
| Two from the start | Y |
| Second after entry one | X |
| Second after entry three | Both bits 1 versus the other three |
| Second after entry two, four or five | One common response |

The [reader](check.py) compares ordered words, marks on every receipt, reported first doors and direct registers. It verifies each grant at a completed local service. The first-unit prefix is common, so a choice of stop cannot smuggle in a preparation label. Even with an equal lottery over the four rows and arbitrary guessing, the best two-unit success is 1/2. The joint experiment attains one with three units. The lottery is a way to score the test.

## A dimension bound for any proposed quantum calibration

Suppose each preparation is represented by a density matrix on one $d$-dimensional space. The question may use an extra apparatus in a fixed initial condition and arbitrary processing, but all dependence on the preparation must enter through that matrix. Group its final decisions into four positive effects $E_i$ with $\sum_i E_i=I$. With equal scoring weights the success is bounded by

$$\frac14\sum_i\operatorname{tr}(E_i\rho_i)\le\frac14\sum_i\operatorname{tr}E_i=d/4.$$

Here each $\rho_i\le I$. The joint question identifies all four rows exactly, so $d\ge4$. Even if the joint question is excluded, each pair of preparations is separated with certainty by X or Y. A positive effect bounded by the identity must act as identity on the support of a certain yes state and as zero on that of a certain no state. Thus the four supports are pairwise orthogonal. Four orthogonal labels also suffice for every fixed experiment in this panel. An additional preparation-dependent memory would count as part of the information supplied to the detector.

This is a test of the proposed representation, **not a derivation of probabilities**. A classical four-label description fits. The two exact readings are jointly accessible even though a two-unit observer cannot buy both. The argument concerns the complete panel and allows qubit descriptions of smaller experiments.

## How we checked

The menu came from a search on the known cyclic routes. We predicted two three-unit questions before their native releases. Giving one then two after entry one returns X at entry two. Three together returns Y at entry five. Giving two then one after four entries separates 00, 10 and the pair 01/11. After checking those records we forecast and tested the joint and cheaper readings. These are interventions on a known opening.

As a separate check, the first three-unit question, [22 further grants](../again/README.md) and the second question run on one continuing history. The second payment words agree with those on a separate copy at every station. The reported dates of 5 advance by five. The direct three-unit joint reading needs no distributed restoration.

Run `python3 -IB check.py` for the archived comparison and `python3 -IB acquire.py` with the simulator to regenerate both traversals.
