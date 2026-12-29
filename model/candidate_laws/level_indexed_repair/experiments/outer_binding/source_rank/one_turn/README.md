# How much can one source turn change at twelve detectors?

On a complete Level 0 sphere, turn the next paying door at observer 0 by one position. Give the same donor the same number of grants on each arm, then allow all outstanding work to reach the fixed collectors. **At most one deposit changes destination, at any dose.** The destination pair can change with the donor and dose. On each of three openings the twelve observers measured eleven linearly independent differences, the maximum possible for twelve counts with a fixed sum. [Bilateral transfer records](books.json.gz) · [Independent reader](read.py) · [Replay](replay.json)

## What the observers measure

**1 and 2a · Retained local setting and shared detector counts.** Select the twelve working receivers three contacts from 0. Each parks every receipt through the end of the trial and counts on its own local receipt clock. There is also the ordinary collector, beyond these shutters. Each of the ten interior donors is tried on fresh copies of the same opening. Prepare one vacancy at the neighbour that 0 would pay first. Fill it either by a direct admission or by admitting one grant at 0 and making that first payment. Both arms now have one resident at every working station. Every other paying door agrees. The neighbour records how its vacancy was filled.

For each donor release 64 successive one-grant probes, reading the cumulative counts after each clears. Bring the total to 1,024 and read again. On seed 2713, for example, give all 1,024 grants to 0. Observer 7 counts 86 new deposits on the direct arm and 85 on the turned arm. Observer 31 counts 85 and 86. All ten other receivers agree. Then give the direct arm a corrective grant at 0 and the turned arm a corrective grant at its neighbour 5. The corrective grants arrive at 31 and 7 respectively, bringing both tallies into agreement. A new grant from donor 3 follows the same paid contacts to 9 on both arms. These comparisons use local tickets, without synchronized clocks. [Acquisition](acquire.py) · [Selection and held opening](PLAN.md)

| Opening | Cumulative comparisons | All detectors agree | One deposit changes destination | Independent difference patterns |
| --- | ---: | ---: | ---: | ---: |
| 1879 | 650 | 418 | 232 | 11 |
| 1901 | 650 | 432 | 218 | 11 |
| 2713, held opening | 650 | 383 | 267 | 11 |

Successive cuts on one opening share their history. The independence in the last column is linear independence of measured vectors. Each nonzero vector has a $-1$ at one receiver and a $+1$ at another. The rank equals the size of a spanning forest in the graph of these pairs. After compensation, every one of the thirty fresh donor challenges gave the same local sequence of issuing and receiving contacts on both arms.

## Finite count theorem

Assume a finite contact graph with fixed working contacts, a fixed set of terminals that never issue, and a path from every working station to a terminal. Each working station starts with one resident. Given an extra unit it may legally pay its current door and advance cyclically. Continue each exposure to clearance. The theorem concerns the paid amounts and destinations. Other journal contents can retain the preparation history.

1. **Clearance is independent of legal service order for these counts.** There are finitely many units. If a station could pay infinitely often, each of its doors would be paid infinitely often. Following a path would deliver infinitely many grants to a terminal, a contradiction. For uniqueness, compare two complete legal schedules. If a station were the first to pay more times in the first schedule than in the whole second one, then its own outgoing count immediately beforehand would equal its final count in the second schedule. Its incoming count could be no larger, since every neighbour had so far used only a prefix of its second schedule's cyclic issues. Thus its holding would be at most its cleared holding, one. It could not pay. Reversing the schedules proves equality of all issue counts, hence the same final paying doors and terminal deposits. A later admission may be supplied initially and its service postponed by following the original legal schedule before clearing the rest.
2. **Couple the experiments by one paid transfer.** Write $s$ for the changed station and $v$ for the neighbour it would pay before its one-step turn. Supply the same arbitrary batch $D$ on both arms, plus one extra grant at $s$ on the direct arm or at $v$ on the turned arm. Allow the direct arm to pay $s$ first. Both then have exactly the same working doors and holdings, including the terminal totals. Their complete terminal totals therefore agree. This step compares mechanical continuations. The ticket at $v$ still distinguishes the two preparations.
3. **Put the correction last.** Clear the common science batch first on each arm. Each remaining supplementary grant must finish as exactly one deposit because every working station is again at its resident holding. If $C_0,C_1$ are the two science count vectors and $a,b$ are the respective corrective destinations, then $C_0+e_a=C_1+e_b$. This proves the bound prospectively for every batch. Reading the two corrective destinations identifies the exact earlier difference retrospectively. A fresh single grant from the same donor now follows the same route on both arms.

With $k$ changed three-door settings, join the openings by $k$ single-site changes, reversing the comparison for a reverse turn as needed. The half-sum of absolute count differences is at most $k$. On the selected two-turn control, four grants at 0 change the counts by $-1$ at 9 and 25 and $+1$ at 19 and 31. Two relocated deposits exclude every single-turn explanation with the same opening, dose and shutters.

## What this tests for OW-20 and OW-31

A one-time local turn can give an extended response across preparations. At fixed shutters, however, its change in the **fraction** of an $N$-unit exposure collected at any one address is bounded by $1/N$. Any account that predicts a larger persistent fraction from this one intervention fails on these readings. This statement concerns terminal work, with the shutters and funding held fixed. Intermediate return counts, motion, electric work, coherent phase and binding energy are different measurements.

The mounted seven-bin experiment constrains a Hermitian work difference on coherent superpositions. Counting how many independent deposit patterns occur in ordinary repair cannot supply that premise. The open comparison is work on matched local and phase-sensitive preparations around the *same* ordinary source, followed by a held transition. [Mounted work constraint](../README.md) · [Ordinary recurring source](../../../particle_identification/pair_capture_work/central_source/recurring/README.md)

Use `python3 -IBS read.py` to audit the saved books. Use `python -B acquire.py` with the reference law's native dependencies to reproduce them.
