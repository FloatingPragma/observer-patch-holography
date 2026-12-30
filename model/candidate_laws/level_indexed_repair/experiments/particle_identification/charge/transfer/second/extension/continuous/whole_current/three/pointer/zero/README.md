# A matched zero for the two components

**One seven-payment reference works on both dials. Relative to that reference the two preparations read +2 and −1, their pair reads +1, and the two triples read +3 and 0.** On the live Level 202 apparatus the same comparison predicts which *outside payments* will make the entire later detector response agree. Replacing two of those payments with two others breaks agreement even when the earlier signed counter and both inlet readings agree.

These are readings relative to a specified preparation. The experiment gives a calibration test for OW-01 and OW-12. It does not identify a particle or assign an electric charge to every grant.

## 2a · Choosing a common reference

Use the same five workers C, W, M, J, K as in the [two apertures](../README.md). Write a letter for one direct payment to that worker. Take the earlier seven-payment programs $U=u_0$ and $D=d_0$ unchanged. Among all 330 multisets of seven inputs, exactly one has zero shift on the 144-position meter after correcting for returns. Call it $B$. This selection uses the price in accepted tickets and the long meter's zero. The short meter was already known when this follow-up was designed.

| Program | C | W | M | J | K | Reading mod 55 | Reading mod 144 | Difference from B |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B | 2 | 1 | 1 | 1 | 2 | 34 | 0 | 0 |
| U | 1 | 2 | 1 | 1 | 2 | 36 | 2 | +2 |
| D | 1 | 1 | 0 | 4 | 1 | 33 | 143 | −1 |

At the measured inlet prices, $B$ costs 144. Compare one pair with two copies of $B$, and each triple with three copies. Two dials give ordinary differences $289-288=1$, $435-432=3$ and $432-432=0$. This accounts for the three wraps that a comparison with an empty detector missed. The whole reference is W = 3 in this calibration. A change of seconds per tick has no role in the subtraction.

## 1 and 2b · Which other payments must accompany the reading?

The two outside payees of C are L = 32674326 and R = 33360904. The outside payee of J is T = 32674325. Adjacent letters denote simultaneous grants. For every complete turn a worker with one resident spends three, restores its ready door and pays each neighbour once. Thus $3C$ pays W, L, R and $3J$ pays M, K, T. The recipes give $U+C=B+W$ as identical inputs, and $D+C=B+3J-M-K$. Use these two full turns to predict all remaining comparisons without fitting a price.

| Left preparation | Right preparation | Extra complete turns on the left minus right |
|---|---|---|
| U + C | B + W | identical inputs |
| D + C | B + T | one at J |
| UD + L + R | 2B + C + T | one at J, one fewer at C |
| UUD + L + R | 3B + W + T | one at J, one fewer at C |
| UDD + L + R | 3B + T + T | two at J, one fewer at C |

For example, first spend two complete turns at J on the last left arm and one turn at C on its right arm. Each payment is legal from the initial grants. The resulting working holdings and ready doors coincide. A legal reordering up to clearance preserves total issue counts per worker. Indeed, the first worker to exceed the counts of a completed order would already have made its entire quota and received at most the credits in that order. It could have at most one resident left to spend. Applying the comparison both ways proves equality. That argument alone makes no claim about earlier entries or the lane at restart.

The [independent reader](read.py) checks the actual order on all four openings. It finds precisely the issue differences above, no collector losses in the pairs and the same restart lane on both sides. The earlier compact words differ except for the identical input pair. Each matched pair then gives identical fresh books for two grants at each of 88 survey workers, and separately for a one-grant probe at 32676889. The [service argument](../../README.md) extends agreement to every common inquiry using fresh compact words. Each observer reads its own entries after the agreed preparation. There is no elapsed-time comparison.

**Side controls.** In the last right arm omit one T, replace one T with L, or replace both with L and R. All three change the fresh survey. The one-grant probe at 32676889 detects only the last change. On that change the earlier sixteen-counter sum stays zero because L and R have opposite signs and T has none. Both inlet readings also stay fixed. The full detector distinguishes the residual. The same counter gives zero on U, D and B individually.

## Which premise remains?

Suppose a second measurement is additive on the compared preparations and gives equal readings after each matched balance, with no uncounted contribution from the earlier payments. Write $u=Q(U)-Q(B)$ and $d=Q(D)-Q(B)$. Subtracting the two measured triple balances gives

$$u-d=Q(W)-Q(T),\qquad u+2d=2Q(T)-Q(L)-Q(R).$$

Consequently a probe with $2Q(T)=Q(L)+Q(R)$ and $Q(W)-Q(T)=e$ must give $u=2e/3$ and $d=-e/3$. These two checks use the same side payments as the controls. On the inlet meter both hold by its aperture. On the earlier signed counter the first holds and the second contrast vanishes. An independent electric comparison must distinguish W from T in the electron's unit and verify the side balance on the identified product. The generic survey already distinguishes the two side preparations. Treating them as identical on every channel would fail. Neither component was liberated from a confined object.

## Replay

[Plan](PLAN.md) · [Frozen programs](program.py) · [Books](books.json.gz). Run `python3 -IBS read.py` for the 104 comparisons and `python -IB acquire.py` in the project environment to recreate the two widths. Acquisition uses the last hundred guide sites. The shared eight programs per opening reproduce the corresponding full-guide preparation and probe words after launch. The reader starts from the complete archived launch and rejects any later contact with the omitted source or distant guide. It checks both the survey of the signed panel plus the five workers and the separate local probe.

[Turning the source](dipole/README.md) changes the first preparation from +2 to −1 in each other orientation. The signed first moment of ordinary work also reproduces the original fractional pair.

[An independent inquiry at X](optical/README.md) distinguishes the three seven-input recipes on a receiver’s 29th new credit. The same receiver then merges W with T.
