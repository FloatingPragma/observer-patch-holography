# Who pays for the opening?

**With the write and its inverse active, the changing exchange reading pays the changing electric price during free exposure.** The prediction differs from an ideal irreversible opening. Recording even the binary answer “did it open?” can itself change the measured work. That cost is still outside the free comparison.

[Rule](README.md) · [Six-contact calculation](release.py) · [Readings](result.json) · [Electric response](line.py) · [Line calibration](line.json) · [Checks](test_release.py)

## Preparation and readings

Use the [same contacts and compensating arm](../pivot/WINDING.md) verified on release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The clockwise order is 4–7–6–9–11–8–4. The double starts at 4 and the compensating colours stay at 0, 3, 1 on the arm. Initially all six clockwise links read r, either 0 or −3. This circulation preserves every outward sum. Use blank collars and fresh launches. Activate either 4–7 alone or all six links. Leave the other links fixed. Their constant electric contributions cancel in differences.

At an agreed stop compare the occupancy reports. Two singles count as open. On separate copies compare their exchange sign by a booked swap with its electric update. With a gap use whole swaps to bring one stock next to the other, exchange, then undo the approach. First choose the shorter arc without reading either label. On a tie use the increasing interval of indices in the stated order. The other arc is a control. A double contributes zero to the sign score. On other copies measure the electric and exchange contributions described in the [rule](README.md#what-can-be-measured). The time labels are matched exposure counts, with no conversion into a global clock.

## One active contact

In the order d = double at 4, a = upper at 4 with lower at 7, b = lower at 4 with upper at 7, retain the attached fields and the original plus coin on a and b. Up to r²/108 times the identity,

    H = g |v⟩⟨v| + α |a⟩⟨a|,
    v = d − (a−b)/√2,    g = π/4,    α = (6r+9)/108.

At equal squared prices (r = −3/2 on a separately supplied fractional background), two intervals implement the original strict column exactly, up to the common phase. On integer backgrounds an exact outgoing singlet changes the mean by α/2. It has the same exchange expectation as the input. Consequently no duration can give that exact completed write when α is nonzero. At the two earlier circulations the ideal costs differ by 1/12, the [same obstruction](../pivot_static/OPENING.md) found from an independent sharp-price comparison.

The actual output keeps the necessary interference. These are unconditional readings at count two in phase units.

| r | Open | Odd | Change in D | Change in K | Change in H on copying open/closed |
|---:|---:|---:|---:|---:|---:|
| 0 | .999287 | .996833 | +.043801 | −.043801 | +.041873 |
| −3 | .999307 | .996890 | −.039388 | +.039388 | −.041287 |

Compute the last column by comparing K before and after an ideal unread copy of the two load sectors. This removes their cross term and leaves D unchanged. The signed difference is energy gained by the tested system. The work of the instrument would have to be independently measured with the opposite sign in a closed accounting. No adjustment of a deposit or fixed rest price enters. An absolute error below .02 in each reading of this difference separates the signs.

At count 18 the two open probabilities are .998157 and .991576, while the singlet probabilities have fallen to .870757 and .864781. Returning the same number of singles need not reproduce the same comparison. A forward-only off-diagonal term drops the reverse and fails norm conservation. An actual irreversible process could involve an additional environment.

## Six active contacts

| r | Stop | Open | Adjacent | Odd and adjacent | Odd on shorter arc | Odd on other arc |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 2 | .869003 | .416580 | .371131 | .692675 | .606449 |
| −3 | 2 | .870487 | .416811 | .366273 | .685805 | .576961 |
| 0 | 18 | .990286 | .491828 | .324498 | .560887 | .406963 |
| −3 | 18 | .983788 | .481375 | .235776 | .500231 | .490146 |

At r = 0 and stop two, .452423 of all launches have two separated singles. Testing them adds .321544 to the shorter-arc sign reading. Even that detector sees only .692675. The pair can leave its first contact. Holders 9 and 11 jointly receive the adjacent odd pair on .018370 of launches. This trial does not give the strict pair long-lived compactness.

The initial variable price is 2g + 6r²/108. Both contacts incident on the double can open. A reversal must use its original collar with the correct sign. A double can therefore return only to 4, possibly with different circulation. The calculation keeps these separate. It never substitutes an address alone for a material and electric history.

For the ring, keep all columns at distance at most 200 nonzero transitions from the input and retain their full diagonals. In the diagonal interaction picture the hopping norm is at most 4g = π. Separated singles have at most four vacancy moves. An adjacent pair has at most two and, on its original collar, off-diagonal strict weights 1/2 and 1/√2. The double has at most four weights 1/√2. Thus the absolute row sum suffices even at unbounded winding. The two Dyson expansions agree through order 200. With x = 22·18/7, the norm error through count 18 is at most

    2 x²⁰¹ / (201! (1−x/202)) < 3.28 × 10⁻²⁵.

A bounded detector of norm one has at most twice this error. The bounded sum K has norm at most 12g. Conservation of the same initial price bounds the error of D by that of K. This controls the cut only. The replay also checks a second cut at early stops and checks numerical work balance to 10⁻⁹. Printed probabilities are calculations, with no sampling uncertainty inferred.

## A second frequency test on the very same write

Measure the chance of a +3 change on 4→7. Only a contributes. The combination (d−√2 b)/√3 is orthogonal both to a and to v, so it is silent under this probe. The two other modes have gap

    Ω = √(4g²−2gα+α²).
    P(+3 at n) = (g²/Ω²) (1−cos(nΩ)).

The first two readings determine cos Ω = P₂/(2P₁)−1 and the multiplier P₁/(1−cos Ω). Predict the later readings without another fitted constant. The reported gap uses the branch 0 < Ω < π justified by this Hamiltonian. Integer stops alone can have aliases.

| r | First | Second | Predicted and calculated at 3 | At 6 | At 18 |
|---:|---:|---:|---:|---:|---:|
| 0 | .252707 | .525607 | .294707 | .518916 | .461227 |
| −3 | .247017 | .472658 | .206116 | .465606 | .405254 |

For a direct control, supply the lowest mode in this three-column sector and a π/2 turn on a alone. For r = 0 this mode is silent and the changed reading never occurs. At r = −3 the lowest mode responds. The first and second probabilities are .924512 and .356814. The smallest energy gap there is .063307, yet the charge comparison reads the gap 1.614077. The former transition leads to the silent mode and has zero matrix element. Either background still has only one charge line. A fixed transition explains these data, leaving the stronger claim of scale-dependent coupling unresolved. Also a blank all-vacancy input stays blank under every contact. The new interaction alone gives no source of additional charged pairs there.

[Reproduction commands](README.md#reproduce)
