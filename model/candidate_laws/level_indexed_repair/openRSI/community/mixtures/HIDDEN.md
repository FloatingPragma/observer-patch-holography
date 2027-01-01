# What can W learn without a report from U?

**2a and 2b · [Openings](README.md) · [Signed books](observations.json.gz) · [Reader](hidden.py) · [Native trials](observe.py)**

Count receipts among U’s first twelve ordinary entries after priming. There are **three** when the extra contact E touches U and **two** when it touches D. W can predict this count on the very same trial with both source grants hidden. W admits one purchase on hearing its first incoming payment, then reads its own book until the two predictions differ. The decision always uses a recorded entry. W needs no signal of clearance or external measure of elapsed time.

The control is exact. With the purchase withheld, B and W together can have identical complete ordinary books in the two openings, including their priming. That ambiguity can persist for arbitrarily large batches.

[A wider choice of funding](SEVEN.md#why-change-the-experiment) breaks this result. A separate purchase of 27 after clearance removes the need to know the family of splits.

## The experiment

Use two of the bounded Level 202 [primed placements](../../../experiments/tidal_shape/reply_area/extension/README.md). W knows its placement, its local ports, the inlet priority and where the experiment begins. The laboratory supplies the preparation and the rule for payment. Both inlet priorities work.

| U, B, W, D | E at U | E at D | Units W admits after its first receipt |
|---|---:|---:|---:|
| 3, 0, 5, 12 | 10 | 27 | 20 |
| 138, 107, 76, 51 | 103 | 30 | 10 |

For any positive integer $m$, give U and D together $(13m,15m)$ if E is at U or $(15m,13m)$ if E is at D. W knows the family, with neither $m$ nor the choice disclosed. Its first new entry is a single receipt. Admit the specified amount at that local cut, before W next pays. Keep all other services unchanged. The control admits zero.

For $m=1$, reader 5 decides on its 37th new ordinary entry. Reader 76 decides on entry 33 or 34. These indices count both issues and receipts. W’s count at admission is one in every case.

**Check the disturbance.** Without the purchase, U’s twelfth entry is a receipt exactly when E touches U. At U = 3 the purchase moves a receipt earlier and the twelfth entry is now an issue in both openings. The count across the twelve remains three versus two. At U = 138 even the first eleven binary entries agree between the openings on each arm. Twelve entries are necessary for a uniform test on U’s issue and receipt sequence with all port labels erased.

## Why these splits occur

Suppose the passive grants restore every hand in each opening, and the two B and W counts agree between openings. Let $b,w$ be their numbers of complete turns, one third of their respective receipt counts. Balance gives $t_U=3b-w$ and $t_D=3w-b$ in both. At E, one payment per turn of its neighbour funds the three payments per turn at E, giving $3t_E=t_{\rm neighbour}$. Thus $b,w$ are positive multiples of three for nonempty purchases. The total funding is $5(b+w)-t_E$. If it too agrees, $t_U=t_D$ and $b=w=3m$. The five turn counts in order U,B,W,D,E must be $(6,3,3,6,2)m$. Subtracting incoming payments at U and D gives the two splits in the experiment. The smallest common total is 28. The [minimum of 72](README.md#which-doses-return-every-hand) applies with the ordered split fixed as well.

## A finite check for every multiplier

The reader recomputes every outgoing door and incoming payment in order. It carries the next service lane forward from priming. A service half is used only for this implementation check. The observer reads ordinary book entries.

For each opening and priority, check $m=1,2$ directly. For $m=3,4$ compare the following cuts, separately on the passive and paid arms.

* After 32 halves at three and 44 halves at four, the hands, five excess balances, next lane, clearance counter and admission flag agree. The collector never pays back. U has already written twelve entries by the earlier cut.
* U and D issue the maximum three units on each of their service visits through the respective cuts. Increasing either initial budget leaves the services through that cut unchanged, carrying the additional units at the sources. W still admits on the same first receipt.
* Consequently the cut at 44 for any $m+1$ with $m\ge3$ coincides with that at 32 for $m$. The next twelve halves after 32 contribute a fixed block of 18 ordinary entries at each of B and W before this reduction. On the passive arm those blocks contain nine issues and nine receipts each.

Thus from $m=3$ onward each book at B and W is $P Q^{m-3} T$, with $P$ through 32 halves and $T$ the remaining word at three. On the passive arm all three pieces agree between openings at both readers. The same holds for the two smaller cases. In particular each counts $9m$ receipts on every passive purchase. The argument uses the finite service rule with capacity for the proposed batch. It makes no claim that one fixed machine has unlimited memory.

## How W decides and what it costs

On the paid arm compare W’s words. For each placement and priority the two openings have the same $P$ and $Q$. The two tails are shorter than 18. They differ before either ends, and each differs from $Q$ before the tail ends. This separates equal multipliers at the tails and unequal ones at the earlier tail against the other’s next block. At $m=1,2$ every word differs from the opposite small cases and from $P$ before either compared string ends. The [reader](hidden.py) checks these finite comparisons. It keeps an opening possible while the observed prefix extends to any of its words. Exactly one survives on some actual mark.

The stated prices are minimal for a single fixed nonnegative integer grant on W’s first receipt, deciding on a W entry with unknown multiplier. For each cheaper grant there is a complete word that is a prefix of an opposite word, possibly equal. No decision based on the shorter history can work in both. Here are witnesses in the two priority orders.

| W | Cheaper grant | Multiplier with E at D | Multiplier with E at U |
|---|---:|---:|---:|
| 5 | 0 through 12 | 1 | 1 |
| 5 | 13 | 2 | 3 |
| 5 | 14 through 19 | 2 | 2 |
| 76 | 0 through 9 | 1 | 1 |

A different trigger, an external deadline or information from another observer changes this question.

## Which other measurement follows?

With three receipts at U predict $64A_W^2=1/6$. With two predict $7/48$. In both cases the reader volume satisfies $S=17/144$. These predictions use the [four separate work purchases](../../../experiments/tidal_shape/reply_area/extension/README.md#what-the-buyers-measured) on copies of the same primed opening. The reader computes their matrix from the recorded payments and checks the section and volume. The survey is withheld from W’s decision. The section refers to the work calibration with the absorbing boundary. Neither its interpretation as physical area nor a gravitational response follows here. The binary choice ties funding to attachment. The result distinguishes that pair of preparations and does not identify an arbitrary exterior under unrestricted funding.

Run `python3 -IBS hidden.py`. With NumPy and a C compiler, `python3 -IB observe.py` repeats all 416 native trials in both traversal orders. The archive includes every price through the specified purchase for $m=1,2,3$, plus the passive and paid arms for 4 and 7. The value 7 checks the repeated blocks beyond the two sizes used for the induction.
