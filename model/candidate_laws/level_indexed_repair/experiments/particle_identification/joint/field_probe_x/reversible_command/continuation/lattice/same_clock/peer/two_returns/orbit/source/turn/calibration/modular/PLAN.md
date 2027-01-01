# A prediction from H before reading P

**2b · Level-indexed repair v0.1.** The [earlier trials](../README.md) contain $h=0,1,8,9$ extra payments from P to H after P’s 48th ordinary turn. Reanalysis suggested keeping H’s full credit count, including payments from its two other neighbours. The following predictions use the two earlier E30 controls. Test them on the new sweep below.

On both [bounded Level 202 placements](../../../../../PLAN.md) repeat the [mounted service](../../blind/acquire.py) with A30. Start P, H and D at 321, each branch station at one and the rest empty. At P counts 22, 23 and 37 add three to X, one to F and one to F respectively. At count 48 let P make $3h$ extra consecutive payments for every $h=0,\ldots,10$. Give no other grants. Require the same books in either frontier order.

H labels the payments it receives from P by $q$. Write $c(q)$ for the number of **all** credits through that receipt. Read only $c(60)-c(41)$ to predict the number of ordinary receipts from H at P between exchanges 41 and 81 on H’s P counter. Hide the site, issue list and all other records. In order of increasing $h$ expect

$$41,\ 40,\ 39,\ 38,\ 36,\ 35,\ 34,\ 33,\ 31\text{ or }32,\ 30,\ 30.$$

The two values at eight are in placement order. Expect the answer $40-h$. Require unique recovery through nine, a collision at nine and ten, and separation of those two by the sector at 61 relative to 41. On the first ten also test a reader with no lap count using the sectors relative to 41 at 58, 59, 62, 64. These positions were chosen on E30. Test all 22 books against independent settlement. The separate analysis of [repeated paid turns](../../README.md) uses only existing records and has no prospective status.
