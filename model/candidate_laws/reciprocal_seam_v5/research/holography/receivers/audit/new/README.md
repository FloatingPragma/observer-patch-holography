# Why four extra rings fail

**2b · First versions and ingress slots.** For v5 Level 202, target 1986912345 is the sole width-five requirement in each of the first four panels of [the collar test](../../collar.json). The [local check](witness.py) verifies necessity and exhibits four realizing routes. It uses the authenticated [joined stage](../README.md) with the same panel and membership labels. This is a retrospective check of the shortest-route claim. Its use of the measured first versions to certify the routes differs from the forecast in [collar.cpp](../../collar.cpp), which reads the withheld versions only in the final comparison.

Call a home's height its minimum number of attended contacts to any member of the shared set U. At each queried home compute membership within five rings by a local search. From the target, follow all allowed contacts backwards, stopping on first hitting a different member of U. Check the reverse contact and opposite signed current on every traversed edge. Every simple route to the target from a different root must have such a last segment.

* At width four only 11 exterior homes are reachable before meeting U again. The sole possible preceding member is 1986913062, one step away. Its measured versions at C, A₀, A₁ and A₂ are 10011, 10010, 10012 and 10012. Even the unrestricted shortest prefix followed by this last step would arrive at least **two counts late** at each receiver.
* At width five 56 exterior homes are reachable, with eight possible preceding members of U. The [certificate](witness.json) checks an internal prefix from each receiver to 1986912496. The four prefixes have lengths 10000, 9999, 10001 and 10001 and first slots 0, 0, 1 and 0. From that common member take slots **2,2,2,2,1,0,0,1,1,2**. The heights are 0,1,2,3,4,5,4,3,2,1,0. All four lengths and ingress slots agree with the target records.

This establishes an exact lower bound for the induced, width-limited shortest-route calculation. The full upper bound across the panel uses the separate global replay. The extra rings require their own matched contact records, including all links through the exterior. Identifying the internal graph alone does not provide them.

With the stage defined as in the [audit](../README.md), replay from RER using

~~~sh
a=model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/audit/new
python -B "$a/witness.py" "$stage" | diff - "$a/witness.json"
~~~
