# Do six unmarked exits distinguish a cell setting?

**1, 2a and 2b.** Level-indexed repair v0.1. The final law remains open. Use the [new contact layout and frozen test panel](fan.py). The predictions come from counting the service of a six-worker ring and applying the [pair calculation](README.md) to its exits. The choice of routes and preparations used these calculations. This is a test of their physical implementation and of the ability of two sets of receivers to read them.

Give the six source workers one resident each. Use the same cyclic order as in the two-payment experiment. Worker 0 is now in lane 1. Grant one extra to every source worker. As a second kind of trial choose one worker $i$, give it four extras and omit the extra at both its neighbours. Give the other three one each. Occupy each guide with one resident except for its six blank final catchers and six blank side pockets. Clear all masks. Give every other working register a single resident. Once released there are no grants, holds or withdrawals.

Use all 320 openings whose last paid directions lead out of the ring from every worker. Predict that each worker makes a full turn, two at the worker chosen for four extras. The opening should be restored and the cost should be 304 payments on the ordinary release and 308 on the second kind. The spare exterior payment should land in one blank pocket.

## Readings

Pair exits 0 and 1, 2 and 3, 4 and 5. Each detector reports one if it receives twice before issuing, zero otherwise. Divide detectors by odd and even positions down each arm. Predict identical strings on the two panels. A gap of zero gives one. The second detector repeats the comparison. Between successive pairs of detectors subtract two service halves from the gap and take the absolute value. For the first comparison use the absolute difference of the two first exit indices in service halves, even worker less odd, adding three on the first arm and subtracting one on the other two. Indices enter this prediction only.

On the ordinary release, in the order of FIVE and EIGHT in the layout, expect

~~~text
001101 000000 000100 001001 101001
001010 010011 000001 001000 010000 000011 001100 010100
~~~

Across all 320 openings expect only 21 strings. No string here should identify a unique unrestricted opening. Six cyclic shifts of the same preparation should still give only 299 signatures.

## Identifying the opening

Compare matched copies. Each setting specifies a left cyclic shift of the six opening digits and an optional worker with four extras, numbered after the shift. Across all 42 choices expect the largest numbers of distinguished openings with one, two, three and four fixed settings to be 24, 202, 300 and 317. The five choices (0, none), (1, none), (2, 5), (3, 4), (5, 4) should distinguish all 320 at both panels. This bound concerns fixed lists and the binary detectors only.

At Level 3 run all seven grant patterns on every opening. The complete catalogue includes every cyclic shift. At Levels 4, 5 and 202 mount three disjoint copies. Use the first three choices together and the final two together with (4, none) as a spare control. Separately test all 320 ordered triples from FIVE, EIGHT, EIGHT on three ordinary simultaneous releases. The two panels should each recover the triple within this menu. No drive or coupling is performed during these tests.

Run both incoming priorities and repeat Level 202 with one and two collars. Reject any book outside the apparatus. Use the worker 1 addresses and turns fixed in the layout.
