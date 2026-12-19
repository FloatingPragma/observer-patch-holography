# Could P and R be the same point with different offsets?

In the [fourth test](CORNER_PLAN.md), only seam P changes its transfer
on write 2. R first changes its closing reading on 3. A zero optical
distance could give the label difference +1 if the offsets differ.

Test the reverse. Swap at R = 159 between 944 and 900 on write 3,
the first odd comparison there since the first write. The original
word at 944 is 68 in its last slot. Run to consent with legal replay.
Check whether the transfer at R changes, and whether the closing at
P has already changed on 2. Check other launch seams. For coincident
points in the same stationary reading, a delay of +1 from P to R
would require a delay of −1 from R to P. Additional initial sources
can only make that minimum earlier.
