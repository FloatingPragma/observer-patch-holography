# Can a clock tick at the rate inferred from two field readings?

**2a · Before generating any ordered tapes.** Follow the same Level 202
v5 World [relay](../../research/holography/common/settled/survival/README.md)
on fork 204, shot 0. Use its existing three counts (positive, negative,
blank) as a reset distribution. This tests what a new ordered comparison
can do with that information under independent sampling. The aggregate
counts do not establish temporal independence.

For each fresh attempt A and C choose between two settings by a fair
sharp comparison. Each offer draws a count from that setting with
replacement and takes a fresh pair of fair sharp readings. Accumulate
their difference from zero. End at admission or first return to zero.
Give admission precedence at a tie. Keep failures and redraw the side.
On admission orient the polar sign outwards on the higher setting and
inwards on the lower one. Tick only on reaching a new high of the
cumulative oriented sum. Also run the reversed orientation.

- Use settings 12,14 as a check and 14,18 for the wider exterior
  prediction. Keep both signs of the load and transfer. Never tune
  after seeing the ordered tapes. The endpoint counts are known.
- Use $2^{22}$ attempts per arm with seed 202612171416. Predict the
  forward and reverse high per admission from the two count triples.
  Test the frequencies of first-tick waits of 1, 3 and 5 admissions
  on the first $2^{14}$ ticks. Keep incomplete intervals explicit.
  Use a two-sided error budget of $10^{-8}$ per comparison.
- Thin both settings independently by one half on the positive load,
  wider pair. Predict unchanged ticks per admission, a factor
  $1/\sqrt{2}$ per attempt and $1/2$ per offer. Count all raw offers.
- **2b · Conditional inference.** Compare the three normalizations
  with the weak static exterior prediction, including the change of
  measured radius. Use both stops 20 and 21 and the transfer control.
  Distinguish a clock constructed from the spatial signs from a separate
  time standard that could test a metric.
