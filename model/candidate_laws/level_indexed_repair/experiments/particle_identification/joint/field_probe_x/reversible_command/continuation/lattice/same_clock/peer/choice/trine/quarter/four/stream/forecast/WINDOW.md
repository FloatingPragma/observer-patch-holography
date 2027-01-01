# How long can the same source look fresh?

**2a and 2b · The same paid detector can reproduce six consecutive product readings or three consecutive four-sign records exactly.** This holds for a specified set of questions and earlier reports. A different first question already exposes a dependence at the next mark. The apparatus and timing of repair are unchanged. The laboratory changes how it reads the source.

[Plan](WINDOW_PLAN.md) · [Replay](window.py) · [Earlier decoder and failure](README.md) · [Detector](../../README.md)

## What the readers can retain

Take every start from receipt 513 through 524,800 from 7 at observer 0. Use six actual successors from the [source books](../books.json.gz). Each of the four runs covers one period of 524,288 starts. At each mark, prepare a separate detector copy as before. Use the same one of the ten signed sharp preparations throughout. Count starts uniformly. The readers have no source position, private orders or earlier history outside the window.

Allow all 21 choices on A, B, C and D with **even numbers of V and of V′ separately**. These include all five product questions and their uniform gate turns. The readers choose each setting before the trial, possibly using permitted earlier reports.

* If the only retained report per trial is the product, every sequence of up to six trials has exactly the probabilities of fresh preparations.
* If the readers share all four first signs, the same holds through three trials. This is the relevant bound when they can consult their own full outlet records.

For example, ask M by choosing UUVV on positive L. Its product is positive with probability $5/8$, and the particular string ++++ has probability $5/64$. Turning both V gates makes the M product positive with certainty while preserving every U sign. This [second measurement](../../README.md#one-question-holds-still-and-another-moves) keeps the same conditional probabilities after any permitted history within the bounds.

| Consecutive successes on straight M | Count in each source book | Fresh probability times 524,288 |
|---|---:|---:|
| Positive product, six times | 31,250 | 31,250 |
| Positive product, seven times | 21,287 | 78,125/4 |
| All four positive, three times | 250 | 250 |
| All four positive, four times | 16 | 625/32 |

**Both limits are sharp.** A deterministic reader at one uniformly counted start per residue must give an integer count. No such reader can meet the next exact target in either column of questions. The argument concerns these exact distributions, not statistical fluctuations of finite random samples.

## Construction and proof

Use the measured [residue](../read.py) $s$ with odd increment $h=10448955$ modulo $2^{19}$. The laboratory supplies a binary de Bruijn cycle, a circular list containing every 19-bit word once. The checker constructs and verifies it. Read from position $3h^{-1}s$ modulo the period. Each new receipt advances three places. This uses a count and an offset, without a time conversion.

At each position use offsets 0–2 as coin, side and spare, 3–5 as $p,q$ and the unused pole bit, and 9–11 as $r$ and the two orientations. Pass these to the [existing writer recipe](../detector.py). All 512 words occur 1,024 times per book, preserving every one-trial weight. The reader checks the overlap at every actual successor, including those beyond the last start.

For every allowed question the product cancels both masks $p,q$ and every orientation bit. Only the three split bits from offsets 0–2 matter. Six successive triples occupy offsets 0–17. Every such block occurs twice.

For three successive full strings, the three split tickets occupy 0–8 and the three orientation triples occupy 9–17. Condition on all nine ticket bits. At each step the masks use only these tickets or, on the third step, the first orientation triple. The current orientation remains independent and uniform. At fixed ticket and masks it gives every four-sign string with the required parity exactly once. The [checker](window.py) verifies this against the measured responses for every mask, preparation and setting. Thus each conditional string has the fresh law. The argument also gives the joint probabilities along each branch of an adaptive question sequence.

## A two-trial control

Keep positive L but allow **VUUU**. Its product bit equals $p$, since the U parity cancels the first split bit. This $p$ is precisely the next coin. If the product is positive, the coin is zero and the next Z cannot be positive. The four books each give **zero** such pairs against 65,536 for fresh trials. No private writer access is needed.

The [previous reader](README.md) fails even within the five standard questions. This one passes them for bounded histories at the cost of a new failure on a wider question set. The same source and detector allow both. A physical calibration still needs to explain which operations observers can implement and why their accessible histories have the required probabilities.

Run `python3 -IBS window.py` here.
