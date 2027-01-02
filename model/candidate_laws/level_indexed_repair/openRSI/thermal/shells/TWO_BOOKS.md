# Two early books suffice, one cannot

**2a and 2b · OW-26 and OW-27.** Observers L = 4224 and R = 4228 can jointly predict both dates and both sets of payers in the [two-return experiment](TWIN_RETURN.md). Each can select its own records before either marker reaches K = 4025. No station can always forecast those four readings from its own signed postings by the same deadline.

[Replay](two_books.py) · [Signed books](twin_return.json.bz2)

## What information is available?

Use the unmuted 474962 preparation and local counts from launch. The choice of loaded seats is hidden. Each reader has its own successive entries, including contact identities, signs and packet labels. It may also know whether it received a job at its own seat. It must choose when to stop from that information alone. There is no announced end of the available prefix and no reading of how long the book has stayed silent.

Require each chosen entry to be in the causal past of K's **last posting before its first marked receipt**, including that last posting. This deadline tests a decision after the fact. Neither reader gets the length of the available prefix as input. The joint result is a function of the two selected records. The experiment does not establish delivery of that forecast to K before the pulse.

## Two independent stopping decisions

* R stops on the first issue after its seventh intake. Record whether 4437 paid in the sixth intake, and whether 4027 and 4437 paid in the seventh. Each intake contains one payment from K.
* L stops at posting 20. Record whether 4433 paid at posting 19 or 20.

R's sixth intake detects B = 4646. The payment from 4027 detects A = 4230. When B is empty, R's seventh intake detects C = 4650 by the payment from 4437. When B is occupied, L's answer gives C. Neither stopping decision depends on the other book. Apply the [return table](TWIN_RETURN.md#which-return-will-4025-record) to the three answers.

Both selected entries are already ancestors of K's **first issue** in the first turn with a marked return. Neither prefix contains a return label. The replay checks 80 trials per priority, including the 60-unit control. The [influence bound](TWIN_RETURN.md) extends the 48-unit result from the 64 nearby choices to all subsets of the 59 jobs. No later disturbance from the other seats can reach these entries in the causal past of the turn.

## Why one reader fails

For a candidate station take all local entries through the deadline in each of two trials. If one such word is a prefix of the other and the station's own loading agrees, a local rule must give the same answer. It has to stop within the shorter word on that trial and sees exactly the same history up to that decision on the other.

Five preparations suffice at each priority, with 48 at launch and all unlisted seats empty.

1. On blank versus C, only R and 4650 escape the prefix test. K expects 9 R versus 10 LR for the first mark.
2. On blank versus A, 4650 fails the test. The first answer changes from 9 R to 10 L.
3. On B versus BC, R fails the test. The first answer changes from 11 LR to 11 L.

Thus every fixed single reader fails on some pair. Two suffice on the same histories. This bound concerns prediction from the stated local entries. An extra message, a disclosed preparation or a separate duration measurement could supply other information. Run `python3 -IBS two_books.py` here.
