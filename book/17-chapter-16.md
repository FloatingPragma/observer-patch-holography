# 16. Why Does Time Run, and Only One Way?

A latex bead a little over six thousandths of a millimeter across sat in a dish of water in a laboratory in Canberra, held in place by a focused laser. A trap of that kind pulls the bead toward the brightest point with a force that grows the further out it strays, which is how a spring behaves. The dish was then dragged sideways past the trap at 1.25 micrometers per second while a quadrant photodiode read the bead's position a thousand times a second, for as long as ten seconds at a stretch.

Dragging a bead through water takes work. The work finishes up in the water as heat. Scored across a few seconds and longer, every one of the five hundred and forty recorded runs did what the second law of thermodynamics requires: the bead lagged behind the trap and the water took up the difference. Score the same recordings over a hundredth of a second instead, and the stretches that run backwards come out about as numerous as the stretches that run forwards. The water hands energy to the bead rather than taking it. The entropy of the arrangement goes down. Widen the window to two seconds and the backwards stretches thin out; widen it past a few seconds and they stop occurring.

G. M. Wang, E. M. Sevick, E. Mittag, D. J. Searles and D. J. Evans published that in *Physical Review Letters* on 29 July 2002, under the title "Experimental Demonstration of Violations of the Second Law of Thermodynamics for Small Systems and Short Time Scales".

A rule that fails on short recordings and holds on long ones is a statement about an average. So some quantity is being averaged, the average comes out with a sign, and something has to say where the sign comes from. That is one of the three questions hiding inside the word time, and the other two are older.

## Three jobs, one word

Ask anybody what time is and you get a description with four separate claims folded into it: events fall in a single line, the line runs forward and cannot be run backward, the line is the same for everybody, and it goes at one rate. Chapter seven took away the third one. Two clocks in different places have no shared present in which to disagree.

The other three claims are three different objects with one word stretched over them.

The first is **order**: which of two things happened before which. Order is a relation between events. It has no units, no rate and no duration in it. Chapter seven's recipe carried the whole of it, four steps wired in a line and a fifth that floats.

The second is **direction**: why the relation runs one way round and never the other. That is a property of an operation rather than of a relation, and the one the bead in Canberra was testing.

The third is **flow**: a parameterized evolution, the thing a clock reading is laid against. An order alone supplies no durations. Chapter twenty-one builds the flow out of an algebra and a state, and finds a clock in it.

Whatever clock turns up belongs to somebody. In this world a clock is a named observer's own count of its records, or a flow calibrated against that count. On the simulated sphere of chapter ten, observer 0's first record is time zero for observer 0 and for nobody else, and every other observer counts from a first record of its own. No clock belongs to the world as a whole, and comparing two observers' counts takes records they can both read.

## What gets ordered

Chapter seven taught partial orders on a kitchen counter, before this world contained anything to order, and chapter nine supplied the missing ingredient. The events are commits: committed repairs, whose reads and writes are recorded, together with the records, readbacks and feedback that observers write down.

Take the twelve observers of chapter six, wired as an icosahedron, thirty seams between them, every observer with five neighbors. A repair reads the two readings at the ends of one seam, writes the two readings at the ends of that same seam, and touches nothing else in the world.

That is enough to settle every question about order that has an answer. Two repairs on seams that share an observer both read and write that observer's register. The later one worked from the register after the earlier one had written it, and its certified read carries the version it used, so there is a fact about which came first. Following another repair in an executor's list creates no such fact. Two repairs on seams with no observer in common have no direct fact of that kind. There is no register anywhere holding it, neither observer at either seam was in a position to write it down, and no clock or queue position could supply it afterwards, because supplying it would mean constructing the shared present chapter seven found nothing to build out of.

Two pairs, concretely. A repair on the seam between the first observer and the second, then a repair on the seam between the second and the third: the later move worked from a number the earlier move wrote, so any observer holding both records can see the dependency. The writer's mark on that number and the read certificate on the later move establish it, and the order between them belongs to the arrangement rather than to a convention. Against that, a repair on the seam between the first and the second and a repair on the seam between the fourth and the fifth touch four different observers, four different readings and no common register. Ask which of those two came first and neither record has anything to say about the other.

Count the pairs. Thirty seams make four hundred and thirty-five pairs of seams. A given seam has two ends, and at each end four other seams arrive, so eight seams share an observer with it and twenty-one do not. That gives one hundred and twenty pairs of seams whose repairs share a register and three hundred and fifteen that share nothing. Those counts belong to the wiring. The order in any one run comes from the versions its commits actually read, and a chain of repairs through other seams can order two repairs that share nothing.

That is a great deal less order than a line would carry. A line puts everything in single file and answers all four hundred and thirty-five pairwise questions before a single repair has run. The observers instead produce a web after the fact. Every strand is a certified dependency of a read on a write, and commits with no chain between them stay unordered. The wiring says where dependencies are possible. The records say which ones occurred.

The everyday picture flattens that web into a timeline. The difference shows up in what you are allowed to ask. "Which of these two happened first" has an answer for some pairs and none for others. Which pairs those are is fixed by the records themselves rather than by any observer's ignorance.

## Seven pairs go in, one comes out

Chapter nine derived the repair move from three requirements and got the midpoint. Two readings at a seam. Both of them go to the average.

Watch what that does to counts. A seam whose two ends hold 6 and 0 finishes with both ends holding 3. So does a seam holding 5 and 1. So does 4 and 2, and 2 and 4, and 1 and 5, and 0 and 6, and 3 and 3, which needs no change. Seven arrangements of two whole numbers go into that move and one arrangement comes out, and every one of the seven is consistent with what the seam says afterwards.

Run it backwards. You have two readings of 3. The question is what they were. The readings do not say. The observers do not say, because their state consists of what they hold, and what they hold is 3 and 3. The seam does not say, because a seam records the comparison and the comparison is satisfied. The information distinguishing those seven cases was in the arrangement and the arrangement was overwritten, so it is somewhere else or nowhere.

That is what a repair **commit** does: it leaves the total alone, satisfies the seam, and discards which disagreement it resolved. The acceptance test of chapter nine refuses any move that makes the fit worse anywhere, which rules out the move that would put 6 and 0 back. Even without that rule, nothing at the seam records which of the seven to restore.

Those two facts fail differently. The acceptance test is a rule about which moves are available, and a rule can in principle be relaxed. The overwriting is arithmetic. Seven into one is a fact about averaging whole numbers, and no amount of relaxing anything recovers the input from the output.

A write can be made undoable, and the method is old: keep a copy. Chapter nine's repairs keep one as they go, the number of units that crossed the seam, and that number together with the result returns the input, so the seven cases stop being interchangeable. Copying onto a blank register erases nothing. The cost comes when memory runs out and a register has to be cleared for reuse, and clearing it is another write that discards what it held. Every route out of the collapse arrives at another commit, and chapter twenty-three prices it.

The quantum version of the same move loses in a second way. Put an empty seam and a seam holding one waiting unit into superposition and repair once, and the coherence between them comes back smaller than it went in, by an amount the record law fixes. No later repair restores it. Written as an operator, what one repair takes away, summed over all thirty seams, is positive, and it drains coherence the way friction drains motion. Repair generates a dissipative process, and no reversible rotation of the carrier's own states produces it.

Order is a relation between two records, checkable by whoever holds both and carrying no units. Direction is a property of a single move, showing up as an arithmetic loss inside that move. Drawing one axis and putting an arrow along it welds the two into a single object. The weld is why people go looking for the arrow in the first instant of the universe.

The standard account of the arrow puts it somewhere else entirely. Boltzmann's argument is that high-entropy arrangements vastly outnumber low-entropy ones, so a system wanders into them and stays, which explains why the film runs one way provided the film started in an arrangement of the rare kind. David Albert named that proviso the past hypothesis in *Time and Chance* in 2000, because the account depends on it: the reason your coffee cools becomes a claim about the state of the universe some fourteen billion years ago. The seven-into-one collapse asks for nothing of the kind. It is a property of the move. It holds on the first repair of a fresh arrangement exactly as it holds on the ten billionth, and a universe assembled in any condition whatever runs its repairs in the same direction, because the direction is in the operation.

## Counting what got lost

The seven arrangements that collapse into one are a quantity of missing information. Ask how many yes-or-no questions it takes to pin down one item out of a list. Two items, one question. Four items, two questions, since the first splits the four into halves and the second splits a half. Eight items, three. Sixteen, four. Each doubling of the list costs one more question, which is the defining habit of the **logarithm**: it converts multiplying into adding. Counting questions this way makes the logarithm base two. The unit of the answer is the **bit**.

The list is rarely flat. If one item out of the four is likely and the other three are long shots, a well-chosen first question separates the likely one from the rest, and most of the time you are finished after one question rather than two. So the count wanted is an average over the odds. Claude Shannon wrote it down at Bell Labs and published it in the *Bell System Technical Journal* in July and October of 1948, in two halves of a paper called "A Mathematical Theory of Communication".

$$H = -\sum_i p_i \log_2 p_i$$

Here H is the average information in one outcome, measured in bits; the index i runs over the possible outcomes, and p sub i is the probability of outcome i. The minus sign compensates for the negative logarithms of probabilities below one.

Three cases, by hand. A fair coin has two equally likely outcomes, and the answer is exactly 1 bit. A coin biased nine to one comes out at 0.469 bits, and that one is the only one of the three with any arithmetic in it. Nine times in ten the answer is heads, worth 0.152 bits of surprise, contributing 0.137. One time in ten it is tails, worth 3.322 bits, contributing 0.332. The two add to 0.469, so a coin that lopsided carries less than half a bit. A fair eight-sided die gives 3 bits, one for each halving of eight. Give the seven arrangements at the seam equal odds and they come to log base two of seven, which is 2.807 bits. A commit on that seam removes 2.807 bits from what the seam can say about what it used to hold.

Shannon told Myron Tribus that he had gone to John von Neumann for a name, and that von Neumann told him to call it entropy, on the grounds that the same expression appeared in statistical mechanics and that nobody knows what entropy is, so in an argument he would have the advantage. Tribus and Edward McIrvine printed the story in *Scientific American* in September 1971.

The entropy belongs to the description rather than to the thing described. The seam holds 3 and 3 whatever anybody knows. The 2.807 bits are a fact about somebody's odds over the seven arrangements. A different set of odds gives a different number for the same seam. Physicists usually measure it in a natural unit that takes logarithms to the base e instead of two, and in that unit the same 2.807 bits are the natural logarithm of seven, about 1.946: the same count in a different unit, the way a length is the same length in inches or in centimeters.

Which is where the schoolroom gloss goes wrong. Repair makes the world tidier and more determinate, and a seam that goes from 6 and 0 to 3 and 3 has had its uncertainty cut, so anybody reading entropy as a measure of how messy the seam is will get the sign backwards. The seam is as messy after the repair as before it: two whole numbers, sitting at two ends of one overlap. What changed is how many questions it takes to say which two.

## Two messages down one channel

The quantity that runs one way is a comparison rather than a count. Take a settled arrangement of the sort the repair law leaves alone, and call the odds it assigns to each state the reference. Take your own odds over states, which need not be the reference. Ask how many extra questions per state your odds cost you compared with the reference, and the answer is a second quantity, the **relative entropy** of your odds against the reference. It is zero exactly when the two agree, positive otherwise, and measures how far your description sits from the settled one.

Pass both descriptions through the same process, whatever the process is, and they get harder to tell apart. Send two distinguishable messages through the same noisy channel and the outputs are closer together than the inputs were; nothing you do to both of them afterwards can make them further apart again. Relative entropy is the number that quantifies that, and can only fall under further processing.

Repair is a process of that kind, and it leaves the reference where it found it. So the relative entropy of any description against the settled one can only fall as repair runs. That is the second law, as a property of the move.

## The identity underneath the inequality

The falling is an average of something that does not always fall. Take one repair step. Before it, the world is in some state and your odds give that state a probability, and the reference gives it a probability too. The logarithm of the ratio between them is your surprise at finding that state. After the step, the world is in another state, and there is a second surprise, computed the same way against the same reference. The **entropy produced** by that transition is the first surprise minus the second.

Take the exponential of minus the entropy produced and average it over every transition the repair can make, weighted by how likely each one is. When every state has some chance under both your odds and the reference, the average comes out at exactly one, whatever your odds were.

One further condition is checkable at the seam: measured against the reference, the weight the step carries from one state to a second matches the weight it carries back. A repair in that balance satisfies the following at every pair of states, exactly.

$$p(x)\,K(x,y) = e^{\sigma(x,y)}\,q(y)\,K(y,x)$$

Here p of x is the probability your description gives the state before, K of x y is the chance the repair takes that state to the state after, q of y is the probability of the state after, K of y x is the chance the same repair runs the other way, and sigma is the entropy produced. The equation says the forward weight of any transition exceeds the reverse weight of the same transition by exactly the exponential of the entropy produced, at every pair of states, with nothing approximated. Gavin Crooks published the general relation of this form in *Physical Review E* in 1999, the relation the Canberra bead was measured against.

Two consequences follow. Collect all the transitions that produce the same amount of entropy and add up their weights, and the forward total is that same exponential times the reverse total. Count the entropy produced in bits and the exponential turns into a doubling per bit, which is the same statement in the unit the coins were counted in. A transition producing ten bits runs forwards about a thousand times as often as backwards. One producing forty bits, about a million million times as often. The arrow is a ratio rather than a prohibition, which is why a small enough system watched for a short enough time can be caught running the wrong way, and why a cup of coffee is never seen doing it.

And the average of the entropy produced, over all transitions weighted by how likely they are, equals the fall in relative entropy exactly. The mean of the quantity that fluctuates is the descent itself, with no correction term. The second law then follows in one step. The exponential curve bends upward, so averaging it overshoots the exponential of the average, a fact called Jensen's inequality. The average was exactly one, and the only way both can hold is for the mean entropy production to be at least zero. Nothing anywhere in the argument is approximated.

One more relation drops out of the same bookkeeping. Take two quantities you can measure about the arrangement, evaluate the first before a step and the second after, and average over the settled state of a balanced repair. Swap which one you evaluate first. The two averages are equal. Lars Onsager published that symmetry in *Physical Review* on 15 February 1931, worked out its consequences for coupled processes such as the way a temperature difference across a metal junction drives an electric current and a current drives heat, and collected the Nobel Prize in Chemistry for it in 1968. Transport coefficients come in pairs and the pairs are equal. Here it is a two-line consequence of the same relation that gave the arrow.

## Faking a past

If a commit destroys what it resolved, a record of the past is the only remaining access to it. The question is whether a record can be forged.

Set the machine one task. A chain of records claims a history worth twenty bits, meaning twenty yes-or-no questions' worth of detail about what happened. A competing chain claims the same history and has no such history behind it, so the twenty bits it would need to produce are twenty bits it can only guess. A blind guess at twenty bits succeeds one time in two to the twentieth, which is one time in 1,048,576, or 9.5 times in ten million.

Give the machine a hundred thousand attempts and the expected number of successes at that rate is about a tenth of one success. Computing power buys more attempts and leaves the odds on each one exactly where they were. The bits were discarded by the commits that made the history, so there is nothing to copy and nothing to compute.

The past is the set of commits that have been made, together with the certified reads that tie them to one another. Its content is fixed because rewriting it would need information the writes destroyed. The future is the disagreements that have no commit yet. They are not being kept from anybody: their content does not exist in any register in the world, because the repairs that would fix it have not been made.

Chapter six left one unit of disagreement sitting in a world of twelve. One flipped record, thirty seams, nineteen loops, and a leftover of exactly one that no allowed repair removes. Repair in a different order and it sits somewhere else. Every move that put it where it sits was a commit, each one discarding the arrangement it came from. A defect that survives every repair the world can perform is a thing with a history. The history is the chain of writes that carried it, in an order that any observer holding two of those records can check.

Every strand in that web was laid by one commit reading what another commit wrote. Chapter nine counted how fast that can spread: one seam per event, no faster, so a commit can only depend on commits within a certain number of seams of it. The edge of the web advances by at most one seam per event. Calibrate that count in meters and seconds, with a ruler and a clock some observer holds, and it is a speed. Every laboratory that has ever measured that speed has come back with the same number, whatever its own motion.
