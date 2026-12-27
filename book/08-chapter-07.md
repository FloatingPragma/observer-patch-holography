# 7. Why Is There No Such Thing As Now?

Two passengers on an eastbound flight out of Washington had identical names. Both were listed as Mr. Clock. Their tickets were part of an unusual booking for four on October 4, 1971.

Mr. Clock was four cesium-beam atomic clocks, Hewlett-Packard model 5061A, each about the size of a large suitcase and too delicate for the hold. Joseph Hafele was a physicist at Washington University in St. Louis who had worked out, while preparing a lecture in 1969, that an ordinary airliner and an ordinary atomic clock were enough between them to measure something people had been arguing about since 1905. He spent the following year failing to find anybody who would pay for it. After a talk he gave in 1970, Richard Keating, an astronomer at the United States Naval Observatory, came up and mentioned that he worked with atomic clocks for a living and that his employer owned several. The whole thing cost eight thousand dollars, of which seven thousand six hundred went on economy fares.

They flew east around the world, came back, and flew west from 13 to October 17. Then they carried the clocks back into the Naval Observatory and compared them against the clocks that had never left the bench.

Every clock in the building had been running the entire time. None of them agreed.

Going east, the flying clocks had lost 59 nanoseconds against the ones on the ground, give or take 10, where the prediction had been a loss of 40 give or take 23. Going west they had gained 273 nanoseconds, give or take 7, against a prediction of 275 give or take 21. Both papers went into *Science* in July 1972, one titled "Around-the-World Atomic Clocks: Predicted Relativistic Time Gains" and the other, published immediately after it by the same two authors, "Around-the-World Atomic Clocks: Observed Relativistic Time Gains."

Look at what those numbers are attached to. Each came out of subtracting one reading from another in one room, at the end, with the clocks side by side.

That is not the only comparison available, and why the others do not help is the whole of the point. Nothing stops you comparing clocks at a distance. Radio does it. A navigation satellite does nothing else all day: the plane could have sent its reading down and the observatory could have written down what arrived.

The trouble is that the message takes time. The reading arrives stale, and correcting for that means knowing how long the trip took. You can time a round trip without difficulty: send a pulse up, wait for it to come back, read your own clock twice. Splitting that total into the trip out and the trip back is where it stops. Calling the two halves equal is the usual move and a perfectly good working rule, but nothing measures it, and checking it would mean comparing two clocks that are far apart, which is the thing you were trying to do.

What did the flying clock read at the instant the bench clock read noon on the second day out? Every route to an answer goes through an assumption somebody made rather than a measurement somebody took.

Everyone carries a picture around without inspecting it. There is a single present moment, everything in the universe is doing something in it, and clocks are devices for finding out what. On that picture the question about noon on the second day has an answer that Hafele and Keating merely failed to measure. It has none. The single present moment is a part of the description rather than a part of the world. The evidence is that no instrument reads it and no procedure produces one.

Agreement between observers has to be built out of messages: one observer sends, another receives, both write. Do messages need a shared present to happen in?

## The messenger

Take away the clock and look at what is left, which is two observers and a channel.

Two armies sit on hills either side of a valley. The enemy is in the valley. Either army alone loses; both together win, provided they attack at the same time. The only way to communicate is to send a messenger down through the valley, where the messenger may be captured.

The first general sends a rider: attack at dawn. The rider may not arrive, so the first general cannot attack on the strength of having sent him. Suppose the rider does arrive. The second general reads the message and cannot attack either, because he knows that the first general does not know the message got through. A general who suspects he may be attacking alone stays put. So the second general sends the rider back with an acknowledgment. That rider may be captured, so the second general cannot rely on the acknowledgment having landed. The first general receives it, and cannot attack, because he knows the second general does not know the acknowledgment arrived.

Acknowledging the acknowledgment moves the problem one rider further down the road and changes nothing else.

E. A. Akkoyunlu, K. Ekanadham and R. V. Huber published the impossibility proof in 1975, in a paper called "Some Constraints and Tradeoffs in the Design of Network Communications." The argument is three lines long. Any protocol that solves the problem delivers some finite number of messages. Consider the last one delivered. Its sender cannot know it arrived, so the sender's decision cannot have depended on it, and the receiver's decision cannot depend on a message that a working protocol has to be prepared to lose. Delete it. Both generals behave exactly as before. Delete the last message of what is left, and keep going, and you reduce any protocol whatever to one that sends no riders at all. Jim Gray named it the Two Generals Paradox in 1978, in a set of lecture notes on database operating systems.

The proof kills certainty, for any number of exchanges, on any channel that can lose anything. Anyone who has operated a network knows what that leaves. A participant that has gone quiet and a participant that has stopped existing send you exactly the same thing, which is nothing, and no amount of listening tells the two cases apart. You can wait longer, as every networked system does, which is what a timeout is: a decision to call a slow neighbor dead at a moment somebody chose in advance and wrote into a configuration file.

The channel does something else to messages besides losing them. Send two messages one after the other across a network with more than one route through it, and the second can land first, because the routes are of different lengths and one of them had a queue on it. The receiver writes them down as they arrive. That is a real order, it belongs to the receiver, and the sending order it fails to match is held by somebody else on another hill. There is a fix, and everyone who builds these systems uses it: put a number in each message before sending it. The number works because both parties agreed on the numbering in advance, which makes it a piece of freight the message is carrying rather than a fact the receiver discovered.

Every requirement chapter three put on an observer survives that. A bounded view, somewhere to write, and a reading that makes a difference, with the record lasting from the writing of it to the reading of it. Read that last clause again. It asks that the record outlive the writing of it, which is a statement about order. It never mentions a duration, a rate or a second.

## Water, pasta, cheese

A recipe carries the whole distinction. Most people have run one a thousand times without needing a name for it.

Five steps. Fill the pot with water. Bring it to the boil. Put the pasta in. Drain the pasta. Grate the cheese.

Four of those steps are wired together and one is loose. Boiling has to come after filling, since there is nothing to boil otherwise. The pasta goes in after the water boils, and putting it into cold water is a different act with a different result. Draining comes after the pasta goes in. The cheese can be grated at any point, before the pot comes out or while the pasta cooks or the previous evening. No arrangement of the kitchen makes that choice matter.

In how many different orders can this be cooked? The four wired steps have to happen in their one sequence. Grating can be dropped into any of five positions: before filling, between filling and boiling, between boiling and the pasta, between the pasta and draining, or after draining. Five orders, one dinner, and nothing distinguishes them afterward.

Draw it. Four dots in a row with arrows running along them, filling to boiling to pasta to draining, and a fifth dot sitting off to one side with no arrow touching it at all. There is no left-to-right axis in that picture and no place to put one, because putting one in means deciding where the fifth dot goes. Nothing in the kitchen decides that.

The structure underneath is a relation that says, of some pairs of steps, that one must come after the other. The relation has to behave: no step comes after itself, and if grating comes after boiling and boiling comes after filling then grating comes after filling. Beyond that it is permitted to be silent, and about grating and boiling it says nothing at all. A relation like that is a **partial order**. When it is silent about no pair, when every two items are related one way or the other, it is a **total order**.

A printed recipe is a total order. Step one, step two, step three, down the card, and somewhere between the cooking and the cardboard the one choice that never mattered got made and printed as though it had. A card is read in some order, so an order was invented for it.

Leslie Lamport wrote the distributed-systems version in July 1978, in the *Communications of the ACM*, in a paper called "Time, Clocks, and the Ordering of Events in a Distributed System" that runs from page 558 to page 565. He defined one event as happening before another when the first could have influenced the second, showed that this relation is a partial order and nothing stronger, and then gave an algorithm for extending it to a total order so that a computer system could number things. The algorithm needs an arbitrary rule for breaking ties between events that the partial order leaves unrelated. Any rule will serve. Choose a different one and you get a different total order, equally correct, over the same events.

Causality is the partial order. A timeline is a total order. You can have the first without the second. The first is the one the records hand out, built from which read depended on which write. The second is available to anybody willing to break ties, which can be done more than one way.

There is a physics program built around the same shape. In 1987 Luca Bombelli, Joohan Lee, David Meyer and Rafael Sorkin proposed that spacetime, looked at finely enough, is a partial order in which any two related elements have only finitely many others between them. They called it a **causal set**. Sorkin later put what the program asks of one into five words: order plus number equals geometry.

The order half rests on two theorems from the 1970s, one by Stephen Hawking, Alan King and Patrick McCarthy in 1976 and one by David Malament in 1977. Take a spacetime in which no chain of causes loops back on itself and no two distinct events share both their past and their future, and hand somebody nothing but the list of which events can influence which. From that list alone they can rebuild the light cones at every point, and with the light cones every angle and every path a ray of light can take. What the list cannot tell them is how big anything is. A region and a copy of it blown up to twice the size carry the same list. The number half supplies the size: count the elements in a region and the count is its volume.

The hard part runs the other way. Pick a partial order at random and it looks nothing like a spacetime. Daniel Kleitman and Bruce Rothschild proved in 1975 that as the number of elements grows, almost every partial order has three tiers, a bottom, a middle and a top, with no chain longer than three. A world like that would be enormously wide and last three ticks. Causal-set theory gets orders that look like spacetime by scattering points at random through a spacetime given in advance, which tests the idea and takes the spacetime as given.

The opposite fact is just as sharp. Every finite partial order, the three-tier ones included, can be drawn faithfully in a smooth, curved spacetime with three directions of space and one of time, of the well-behaved kind physicists call globally hyperbolic. Faithfully means that one event lies in the future of another in the drawing exactly when the order says it follows it. The curvature at the events can be picked, negative, zero or positive, and the same construction gives drawings with two directions of space instead of three. The theorem is "Any order can be drawn," proved in the [synthesis paper](https://github.com/FloatingPragma/observer-patch-holography/blob/main/paper/observers_are_all_you_need.pdf). So an order alone fixes no geometry. It says which event could have influenced which, and nothing about sizes, durations, curvature or the number of directions. A theory that produces its own partial order needs more than the order to have a continuum: clocks and rulers that observers read, and a reconstruction that turns their records into a space.

The observers build an order of this kind, and the next section spells out how. Each event gets a **source height**, the number of steps in the longest chain of dependencies ending at it. Height goes up along every dependency and comes from who read what, never from anybody's position in an execution list. It counts steps and carries no unit, so it orders events without measuring any duration between them.

The record grammar is generous. Every finite partial order can be written as a pattern of authenticated reads, so records alone force neither single-file events nor a spacetime. What narrows the order is what the reads are allowed to reach. On the sphere of chapter ten a record travels one contact per exchange, handed over together with a unit that one neighbor pays to the next, so a record written some number of contacts away can reach an observer only along a chain of at least that many handovers. Every handover is written twice, as a debit by the giver and a credit by the receiver, both naming the contact they share, and every record names the records it rests on. Those two relations generate the order, and observers who compare their books agree on it. An order of that kind is the order half of Sorkin's slogan. Once a spacetime is given, the theorems of Hawking, King, McCarthy and Malament read its light cones and angles off such an order; which spacetime to draw it in, the order does not say. Sizes and durations need the number half: a count that has been shown to measure volume, or a clock calibrated against one. Chapter fifteen asks which drawings of space the records on an observer's own patch of the sphere allow, and chapter seventeen sets the order beside the counts and the clocks and asks what fixes the sizes. Whatever continuum the observers describe has to come out of that comparison.

## Caused, without earlier

Putting the pasta into unboiled water is a different event from putting it into boiling water. The arrow from boiling to pasta records that dependency and nothing else. It says the second act consumes what the first produced. Nobody consulted a clock to establish it. The arrow would be there in a kitchen with no clock in it.

Carry that across to observers. Alice writes a reading and gives it a number so she can tell it apart from the next reading she writes. Bob reads it and writes down both the number of Alice's entry and the value she left. Bob's accepted update, called a **commit**, contains the evidence that Alice's entry had to precede his. Put together all the verified dependencies of this kind and their chains and you have the partial order. For two records with no chain connecting them, the records supply no answer about which came first. The order in which a computer worked on them is a separate piece of bookkeeping.

## Eight things called time

Values in a program have types, meaning a declaration of what kind of thing each value is, and compilers convert quietly between types they consider close enough. Write a whole number where a decimal is expected and most languages hand you the decimal without comment. The convenience is real, and so is the class of defect where two quantities that were never the same kind of thing get added together because the conversion happened silently.

Eight typed objects enter this discussion, held apart by exactly that mechanism, run in reverse. They are not eight clocks: closure of a complete history and a map from records into spacetime are not clocks at all.

The chef's kitchen makes the distinctions easier to remember. There is the order in which a person carrying out the recipe happened to take each step, called repair order in the model. There is the order that the recipe requires, like boiling water before adding pasta, which in the model is the order of dependencies between records. There is the count of steps a particular cook has completed, a clock readout if that is what the cook counts. There is the actual duration read on a calibrated clock traveling with the cook, called proper time. You may also put all the deliveries and kitchen events on one timetable, a global time coordinate, without making the timetable a clock anyone carries.

Three more ideas will enter the story as we need them. Chapter seventeen connects a sequence of records to a path of events in space and time, called a worldline. Chapter twenty-one works out a way of putting a system's possible changes in order from its own description, using a parameter that takes calibration to become a clock. Chapter thirty-six considers how a whole history could account for itself, which is a condition on the history. The time your laptop takes to run a model is another matter entirely.

"That repair took about a nanosecond" reads a position in a list as a duration. Accept it once and the positions can be added up, so a stretch of the world's history acquires an elapsed time in units, with no clock anywhere in the reasoning and no calibration performed by anybody. The sentence is humdrum, which is exactly why it gets through. Nothing about it sounds like a mistake.

Turning any one of these quantities into another costs a comparison. To turn our cook's tally into minutes, we can measure how long each step takes. Chapter seventeen asks when counting records can measure volumes and compare durations. Without that check, a count of records is just a count.

Take any clock readout and add seventeen to every reading. Every record reads later than the records it depends on, exactly as before, so the shifted readout is a perfectly legal clock for the same history. It is a different clock. Multiply every reading by any positive number instead and the same thing happens. The record order alone fixes neither the origin nor the rate.

## Two meetings

Einstein got to the same place from the opposite direction in 1905. He started from the speed of light being the same for every observer, which is a strong thing to be handed, and derived that two events simultaneous for one observer are not simultaneous for another. The demand was made by a light signal, and simultaneity came apart under it.

Coming the other way, an observer begins with dependencies among records it can check, and those dependencies select no shared present. A logical numbering or a global coordinate can be built on top of them with further choices, and building one makes nothing simultaneous. What is missing is a preferred present, and every common ordering anybody constructs leaves it missing.

Einstein's route needs the speed of light to come out the same for inertial observers, a measured input to his argument. The records' route gets the same fact from the sky: chapter seventeen finds one invariant speed in the transformations that keep an observer's sky intact, and says what calibration of rulers and clocks that step takes. Independent records need no canonical interleaving, even when an executor or a coordinate convention chooses one.

Which is why the only numbers Hafele and Keating could bring home were differences taken at a meeting. Two clocks compare where they meet. Each trip gave the flying clocks two meetings with the bench clocks, one on the way out of the Naval Observatory and one on the way back in. Everything between those two events belongs to a route rather than to a moment. The two routes, east and west, gave answers about a third of a microsecond apart. The one clock that everybody seems to share is a summary of such meetings, and an excellent one wherever the travelers move slowly and gravity along their routes is weak.

## Sixteen schedules

Go back to the twelve observers of chapter six, wired as an icosahedron, thirty overlaps between them, and every one of the two thousand and forty-eight states run under sixteen different repair orders.

Calling them schedules was generous. The sixteen are sixteen lists, each naming which repair move occupies which position, with no duration attached to any position and no rate at which positions go by. Two of those lists that differ only by swapping a pair of moves touching no overlap in common are not two histories of the world. They are one partial order, written down twice, and the ordering between those two moves is the numbering on the recipe card.

That is why all sixteen had to be run. Taking turns properly has nothing behind it here, so the agreement the twelve reach cannot be an artifact of a well-behaved order. The same answer comes out of all sixteen lists.

Which leaves the twelve of them in the position the generals were in. Each sees five neighbors and nothing else. Each holds an order over its own records and over nobody else's. A message from a neighbor lands after an unbounded number of intervening moves, in an order nobody arranged. A leader would have to be recognized as one by observers with no way of comparing what they hold, and a vote would have to be taken in a present that none of them share.

They converge anyway. Every state, every one of the sixteen orders, one answer, arrived at with no leader, no vote and no shared present, the conditions that a branch of engineering has been designing systems to survive since 1975. Chapter six gave the argument that covers the orders nobody ran, and chapter ten proves a result of the same kind for the rule of this book.
