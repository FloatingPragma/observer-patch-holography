"""Audit the entire preparation and the two directions of each registration."""


def replay(row):
    drive = row["key"][-1]
    bank = [0]*8
    if drive in "LX":
        bank[:2] = [4200]*2
    if drive in "RX":
        bank[-2:] = [4200]*2
    if drive in "YZ":
        i = 2 if drive == "Y" else 3
        bank[i:i+3] = [120]*3
    total = sum(bank)
    words = [bytearray() for _ in bank]
    knowledge = [[0]*8 for _ in bank]
    watches = [[] for _ in bank]
    for x, y, a, b in row["feeds"]:
        watches[x].append((y, a))
        watches[y].append((x, b))
    hands = row["h"].copy()
    lost = lane = skipped = 0
    while any(bank):
        received = [[] for _ in bank]
        skipped += 1
        for i, (_, parity) in enumerate(row["address"]):
            if parity != lane:
                continue
            for _ in range(min(bank[i], 3)):
                skipped = 0
                d = hands[i]
                words[i].append(d)
                hands[i] = (d+1) % 3
                bank[i] -= 1
                j = row["doors"][i][d]
                if j == 8:
                    lost += 1
                else:
                    assert row["address"][j][1] != lane
                    received[j].append(i)
        assert skipped < 2
        for j, incoming in enumerate(received):
            rank = row["peers"][j].index
            for i in sorted(incoming, key=rank):
                bank[j] += 1
                words[j].append(3 + rank(i))
                dates = list(map(max, knowledge[j], knowledge[i]))
                dates[j] += 1
                knowledge[j] = dates
                for peer, feed in watches[j]:
                    assert feed[dates[j]-1] == dates[peer]
        lane = 1 - lane
    assert lost == total and [w.hex() for w in words] == row["words"]
    for i, registers in enumerate(watches):
        assert all(len(seq) == knowledge[i][i] for _, seq in registers)
