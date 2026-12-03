"""Read the local record of one native observer on the joined-law booked sphere."""
ROW_BYTES = 18
MAX_ROUND = 14
LEVELS = ('vacancy', 'colour 1', 'colour 2', 'colour 3', 'weak +Z', 'weak -Z', 'charged double')
SECTORS = ('vacancy', 'colour', 'weak', 'charged double')
STATUS = ('quiet', 'strict', 'entry refused')


def decode_record(row: bytes, *, owner: str, peers: list[dict], round_cut: int | None = None):
    """Decode only records available through cut 0..14, in the owner's local port order."""
    if len(row) != ROW_BYTES or len(peers) != 3:
        raise ValueError('Expected one 18-byte row and three gateways in topology slot order')
    cut = MAX_ROUND if round_cut is None else round_cut
    if type(cut) is not int or not 0 <= cut <= MAX_ROUND:
        raise ValueError('round_cut must be an integer in [0,14]')
    if not 0 <= row[0] < len(LEVELS) or row[1] > 1:
        raise ValueError('Invalid preparation or voting coin')
    colors = [(row[17] >> (2*s)) & 3 for s in range(3)]
    if sorted(colors) != [0, 1, 2]:
        raise ValueError('Invalid native gateway matching')
    gateways = [{**p, 'slot': s, 'matching_colour': colors[s]} for s,p in enumerate(peers)]
    timeline = [{'cut': 0, 'event': 'preparation', 'material': LEVELS[row[0]],
                 'native_repair_coin': row[1]}]
    primary_completed = set()
    repeat_completed = set()

    def append_completion(phase, slot, entry, name):
        status = (entry >> 2) & 3
        load = entry & 3
        high = (entry >> 4) & 1
        if status > 2 or load > 2:
            raise ValueError('Invalid typed completion')
        item = {'cut': phase, 'event': name, 'slot': slot,
                'local_material_load_before_service': load, 'outcome': STATUS[status],
                'own_receipt_load_after_echo': 2*high,
                'receipt_acknowledged': True}
        if status == 1:
            if load == 1:
                raise ValueError('Strict write had single input')
            item['signed_prewrite_contrast_in_local_order'] = 2*(load-1)
        if status == 2:
            item['preflight_data_collar'] = 'previously marked'
        timeline.append(item)

    for phase in range(1, min(cut, 4)+1):
        ballot = (row[2] >> (2*(phase-1))) & 3
        completed = [s for s in range(3) if row[3+s]!=255 and (row[3+s]>>5)==phase-1]
        if len(completed)>1 or (completed and completed[0]!=ballot):
            raise ValueError('Invalid two-end match')
        timeline.append({'cut': phase, 'event': 'primary vote',
                         'slot': None if ballot==3 else ballot,
                         'result': 'mutual grant' if completed else ('inactive' if ballot==3 else 'expired')})
        for s in completed:
            append_completion(phase, s, row[3+s], 'primary completion')
            primary_completed.add(s)
    for phase in range(5, min(cut, 13)+1):
        c=(phase-5)%3
        s=colors.index(c)
        if 8<=phase<=10:
            entry=row[6+s]
            if entry!=255:
                timeline.append({'cut': phase,'event': 'repeat vote','slot':s,'result':'mutual grant'})
                append_completion(phase,s,entry,'repeat completion')
                repeat_completed.add(s)
        else:
            load=row[(9+phase-5) if phase<=7 else (12+phase-11)]
            if load!=255:
                timeline.append({'cut':phase, 'event':'whole-stock gateway transfer', 'slot':s,
                                 'local_material_load_after_arrival':load})
    if cut==14:
        sector=row[16]
        if sector>3 or (sector==2 and row[15]>7) or (sector!=2 and row[15]!=255):
            raise ValueError('Invalid terminal read')
        event={'cut':14,'event':'terminal sector read','sector':SECTORS[sector]}
        if sector==2:
            event['terminal_calibrated_axis_results_on_separate_copies']={
                axis:1 if row[15] & (1<<i) else -1 for i,axis in enumerate(('X','Y','Z'))}
        timeline.append(event)
    return {'schema':'joined-observer-record.v1','owner':str(owner),'round_cut':cut,
            'gateways':gateways,'timeline':timeline,
            'initial_requests_pending':[s for s in range(3) if s not in primary_completed],
            'repeat_requests_pending':([s for s in range(3) if s not in repeat_completed] if cut>=8 else [])}
