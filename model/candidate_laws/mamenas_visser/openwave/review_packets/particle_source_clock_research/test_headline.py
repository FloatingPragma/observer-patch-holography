"""Detector-count falsifier of the small authors' recount, separate from hashes."""
import copy
import unittest
from unittest.mock import patch

import headline


class HeadlineChecks(unittest.TestCase):
    def test_source_process_detector_can_reject(self):
        record=copy.deepcopy(headline.read('row_08/observer_time'))
        bank=record['labs'][0]['complete_M3_process_banks']['0/0.25/0/1']
        self.assertLess(bank['probability'][0],.1)
        bank['draws']=[record['shots_per_bank'],0,0]
        with patch.object(headline,'read',return_value=record):
            with self.assertRaisesRegex(ValueError,'Process forecast failed'):
                headline.source_clock()

    def test_unused_probability_bins_cannot_hide_negative_law(self):
        record=copy.deepcopy(headline.read('row_08/observer_time'))
        bank=record['labs'][0]['complete_M3_process_banks']['0/0.25/0/1']
        bank['probability'][1]=1.01
        bank['probability'][2]=-.01
        with patch.object(headline,'read',return_value=record):
            with self.assertRaisesRegex(ValueError,'Invalid probability'):
                headline.source_clock()

    def test_other_sector_detector_cannot_hide_in_complement(self):
        record=copy.deepcopy(headline.read('row_08/observer_time'))
        bank=record['labs'][0]['complete_M3_process_banks']['0/0.25/0/1']
        bank['draws']=[0,0,record['shots_per_bank']]
        with patch.object(headline,'read',return_value=record):
            with self.assertRaisesRegex(ValueError,'Process forecast failed'):
                headline.source_clock()

    def test_wire_count_sign_is_checked_before_recount(self):
        path=headline.HERE/'evidence/row_08/matched_clock_wire/results.json'
        record=copy.deepcopy(headline.json.loads(path.read_text()))
        bank=next(iter(record['labs'].values()))['all_start_collection']['0']
        bank['draws'][1]+=bank['draws'][0]+1
        bank['draws'][0]=-1
        with patch.object(headline.json,'loads',return_value=record):
            with self.assertRaisesRegex(ValueError,'Invalid wire count'):
                headline.matched_wire()


if __name__=='__main__':unittest.main()
