"""Raw detector and census falsifiers, separate from payload checksum tests."""
import copy
import importlib.util
from pathlib import Path
import unittest
from unittest.mock import patch

_spec=importlib.util.spec_from_file_location('_ow09_filing_headline',Path(__file__).with_name('headline.py'))
headline=importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(headline)


class RecountTests(unittest.TestCase):
    def test_missing_reference_is_not_a_complete_existential_census(self):
        record=copy.deepcopy(headline.read('weak_inertia'))
        del record['labs']['959061']['0']['cohorts']['reference']
        with patch.object(headline,'read',return_value=record):
            with self.assertRaisesRegex(ValueError,'Winning source substituted'):
                headline.weak_inertia()

    def test_altered_material_motion_rejects_the_positive_inertia_inverse(self):
        record=copy.deepcopy(headline.read('weak_inertia'))
        first=record['labs']['959061']['2']['cohorts']['weak']['panels']['1']['first']
        counts=first['launch_terminal_rail_counts']
        first['launch_terminal_rail_counts']=[[sum(counts[0]),0],[0,sum(counts[1])]]
        first['correlation_interval_99']=[1-headline.signed_error(first['accepted'],65536),1.]
        with patch.object(headline,'read',return_value=record):
            with self.assertRaisesRegex(ValueError,'Unresolved two-lag denominator'):
                headline.weak_inertia()

    def test_missing_source_refusal_rejects_original_start_accounting(self):
        record=copy.deepcopy(headline.read('weak_inertia'))
        first=record['labs']['959061']['0']['cohorts']['weak']['panels']['1']['first']
        first['terminal_stops'][0]['count']+=1
        with patch.object(headline,'read',return_value=record):
            with self.assertRaisesRegex(ValueError,'Lost original source/preparation/guide starts'):
                headline.weak_inertia()

    def test_wrong_native_clock_response_rejects_zero_current(self):
        record=copy.deepcopy(headline.read('current_attachment'))
        entry=record['labs'][0]['panels']['emitted']['terminal_readings']['4']
        values=entry['bank']['draws'];width=3*len(record['hole_configurations'])
        for sign in (0,1):
            for j in range(len(record['hole_configurations'])):
                i=32+sign*width+3*j
                moved=values[i]//3;values[i]-=moved;values[i+1]+=moved
        tail=[values[32+j]+values[32+width+j] for j in range(width)];n=sum(tail)
        entry['clock_dark_interval_99']=headline.interval(sum(tail[3*j+1] for j in range(len(record['hole_configurations']))),n)
        with patch.object(headline,'read',return_value=record):
            with self.assertRaisesRegex(ValueError,'Native source/host Green forecast failed'):
                headline.current_attachment()


if __name__=='__main__':unittest.main()
