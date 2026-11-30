import copy
import importlib.util
from pathlib import Path
import unittest
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('ow08_headline',HERE/'headline.py')
reader=importlib.util.module_from_spec(spec);spec.loader.exec_module(reader)


class ScientificReaderTests(unittest.TestCase):
    def mutate(self,change):
        base=reader.read('row_08/acceptance_controls');altered=copy.deepcopy(base);change(altered)
        original=reader.read
        def data(component):return altered if component=='row_08/acceptance_controls' else original(component)
        with patch.object(reader,'read',side_effect=data):
            with self.assertRaises(ValueError):reader.acceptance_control()

    def test_null_law_cannot_inherit_native_energy(self):
        self.mutate(lambda r:r['models']['zero_generator']['actual_host_relative_generator_gaps'][0].__setitem__(1,.1))

    def test_duplicate_source_class_is_not_a_complete_enrollment(self):
        self.mutate(lambda r:r['models']['native']['source_rows'].__setitem__(1,copy.deepcopy(r['models']['native']['source_rows'][2])))

    def test_complete_count_uses_actual_charged_source_cohort(self):
        def change(r):r['models']['native']['labs'][0]['collection']['qualified_count']+=1
        self.mutate(change)

    def test_negative_detector_complement_is_rejected(self):
        def change(r):
            bank=next(iter(r['models']['native']['labs'][0]['complete_process_banks'].values()))
            bank['probability'][0]+=.1;bank['probability'][1]-=.1
        self.mutate(change)

    def test_missing_declared_process_bank_rejects_incomplete_census(self):
        def change(r):r['models']['native']['labs'][0]['complete_process_banks'].pop(next(iter(r['models']['native']['labs'][0]['complete_process_banks'])))
        self.mutate(change)

    def test_null_model_must_have_exact_zero_generator(self):
        self.mutate(lambda r:r['models']['zero_generator'].__setitem__('theta',1e-6))

    def test_changed_receiver_ledger_is_rejected(self):
        def change(r):
            r['models']['native']['labs'][0]['collection']['qualified_receiver_energy_sum_integer_1e12_units'] += 1
        self.mutate(change)

    def test_missing_phase_panel_is_rejected(self):
        def change(r):
            panels=r['models']['native']['labs'][0]['source_phase_banks']
            panels.pop(next(iter(panels)))
        self.mutate(change)


if __name__=='__main__':unittest.main()
