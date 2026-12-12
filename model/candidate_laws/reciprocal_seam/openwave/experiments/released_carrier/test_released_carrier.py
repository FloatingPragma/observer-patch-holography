"""Independent assertions for the bounded comparison, including its failed controls."""
from pathlib import Path
import json
import shutil
import subprocess
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import measure as m


class ReleasedCarrier(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r = m.measure()

    def test_receipt(self):
        self.assertEqual(json.dumps(self.r, sort_keys=True, indent=2) + '\n',
                         (HERE / 'readings.json').read_text())

    @unittest.skipUnless(shutil.which('node') and
                         (m.RER.parent / 'large-defect-collider/docs/LSS/engine/lss.wasm').is_file(),
                         'optional sibling Collider checkout and Node')
    def test_collider(self):
        native = json.loads(subprocess.check_output(['node', HERE / 'check_kernel.mjs']))
        self.assertEqual({k: sorted(v) for k, v in native.items()}, m.kernel())

    def test_full_capacity_and_checks(self):
        for mode, n in [('terminals', 5), ('with_witnesses', 3)]:
            item = self.r[mode]
            self.assertEqual(sum(bool(x) for x in item['later_spectators'].values()), n)
            self.assertEqual(len(item['all_masks']), 27)
            # Decode each free writing from the two *terminal* reports per owner.
            for text, mask in item['all_masks'].items():
                self.assertEqual(''.join({'10': '2', '00': '1', '01': '0'}[mask[j:j+2]]
                                         for j in (0, 2, 4)), text)
            self.assertEqual(len(item['balanced_examples']), 7)
            self.assertEqual(item['rejected_single_bit_flips'], 42)
            for text, ex in item['balanced_examples'].items():
                self.assertTrue(ex['terminal_match_fake'])
                self.assertEqual(ex['witness_match_fake'], mode == 'terminals' or text == '111')
                self.assertEqual(sum(ex['final_terminal_loads']), 6)
                # The retained extremes involve quiet readings, with no incoming strict product.
                for rail, bit in zip(ex['terminal_books'], item['all_masks'][text]):
                    self.assertEqual(sum(row[3] for row in rail), 1 - int(bit))

    def test_alternative_classes(self):
        c = self.r['terminals']['exterior_pair_alternatives']
        self.assertEqual(sum(c.values()), 852)
        self.assertEqual(c['enrolled rejected'], 25)
        self.assertEqual(sum(c['other '+name] for name in ('A+', 'A-', 'B+', 'B-')), 7)
        for f in self.r['local_forks'].values():
            self.assertEqual(f['accepted_per_source'], {0: 1, 1: 1, 2: 1})
            self.assertGreater(f['without_peer']['0 read from 1'], 0)
            self.assertGreater(f['without_peer']['2 read from 1'], 0)
            self.assertEqual(f['extra_contact_forgeries'], 2)

    def test_changed_process(self):
        c = self.r['colour']
        self.assertEqual(c['native'], {'Bell_ninths': 1, 'stocks_at_20': [4]*3, 'route': [9]})
        self.assertEqual(c['exchange'], {'Bell_ninths': 9, 'stocks_at_20': [1, 2, 3],
                                         'route': [9, 6, 20]})


if __name__ == '__main__':
    unittest.main()
