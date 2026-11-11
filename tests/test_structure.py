import unittest
import numpy as np
from src.structure.validate import validate, reconstruct, upper_triangle
from src.experiments.run_structure_comparison import inner_splits

class StructureTests(unittest.TestCase):
    def test_roundtrip_and_unpaired_accounting(self):
        matrices = np.zeros((2, 101, 101), dtype=np.float32)
        matrices[:, 0, 100] = matrices[:, 100, 0] = .75
        unpaired = 1 - matrices.sum(axis=2)
        self.assertEqual(upper_triangle(matrices).shape, (2, 5050))
        np.testing.assert_array_equal(reconstruct(upper_triangle(matrices), 101), matrices)
        self.assertTrue(validate(matrices, unpaired)['passed'])
        broken = matrices.copy()
        broken[0, 0, 100] = .9
        with self.assertRaisesRegex(ValueError, 'Asymmetric'):
            validate(broken, unpaired)
        with self.assertRaisesRegex(ValueError, 'sum to one'):
            validate(matrices, np.ones_like(unpaired))

    def test_inner_genes_and_complete_coverage(self):
        genes = np.repeat(np.arange(12), 2)
        labels = np.tile([0, 1], 12)
        splits = inner_splits(labels, genes, {'inner_splits': 3, 'seed': 42})
        held_out = np.concatenate([test for _, test in splits])
        np.testing.assert_array_equal(np.sort(held_out), np.arange(24))
        for train, test in splits:
            self.assertFalse(set(genes[train]) & set(genes[test]))

if __name__ == '__main__':
    unittest.main()
