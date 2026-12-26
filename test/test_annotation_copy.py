import unittest
from unittest.mock import patch

from partis import utils


class AnnotationCopyTest(unittest.TestCase):
    def test_flat_fields_and_nested_metadata(self):
        line = {'seqs': ['ACGT'], 'v_gene': 'IGHV1', 'naive_seq': 'ACGA',
                'metadata': [{'tags': ['a']}]}
        with patch.object(utils.copy, 'deepcopy', wraps=utils.copy.deepcopy) as deepcopy:
            result = utils.get_non_implicit_copy(line)
        self.assertNotIn('naive_seq', result)
        result['seqs'].append('TTTT')
        result['metadata'][0]['tags'].append('b')
        self.assertEqual(line['seqs'], ['ACGT'])
        self.assertEqual(line['metadata'][0]['tags'], ['a'])
        deepcopy.assert_called_once_with(line['metadata'])
