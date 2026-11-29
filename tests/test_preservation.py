import tempfile
import unittest
from pathlib import Path
from rdkit import Chem
from chem_lab.numbering import ordered_graph
from chem_lab.structures import prepare
from chem_lab.verification import compare_series


class PreservationTests(unittest.TestCase):
    def test_numbering_rejects_swapped_enantiomer_fragments(self):
        with tempfile.TemporaryDirectory() as d:
            a,b=Path(d)/'a',Path(d)/'b'
            prepare('F[C@H](Cl)Br.F[C@@H](Cl)Br',a)
            prepare('F[C@@H](Cl)Br.F[C@H](Cl)Br',b)
            self.assertNotEqual(ordered_graph(a/'input.mol'),ordered_graph(b/'input.mol'))

    def test_unspecified_imine_survives_coordinate_export(self):
        with tempfile.TemporaryDirectory() as d:
            prepare('CC(N=Cc1ccccc1)c1ccccc1',d)
            mol=Chem.MolFromMolFile(str(Path(d)/'input.mol'))
            imine=[b for b in mol.GetBonds() if b.GetBondType()==Chem.BondType.DOUBLE]
            self.assertEqual(len(imine),1)
            self.assertEqual(imine[0].GetStereo(),Chem.BondStereo.STEREOANY)
            self.assertNotIn('/',Chem.MolToSmiles(mol))

    def test_empty_or_incomplete_spectra_cannot_verify(self):
        series = {'nucleus': '1H', 'frequency_mhz': 300, 'x_start_ppm': 10,
                  'x_step_ppm': -.1, 'values': [0, 1, 2, 0]}
        for missing in ('nucleus', 'frequency_mhz', 'x_start_ppm', 'x_step_ppm'):
            incomplete = dict(series)
            del incomplete[missing]
            with self.subTest(missing=missing), self.assertRaises(ValueError):
                compare_series(incomplete, incomplete)
        empty = dict(series, values=[])
        with self.assertRaises(ValueError):
            compare_series(empty, empty)

    def test_preservation_is_exact_not_relative_tolerance(self):
        s={'nucleus':'1H','frequency_mhz':300,'x_start_ppm':10,'x_step_ppm':-.1,'values':[0,1,1000,0]}
        self.assertTrue(compare_series(s,dict(s))['matches'])
        changed={**s,'values':[.000001,1,1000,0]}
        self.assertFalse(compare_series(s,changed)['matches'])
        self.assertFalse(compare_series(s,{**s,'x_start_ppm':10.000001})['matches'])

    def test_matching_invalid_scalar_metadata_cannot_verify(self):
        good = {'nucleus': '13C', 'frequency_mhz': 75, 'x_start_ppm': 180,
                'x_step_ppm': -.1, 'values': [0, 1, 2, 0]}
        self.assertTrue(compare_series(good, dict(good))['matches'])
        for key, value in (
            ('nucleus', ' '), ('nucleus', False), ('frequency_mhz', 0),
            ('frequency_mhz', '75'), ('frequency_mhz', float('inf')),
            ('x_start_ppm', float('nan')), ('x_start_ppm', True),
            ('x_step_ppm', 0), ('x_step_ppm', 0.1), ('x_step_ppm', -1e-20),
            ('x_step_ppm', -1e308),
        ):
            with self.subTest(field=key, value=value), self.assertRaises(ValueError):
                invalid = dict(good, **{key: value})
                compare_series(invalid, invalid)
