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

    def test_preservation_is_exact_not_relative_tolerance(self):
        s={'nucleus':'1H','frequency_mhz':300,'x_start_ppm':10,'x_step_ppm':-.1,'values':[0,1,1000,0]}
        self.assertTrue(compare_series(s,dict(s))['matches'])
        changed={**s,'values':[.000001,1,1000,0]}
        self.assertFalse(compare_series(s,changed)['matches'])
        self.assertFalse(compare_series(s,{**s,'x_start_ppm':10.000001})['matches'])
