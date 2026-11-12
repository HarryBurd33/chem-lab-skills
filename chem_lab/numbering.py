"""Native ChemDraw atom labels tied to a verified MOL record order."""
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from rdkit import Chem
from .native import chemdraw_roundtrip
from .structures import validate_roundtrip


def ordered_graph(path: Path) -> dict:
    m = Chem.MolFromMolFile(str(path), removeHs=False, strictParsing=True)
    if m is None:
        raise ValueError('Invalid molfile for atom numbering')
    for atom in m.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    return {'atoms': [(a.GetAtomicNum(), a.GetIsotope(), a.GetFormalCharge()) for a in m.GetAtoms()],
            'indexed_isomeric_graph': Chem.MolToSmiles(m, canonical=True, isomericSmiles=True),
            'bonds': sorted((min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(),b.GetEndAtomIdx()), str(b.GetBondType())) for b in m.GetBonds())}


def numbered_structure(smiles: str, input_mol: Path, out: Path) -> dict:
    out.mkdir()
    raw = out / 'imported'; raw.mkdir()
    chemdraw_roundtrip(input_mol, raw, True)
    if not validate_roundtrip(smiles, raw/'reopened.mol')['matches'] or ordered_graph(input_mol) != ordered_graph(raw/'reopened.mol'):
        raise ValueError('ChemDraw changed candidate identity or atom order')
    tree = ET.parse(raw/'reopened.cdxml')
    nodes = tree.findall('.//fragment/n')
    count = len(ordered_graph(input_mol)['atoms'])
    ids = [int(n.get('AtomID','0')) for n in nodes]
    if sorted(ids) != list(range(1,count+1)):
        raise ValueError('ChemDraw AtomID mapping is incomplete or duplicated')
    for node in nodes:
        node.set('AtomNumber',node.attrib['AtomID']); node.set('ShowAtomNumber','yes')
    tree.write(out/'input.cdxml',encoding='utf-8',xml_declaration=True)
    chemdraw_roundtrip(out/'input.cdxml',out,True)
    if not validate_roundtrip(smiles,out/'reopened.mol')['matches'] or ordered_graph(input_mol) != ordered_graph(out/'reopened.mol'):
        raise ValueError('Numbered ChemDraw structure changed identity or atom order')
    final = ET.parse(out/'reopened.cdxml').findall('.//fragment/n')
    labels = {n.get('AtomID'):n.get('AtomNumber') for n in final if n.get('ShowAtomNumber')=='yes'}
    if labels != {str(i):str(i) for i in range(1,count+1)}:
        raise ValueError('Native atom numbering did not survive reopening')
    result={'matches':True,'numbering':'1-based MOL atom records, verified ChemDraw AtomID',
            'mol':str(out/'reopened.mol'),'cdx':str(out/'native.cdx'),'pdf':str(out/'preview.pdf')}
    (out/'numbering.json').write_text(json.dumps(result,indent=2))
    return result
