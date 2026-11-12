"""Prepare a stereo-aware molfile and verify a native application's export."""

from __future__ import annotations

import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdDepictor


_BOND_TYPES = {
    Chem.BondType.SINGLE,
    Chem.BondType.DOUBLE,
    Chem.BondType.TRIPLE,
    Chem.BondType.AROMATIC,
}
_ATOM_STEREO = {
    Chem.ChiralType.CHI_UNSPECIFIED,
    Chem.ChiralType.CHI_TETRAHEDRAL_CW,
    Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
}
_BOND_STEREO = {
    Chem.BondStereo.STEREONONE,
    Chem.BondStereo.STEREOANY,
    Chem.BondStereo.STEREOE,
    Chem.BondStereo.STEREOZ,
    Chem.BondStereo.STEREOCIS,
    Chem.BondStereo.STEREOTRANS,
}


def _check_supported(mol: Chem.Mol) -> None:
    if any(g.GetGroupType() != Chem.StereoGroupType.STEREO_ABSOLUTE for g in mol.GetStereoGroups()):
        raise ValueError("Relative/enhanced stereo groups are outside the verified absolute-stereo exchange")
    if Chem.GetMolSubstanceGroups(mol):
        raise ValueError("Substance groups are outside the verified molfile exchange")
    for atom in mol.GetAtoms():
        if atom.HasQuery() or atom.GetAtomicNum() == 0:
            raise ValueError(f"Query or wildcard atom at atom {atom.GetIdx() + 1}")
        if atom.GetAtomMapNum():
            raise ValueError(f"Atom maps are outside the verified molfile exchange (atom {atom.GetIdx() + 1})")
        if atom.GetChiralTag() not in _ATOM_STEREO:
            raise ValueError(f"Unsupported stereochemistry at atom {atom.GetIdx() + 1}")
    for bond in mol.GetBonds():
        if bond.HasQuery() or bond.GetBondType() not in _BOND_TYPES:
            raise ValueError(f"Unsupported bond type {bond.GetBondType()} at bond {bond.GetIdx() + 1}")
        if bond.GetStereo() not in _BOND_STEREO:
            raise ValueError(f"Unsupported stereochemistry at bond {bond.GetIdx() + 1}")


def _smiles_mol(smiles: str) -> Chem.Mol:
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a nonempty string")
    smiles = smiles.strip()
    if "|" in smiles:
        raise ValueError("CXSMILES annotations, including enhanced stereo groups, are outside the verified exchange")
    params = Chem.SmilesParserParams()
    params.allowCXSMILES = False
    params.parseName = False
    mol = Chem.MolFromSmiles(smiles, params)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid molecular SMILES: {smiles!r}")
    _check_supported(mol)
    supplied_centers = smiles.count("@") - smiles.count("@@")
    parsed_centers = sum(atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for atom in mol.GetAtoms())
    if parsed_centers != supplied_centers:
        raise ValueError("SMILES contains an atom stereo designation RDKit could not preserve")
    return mol


def _graph(mol: Chem.Mol) -> dict:
    return {
        "canonical_smiles": Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True),
        "atom_count": mol.GetNumAtoms(),
        "fragment_count": len(Chem.GetMolFrags(mol)),
        "formal_charge": Chem.GetFormalCharge(mol),
    }


def prepare(smiles: str, out_dir: str | Path, title: str = "") -> dict:
    """Depict the supplied graph in 2D and save its expected identity."""
    if not isinstance(title, str) or any(ord(char) < 32 or 0xD800 <= ord(char) <= 0xDFFF for char in title):
        raise ValueError("Structure title must be a single line of text")
    mol = _smiles_mol(smiles)
    expected = _graph(mol)
    mol.SetProp("_Name", title)
    # SMILES @/@@ denotes absolute configuration. V2000's default chiral flag 0
    # made ChemDraw 23 reinterpret it as an AND (relative) stereo group.
    mol.SetIntProp("_MolFileChiralFlag", 1)
    rdDepictor.Compute2DCoords(mol, canonOrient=True, forceRDKit=True)
    # Prevent an importing application assigning E/Z from arbitrary 2D coordinates.
    for stereo in Chem.FindPotentialStereo(mol):
        if stereo.type == Chem.StereoType.Bond_Double and stereo.specified == Chem.StereoSpecified.Unspecified:
            mol.GetBondWithIdx(stereo.centeredOn).SetStereo(Chem.BondStereo.STEREOANY)
    block = Chem.MolToMolBlock(mol, includeStereo=True)
    roundtrip = Chem.MolFromMolBlock(block)
    if roundtrip is None or _graph(roundtrip) != expected:
        raise ValueError("The generated molfile changed the supplied molecular graph")

    directory = Path(out_dir).absolute()
    input_mol = directory / "input.mol"
    expected_json = directory / "expected.json"
    identity = {"smiles": smiles, **expected, "title": title}
    created = []
    try:
        directory.mkdir(parents=True, exist_ok=True)
        for path, content in (
            (input_mol, block),
            (expected_json, json.dumps(identity, ensure_ascii=False, indent=2) + "\n"),
        ):
            with path.open("x", encoding="utf-8") as stream:
                created.append(path)
                stream.write(content)
    except OSError as error:
        for path in created:
            path.unlink(missing_ok=True)
        raise ValueError(f"Could not write structure preparation files: {error}") from error
    return {**identity, "input_mol": str(input_mol), "expected_json": str(expected_json)}


def validate_roundtrip(smiles: str, mol_path: str | Path) -> dict:
    """Compare the supplied graph with a molfile exported after native reopening."""
    expected = _graph(_smiles_mol(smiles))
    path = Path(mol_path).absolute()
    if not path.is_file():
        raise ValueError(f"Reopened molfile is missing: {path}")
    try:
        mol = Chem.MolFromMolFile(str(path), sanitize=True, removeHs=True, strictParsing=True)
    except (OSError, RuntimeError) as error:
        raise ValueError(f"Could not read reopened molfile {path}: {error}") from error
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid reopened molfile: {path}")
    _check_supported(mol)
    actual = _graph(mol)
    return {"matches": expected == actual, "expected": expected, "actual": actual}
