from __future__ import annotations
from typing import List, Optional
from rdkit import Chem
from rdkit.Chem import Descriptors

def canonical_smiles(s: Optional[str]) -> Optional[str]:
    if not s: return None
    try:
        mol = Chem.MolFromSmiles(s)
        if not mol: return None
        return Chem.MolToSmiles(mol, canonical=True)
    except Exception:
        return None

def smiles_to_inchi_and_key(smi: Optional[str]):
    if not smi: return (None, None)
    try:
        mol = Chem.MolFromSmiles(smi)
        if not mol: return (None, None)
        inchi = Chem.MolToInchi(mol)
        ik = Chem.InchiToInchiKey(inchi)
        return inchi, ik
    except Exception:
        return (None, None)

def rdkit_class_labels(smi: Optional[str]) -> List[str]:
    labels: List[str] = []
    if not smi: return labels
    mol = Chem.MolFromSmiles(smi)
    if not mol: return labels
    def has(s):
        patt = Chem.MolFromSmarts(s)
        return bool(mol.HasSubstructMatch(patt)) if patt else False
    if has("a"): labels.append("aromatic")
    if has("[#7]"): labels.append("nitrogen-containing")
    if has("[#8]"): labels.append("oxygen-containing")
    if has("[#16]"): labels.append("sulfur-containing")
    if has("[#9,#17,#35,#53]"): labels.append("halogenated")
    if has("C=O"): labels.append("carbonyl")
    if Descriptors.MolWt(mol) > 700: labels.append("large(>700Da)")
    return labels
