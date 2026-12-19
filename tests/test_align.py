#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Symmetry-aware RMSD must not swap the two O atoms of an acid group: two
rotamers of a COOH are different conformers (Thermochemistry, 2026-11-21)."""

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

import molsystem

ALA_ALA = "C[C@H](N)C(=O)N[C@@H](C)C(=O)O"


def rotate(points, a, b, angle):
    """Rotate points by angle about the axis from a to b."""
    k = (b - a) / np.linalg.norm(b - a)
    p = points - a
    c, s = np.cos(angle), np.sin(angle)
    return a + p * c + np.cross(k, p) * s + np.outer(p @ k, k) * (1 - c)


def acid_rotamers():
    """Ala-Ala, and the same with its COOH turned 180 degrees about the Ca-C bond."""
    mol = Chem.AddHs(Chem.MolFromSmiles(ALA_ALA))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mol)
    xyz = mol.GetConformer().GetPositions()
    ca, c, o1, o2, h = mol.GetSubstructMatch(
        Chem.MolFromSmarts("[CX4][CX3](=O)[OX2][H]")
    )
    flipped = xyz.copy()
    moved = [o1, o2, h]
    flipped[moved] = rotate(xyz[moved], xyz[ca], xyz[c], np.pi)
    other = Chem.RWMol(mol)
    conformer = other.GetConformer()
    for i, point in enumerate(flipped):
        conformer.SetAtomPosition(i, point.tolist())
    return Chem.RWMol(mol), other


def test_acid_rotamers_differ_without_h():
    a, b = acid_rotamers()
    result = molsystem.RMSD(b, a, symmetry=True)
    assert result["RMSD"] > 0.5  # 0.95 A; RDKit's default gave 0.10


def test_acid_rotamers_differ_with_h():
    a, b = acid_rotamers()
    result = molsystem.RMSD(b, a, symmetry=True, include_h=True)
    assert result["RMSD"] > 0.5


def test_true_symmetry_still_found():
    """Swapping the numbering of a methyl group's H atoms is still recognized."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CC(=O)O"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    xyz = mol.GetConformer().GetPositions()
    hs = [
        n.GetIdx() for n in mol.GetAtomWithIdx(0).GetNeighbors() if n.GetSymbol() == "H"
    ]
    swapped = xyz.copy()
    swapped[[hs[0], hs[1]]] = xyz[[hs[1], hs[0]]]
    other = Chem.RWMol(mol)
    conformer = other.GetConformer()
    for i, point in enumerate(swapped):
        conformer.SetAtomPosition(i, point.tolist())
    result = molsystem.RMSD(other, Chem.RWMol(mol), symmetry=True, include_h=True)
    assert result["RMSD"] < 1.0e-6


def test_rdkit_option_can_be_turned_on():
    """RDKit's terminal-group symmetrization is still available on request."""
    a, b = acid_rotamers()
    result = molsystem.RMSD(b, a, symmetry=True, symmetrize_terminal_groups=True)
    assert result["RMSD"] < 0.5


def waters(n, shift=0.0, seed=3):
    """n water molecules at random places, as one RDKit molecule; ``shift`` moves
    every atom a little, differently, to make a 'minimized' copy."""
    mol = Chem.RWMol(Chem.AddHs(Chem.MolFromSmiles(".".join(["O"] * n))))
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(0.0, 3.0 * n, (mol.GetNumAtoms(), 3))
    xyz += shift * rng.normal(size=xyz.shape)
    conformer = Chem.Conformer(mol.GetNumAtoms())
    for i, point in enumerate(xyz):
        conformer.SetAtomPosition(i, point.tolist())
    mol.AddConformer(conformer)
    return mol


def test_several_molecules_are_compared_in_order():
    """Symmetry is not used for several molecules: listing the swaps of identical
    molecules took ~490 GB for 16,667 waters (ChemAI job 6237, 2026-12-19)."""
    initial = waters(10)
    final = waters(10, shift=0.05)
    result = molsystem.RMSD(final, initial, symmetry=True, include_h=True)
    assert result["symmetry"] is False
    plain = molsystem.RMSD(waters(10, shift=0.05), initial, include_h=True)
    assert abs(result["RMSD"] - plain["RMSD"]) < 1e-10
    assert result["displaced atom"] == plain["displaced atom"]


def test_one_molecule_still_uses_symmetry():
    structure, reference = acid_rotamers()
    result = molsystem.RMSD(structure, reference, symmetry=True)
    assert result["symmetry"] is True


def test_the_number_of_symmetry_maps_is_capped():
    from molsystem.align import RDKIT_MAX_MATCHES, _max_matches

    assert _max_matches(30) == RDKIT_MAX_MATCHES
    assert _max_matches(50_001) == 799
    assert _max_matches(10**9) == 1


def test_capped_maps_never_beat_the_atoms_in_order(monkeypatch):
    """With only one map allowed, the atoms in order are used if they fit better."""
    import molsystem.align

    mol = Chem.AddHs(Chem.MolFromSmiles("CC(C)(C)C"))  # neopentane: many maps
    AllChem.EmbedMolecule(mol, randomSeed=11)
    reference = Chem.RWMol(mol)
    structure = Chem.RWMol(mol)
    conformer = structure.GetConformer()
    for i in range(structure.GetNumAtoms()):
        p = conformer.GetAtomPosition(i)
        conformer.SetAtomPosition(i, (p.x + 0.01 * (i % 3), p.y, p.z))
    plain = molsystem.RMSD(Chem.RWMol(structure), reference, include_h=True)
    monkeypatch.setattr(molsystem.align, "MAX_ATOM_MATCHES", 1)
    result = molsystem.RMSD(structure, reference, symmetry=True, include_h=True)
    assert result["symmetry"] is True
    assert result["RMSD"] <= plain["RMSD"] + 1e-10


def test_openbabel_several_molecules_are_compared_in_order():
    import openbabel.openbabel as ob

    from molsystem.align import _n_fragments_ob

    conversion = ob.OBConversion()
    conversion.SetInFormat("smi")
    mol = ob.OBMol()
    conversion.ReadString(mol, "O.O.O")
    assert _n_fragments_ob(mol) == 3
    conversion.ReadString(mol, "CCO")
    assert _n_fragments_ob(mol) == 1


def test_atoms_in_order_agree_with_rdkit():
    """The alignment of the atoms in order is computed with numpy (RDKit's
    overflows the stack above ~45,000 atoms); it agrees with RDKit's."""
    from rdkit.Chem import rdMolAlign

    from molsystem.align import _align_in_order

    initial = waters(20)
    final = waters(20, shift=0.1, seed=3)
    ours, transform = _align_in_order(final, initial)
    theirs, their_transform = rdMolAlign.GetAlignmentTransform(final, initial)
    assert abs(ours - theirs) < 1e-8
    assert np.allclose(transform, their_transform, atol=1e-8)
