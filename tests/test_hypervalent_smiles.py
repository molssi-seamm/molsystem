# -*- coding: utf-8 -*-

"""SMILES of neutral hypervalent halogen compounds (halogen H4, 2026-12-02).
RDKit allows Cl and Br only valence 1, so without their hypervalent valences
the charge search wrote a neutral BrF3 as F[Br+](F)F, charge +1, unless another
molecule in the database had given every atom a formal_charge column (ChemAI
6103 vs 6106). The result must not depend on that, nor on small changes of the
bond lengths (r2SCAN-3c vs wB97X-3c geometries)."""

import numpy as np
import pytest
from rdkit import Chem

from molsystem import SystemDB

T = [(1, 0, 0), (-1, 0, 0), (0, 1, 0)]
SQP = [(0, 0, 1), (1, 0, -0.1), (-1, 0, -0.1), (0, 1, -0.1), (0, -1, -0.1)]
PBP = [(0, 0, 1), (0, 0, -1)] + [
    (np.cos(2 * np.pi * k / 5), np.sin(2 * np.pi * k / 5), 0) for k in range(5)
]
SPECIES = {
    # name: (centre, ligand, bond lengths, directions, multiplicity, SMILES)
    "BrF3": ("Br", "F", [1.81, 1.81, 1.72], T, 1, "FBr(F)F"),
    "BrF5": ("Br", "F", [1.69, 1.78, 1.78, 1.78, 1.78], SQP, 1, "FBr(F)(F)(F)F"),
    "ClF3": ("Cl", "F", [1.70, 1.70, 1.60], T, 1, "FCl(F)F"),
    "ClF5": ("Cl", "F", [1.57, 1.67, 1.67, 1.67, 1.67], SQP, 1, "FCl(F)(F)(F)F"),
    "IF5": ("I", "F", [1.84, 1.87, 1.87, 1.87, 1.87], SQP, 1, "FI(F)(F)(F)F"),
    "IF7": (
        "I",
        "F",
        [1.79, 1.79, 1.86, 1.86, 1.86, 1.86, 1.86],
        PBP,
        1,
        "FI(F)(F)(F)(F)(F)F",
    ),
    "ClF2": ("Cl", "F", [1.70, 1.70], [(1, 0, 0), (-1, 0, 0)], 2, "FClF"),
    "ClO2": (
        "Cl",
        "O",
        [1.47, 1.47],
        [(1, 0, 0), (np.cos(2.04), np.sin(2.04), 0)],
        2,
        "[O][Cl+][O-]",
    ),
}


def render(name, scale, columns):
    centre, ligand, lengths, directions, multiplicity, _ = SPECIES[name]
    db = SystemDB(filename=f"file:hyper{name}{scale}{columns}?mode=memory&cache=shared")
    try:
        if columns:  # another molecule gives every atom a formal_charge column
            db.create_system(name="anion").create_configuration().from_smiles(
                "F[C-](F)F"
            )
        xyz = [[0.0, 0.0, 0.0]] + [
            list(scale * d * np.array(u) / np.linalg.norm(u))
            for d, u in zip(lengths, directions)
        ]
        configuration = db.create_system(name=name).create_configuration()
        ids = configuration.atoms.append(
            symbol=[centre] + [ligand] * len(lengths),
            x=[p[0] for p in xyz],
            y=[p[1] for p in xyz],
            z=[p[2] for p in xyz],
        )
        configuration.bonds.append(
            i=[ids[0]] * len(lengths), j=ids[1:], bondorder=[1] * len(lengths)
        )
        configuration.charge = 0
        configuration.spin_multiplicity = multiplicity
        return configuration.to_smiles(canonical=True)
    finally:
        db.close()


@pytest.mark.parametrize("columns", [False, True])
@pytest.mark.parametrize("scale", [1.0, 0.985])
@pytest.mark.parametrize("name", list(SPECIES))
def test_neutral_hypervalent_halogens(name, scale, columns):
    smiles = render(name, scale, columns)
    assert smiles == SPECIES[name][-1]
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    assert sum(atom.GetFormalCharge() for atom in mol.GetAtoms()) == 0


def test_hypervalent_valences_by_charge():
    from molsystem.rdkit_ import _candidates

    # a neutral Br with three bonds is now possible, closed-shell
    assert (0, 0, 0) in _candidates(35, 3, False)
    # ... and with two, a neutral radical (ClF2)
    assert (0, 1, 0) in _candidates(17, 2, False)
    # the centre of Cl3- and BrF4- as anions
    assert (-1, 0, 0) in _candidates(17, 2, False)
    assert (-1, 0, 0) in _candidates(35, 4, False)
    # ordinary atoms are unchanged
    assert _candidates(17, 1, False)[0] == (0, 0, 0)
    assert _candidates(6, 4, False) == [(0, 0, 0)]
