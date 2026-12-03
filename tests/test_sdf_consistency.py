#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""The SEAMM data items of an SDF file must agree with the file's own data.

The data files are two real cases, trimmed to their structural data items:

* stale_xyz_property.sdf: the atom block was changed to a restart geometry but the
  SEAMM|XYZ|json| data item was not, so the file used to be read silently with the
  old geometry. It must be refused.
* consistent_xyz_property.sdf: the same structure with both changed. It must read
  cleanly, at the full precision of SEAMM|XYZ|json|.
"""

import json
import logging
from pathlib import Path

import pytest  # noqa: F401
from openbabel import openbabel as ob
from rdkit import Chem

import molsystem
from molsystem import SDFConsistencyError, sdf_set_coordinates
from molsystem.sdf_consistency import (
    check_charge_and_spin,
    check_radicals,
    check_xyz,
)

data_path = Path(__file__).resolve().parent / "data"
STALE = data_path / "stale_xyz_property.sdf"
CONSISTENT = data_path / "consistent_xyz_property.sdf"


def _stored_xyz(text):
    lines = text.split("\n")
    i = next(k for k, line in enumerate(lines) if "<SEAMM|XYZ|json|>" in line)
    j = i + 1
    while lines[j].strip() != "":
        j += 1
    return json.loads("\n".join(lines[i + 1 : j]))


def _block_xyz(text):
    lines = text.split("\n")
    n = int(lines[3][0:3])
    return [
        [float(line[0:10]), float(line[10:20]), float(line[20:30])]
        for line in lines[4 : 4 + n]
    ]


def _flat(xyz):
    return [v for row in xyz for v in row]


def _new_configuration():
    db = molsystem.SystemDB(filename="file:seamm_db?mode=memory&cache=shared")
    return db, db.create_system().create_configuration()


# The real cases, through every reader
def test_stale_property_refused(configuration):
    with pytest.raises(SDFConsistencyError) as e:
        configuration.from_sdf(STALE)
    text = str(e.value)
    assert "(MeCN)7.Br(-)" in text
    assert "differ by up to" in text
    assert "sdf_set_coordinates" in text


def test_stale_property_refused_rdkit(configuration):
    mol = Chem.MolFromMolBlock(STALE.read_text(), removeHs=False)
    for key, value in _properties(STALE.read_text()).items():
        mol.SetProp(key, value)
    with pytest.raises(SDFConsistencyError):
        configuration.from_RDKMol(mol)


def test_stale_property_overrides(configuration):
    text = STALE.read_text()
    configuration.from_sdf_text(text, xyz_mismatch="use atom block")
    assert _flat(configuration.coordinates) == pytest.approx(
        _flat(_block_xyz(text)), abs=1e-9
    )
    configuration.from_sdf_text(text, xyz_mismatch="use property")
    assert _flat(configuration.coordinates) == pytest.approx(
        _flat(_stored_xyz(text)), abs=1e-12
    )


def test_consistent_reads_clean(configuration, caplog):
    text = CONSISTENT.read_text()
    with caplog.at_level(logging.WARNING, logger="molsystem"):
        sysname, confname = configuration.from_sdf_text(text)
    assert caplog.records == []
    assert sysname == "(MeCN)7.Br(-)"
    assert configuration.charge == -1
    assert configuration.spin_multiplicity == 1
    # the full precision of the data item, not the four decimals of the atom block
    assert configuration.coordinates == _stored_xyz(text)


def test_consistent_reads_clean_rdkit(configuration, caplog):
    text = CONSISTENT.read_text()
    mol = Chem.MolFromMolBlock(text, removeHs=False)
    for key, value in _properties(text).items():
        mol.SetProp(key, value)
    with caplog.at_level(logging.WARNING, logger="molsystem"):
        configuration.from_RDKMol(mol)
    assert caplog.records == []
    assert configuration.coordinates == _stored_xyz(text)


def _properties(text):
    """The data items of a record, as RDKit's SDMolSupplier would set them."""
    lines = text.split("\n")
    props = {}
    for k, line in enumerate(lines):
        if line.startswith(">") and "<" in line:
            key = line[line.index("<") + 1 : line.rindex(">")]
            j = k + 1
            while lines[j].strip() != "":
                j += 1
            props[key] = "\n".join(lines[k + 1 : j])
    return props


# Files written by SEAMM read back unchanged, at full precision
@pytest.mark.parametrize("smiles", ["CCO", "c1ccccc1Br", "[NH4+]", "C[CH2]"])
def test_round_trip_full_precision(configuration, smiles, caplog):
    configuration.from_smiles(smiles)
    xyz = configuration.coordinates
    # give the coordinates more digits than the atom block holds
    xyz = [[x + 1.23456789e-5, y - 9.87654321e-6, z + 3.1e-7] for x, y, z in xyz]
    configuration.coordinates = xyz
    text = configuration.to_sdf_text()

    db, other = _new_configuration()
    with caplog.at_level(logging.WARNING, logger="molsystem"):
        other.from_sdf_text(text)
    assert caplog.records == []
    assert _flat(other.coordinates) == pytest.approx(_flat(xyz), abs=1e-10)
    assert other.charge == configuration.charge
    assert other.spin_multiplicity == configuration.spin_multiplicity
    db.close()


def test_round_trip_ion_without_formal_charges(configuration, caplog):
    """A SEAMM file of an ion given only a net charge warns of nothing."""
    configuration.from_smiles("F[P-](F)(F)(F)(F)F")
    configuration.atoms["formal_charge"] = [0] * configuration.n_atoms
    configuration.charge = -1
    text = configuration.to_sdf_text()
    db, other = _new_configuration()
    with caplog.at_level(logging.WARNING, logger="molsystem"):
        other.from_sdf_text(text)
    assert caplog.records == []
    assert other.charge == -1
    db.close()


# A molecule from to_OBMol whose atoms are moved must not keep the old coordinates
def test_moved_obmol_refused(configuration):
    configuration.from_smiles("CCO")
    obmol = configuration.to_OBMol()
    for atom in ob.OBMolAtomIter(obmol):
        atom.SetVector(atom.x() + 1.0, atom.y(), atom.z())
    db, other = _new_configuration()
    with pytest.raises(SDFConsistencyError):
        other.from_OBMol(obmol)
    # deleting the stale data item gives the moved coordinates
    obmol.DeleteData("SEAMM|XYZ|json|")
    other.from_OBMol(obmol)
    assert other.coordinates[0][0] == pytest.approx(
        configuration.coordinates[0][0] + 1.0, abs=1e-6
    )
    db.close()


# The helper
def test_sdf_set_coordinates_fixes_stale_file(configuration):
    text = STALE.read_text()
    block = _block_xyz(text)
    fixed = sdf_set_coordinates(text, block)
    configuration.from_sdf_text(fixed)
    assert _flat(configuration.coordinates) == pytest.approx(_flat(block), abs=1e-10)
    assert _block_xyz(fixed) == block
    # nothing else changes: the lines outside the data item are the same
    before = [line for line in text.split("\n") if not line.startswith(" ")]
    after = [line for line in fixed.split("\n") if not line.startswith(" ")]
    assert [x for x in before if not x.startswith(("[", "]"))] == [
        x for x in after if not x.startswith(("[", "]"))
    ]


def test_sdf_set_coordinates_second_record(configuration):
    configuration.from_smiles("CCO")
    one = configuration.to_sdf_text()
    configuration.from_smiles("O")
    two = configuration.to_sdf_text()
    text = one + two
    new = [[x + 0.5, y, z] for x, y, z in configuration.coordinates]
    changed = sdf_set_coordinates(text, new, record=1)
    assert changed.startswith(one)
    db, other = _new_configuration()
    other.from_sdf_text(changed[len(one) :])
    assert _flat(other.coordinates) == pytest.approx(_flat(new), abs=1e-10)
    db.close()
    with pytest.raises(IndexError):
        sdf_set_coordinates(text, new, record=2)
    with pytest.raises(ValueError):
        sdf_set_coordinates(text, new[:-1], record=1)


# The checks themselves
def test_check_xyz():
    a = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
    b = [[0.0, 0.0, 0.0], [1.0004, 0.0, 0.0]]
    assert check_xyz(a, b) == b
    c = [[0.0, 0.0, 0.0], [1.01, 0.0, 0.0]]
    with pytest.raises(SDFConsistencyError, match="atom 2"):
        check_xyz(a, c, name="x")
    assert check_xyz(a, json.dumps(c), xyz_mismatch="use atom block") == a
    assert check_xyz(a, c, xyz_mismatch="use property") == c
    with pytest.raises(SDFConsistencyError, match="1 atoms"):
        check_xyz(a, c[:1])
    assert check_xyz(a, c[:1], xyz_mismatch="use atom block") == a
    with pytest.raises(ValueError):
        check_xyz(a, b, xyz_mismatch="whatever")


def test_check_charge_and_spin(caplog):
    # water: 10 electrons
    assert check_charge_and_spin([8, 1, 1], [0, 0, 0], [0, 0, 0], 0, 1) == []
    assert check_charge_and_spin([8, 1, 1], [0, 0, 0], [0, 0, 0], 0, 3) == []
    # impossible multiplicity
    assert len(check_charge_and_spin([8, 1, 1], [0, 0, 0], [0, 0, 0], 0, 2)) == 1
    # hydroxide given charge 0 although the block says -1
    w = check_charge_and_spin([8, 1], [-1, 0], [0, 0], 0, 2)
    assert any("formal charges" in x for x in w)
    # an ion with no formal charges in the block is not a mismatch
    assert check_charge_and_spin([8, 1], [0, 0], [0, 0], -1, 1) == []
    # methyl radical: 1 radical electron, multiplicity 2 fine, 1 impossible
    assert check_charge_and_spin([6, 1, 1, 1], [0] * 4, [1, 0, 0, 0], 0, 2) == []
    assert len(check_charge_and_spin([6, 1, 1, 1], [0] * 4, [1, 0, 0, 0], 0, 1)) == 1


def test_check_radicals(caplog):
    with caplog.at_level(logging.WARNING, logger="molsystem"):
        assert check_radicals([2, 0], [3, 0]) == [3, 0]
        # three or more cannot be in the atom block: C2 is [3, 3] with none there
        assert check_radicals([0, 0], [3, 3]) == [3, 3]
        assert caplog.records == []
        assert check_radicals([1, 0], "[0, 1]") == [0, 1]
        assert len(caplog.records) == 1
        assert check_radicals([1, 0], [1]) == [1, 0]
        assert len(caplog.records) == 2


def test_check_xyz_periodic():
    cell = [10.0, 10.5, 11.0, 80.0, 95.0, 100.0]
    from molsystem.sdf_consistency import _cell_vectors

    a, b, c = _cell_vectors(cell)
    xyz = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
    # the second atom one lattice vector (b - c) away: the same position
    image = [xyz[0], [xyz[1][k] + b[k] - c[k] for k in range(3)]]
    assert check_xyz(image, xyz, cell=cell) == xyz
    assert check_xyz(image, xyz, cell=json.dumps(cell)) == xyz
    with pytest.raises(SDFConsistencyError):
        check_xyz(image, xyz)
    half = [xyz[0], [xyz[1][k] + 0.5 * a[k] for k in range(3)]]
    with pytest.raises(SDFConsistencyError):
        check_xyz(half, xyz, cell=cell)


def test_periodic_round_trip(configuration, caplog):
    configuration.periodicity = 3
    configuration.coordinate_system = "Cartesian"
    configuration.cell.parameters = [5.0, 6.0, 7.0, 90.0, 90.0, 90.0]
    configuration.atoms.append(
        x=[0.1, 4.9, 2.5], y=[0.2, 5.9, 3.0], z=[0.3, 6.95, 3.5], atno=[8, 1, 1]
    )
    xyz = configuration.atoms.get_coordinates(fractionals=False)
    text = configuration.to_sdf_text()
    db, other = _new_configuration()
    with caplog.at_level(logging.WARNING, logger="molsystem"):
        other.from_sdf_text(text)
    assert [
        r.getMessage() for r in caplog.records if "SEAMM|XYZ" in r.getMessage()
    ] == []
    assert other.periodicity == 3
    assert _flat(other.atoms.get_coordinates(fractionals=False)) == pytest.approx(
        _flat(xyz), abs=1e-10
    )
    db.close()
