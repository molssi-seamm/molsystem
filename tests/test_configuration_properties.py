#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Tests for properties."""

import pprint
import pytest  # noqa: F401


def test_empty(AceticAcid):
    """Test empty properties db."""
    assert AceticAcid.properties.known_properties() == []


def test_add(AceticAcid):
    """Test adding properties db."""
    properties = AceticAcid.properties
    assert not properties.exists("dipole moment")
    properties.add("dipole moment")
    assert properties.known_properties() == ["dipole moment"]
    assert properties.exists("dipole moment")


def test_put(AceticAcid):
    """Test putting some properties and values in."""
    properties = AceticAcid.properties
    properties.add("dipole moment")
    properties.put("dipole moment", 2.0)
    result = properties.get("dipole moment")
    assert result["dipole moment"]["value"] == 2.0


def test_list(AceticAcid):
    """Test a simple query"""
    properties = AceticAcid.properties
    properties.add("dipole moment")
    properties.put("dipole moment", 2.0)

    assert properties.list() == ["dipole moment"]


def test_get_all(AceticAcid):
    """Test getting all the properties and values."""
    answer = {
        "canonical SMILES": {"cid": 1, "sid": 1, "value": "CC(=O)O"},
        "dipole moment": {"cid": 1, "sid": 1, "value": 2.0},
        "number of atoms": {"cid": 1, "sid": 1, "value": 8},
    }
    properties = AceticAcid.properties
    properties.add("dipole moment")
    properties.put("dipole moment", 2.0)

    properties.add(
        "number of atoms", "int", description="The number of atoms in the system"
    )
    properties.put("number of atoms", AceticAcid.n_atoms)

    properties.add(
        "canonical SMILES", "str", description="The canonical SMILEs for the structure"
    )
    properties.put("canonical SMILES", AceticAcid.canonical_smiles)

    result = properties.get()
    if result != answer:
        pprint.pprint(result)
    assert result == answer


def test_list_property_ids(AceticAcid):
    """Test listing properties"""
    system = AceticAcid.system
    sys_properties = system.properties
    all_system_properties = []
    all_system_properties.append(sys_properties.add("dipole", "json", units="debye"))
    sys_properties.put("dipole", [0.0, 1.0, 2.0])
    all_system_properties.append(
        sys_properties.add("enthalpy of formation", "float", units="kJ/mol")
    )
    sys_properties.put("enthalpy of formation", -100.0)

    properties = AceticAcid.properties
    all_configuration_properties = []
    for code in ("Gaussian", "Psi4"):
        for basis in ("STO-3G", "6-31G"):
            all_configuration_properties.append(
                properties.add(f"dipole#{code}#HF/{basis}", "json", units="debye")
            )
            properties.put(f"dipole#{code}#HF/{basis}", [0.1, 0.9, 2.1])
            all_configuration_properties.append(
                properties.add(
                    f"enthalpy of formation#{code}#HF/{basis}", "float", units="kJ/mol"
                )
            )
            properties.put(f"enthalpy of formation#{code}#HF/{basis}", -100.1)

    assert sorted(sys_properties.list(as_ids=True)) == sorted(all_system_properties)
    assert sorted(properties.list(as_ids=True)) == sorted(all_configuration_properties)
    assert (
        sorted(properties.list(as_ids=True, include_system_properties=True))
    ) == sorted(all_configuration_properties + all_system_properties)


def _add(properties, name, value, _type="float", units="E_h"):
    properties.add(name, _type=_type, units=units, noerror=True)
    properties.put(name, value)


def test_reference_pairs_energy_gradients_and_stress(configuration):
    """Energy, gradients and stress come from one model: the one stored last."""
    p = configuration.properties
    V = "ORCA#DFT@WB97M-V/def2-TZVPD"
    D4 = "ORCA#DFT@WB97M-D4/def2-TZVPD"
    _add(p, f"total energy#{V}", -1.0)
    _add(p, f"gradients#{V}", [[0.0, 0.0, 1.0]], _type="json", units="E_h/Å")
    # The D4 gradients are defined first, the energy second
    _add(p, f"gradients#{D4}", [[0.0, 0.0, 2.0]], _type="json", units="E_h/Å")
    _add(p, f"total energy#{D4}", -2.0)

    reference = p.reference()
    assert reference["energy"] == f"total energy#{D4}"
    assert reference["energy kind"] == "total energy"
    assert reference["gradients"] == f"gradients#{D4}"
    assert reference["stress"] is None
    assert reference["model"] == D4
    assert reference["models"] == sorted([V, D4])

    reference = p.reference(model=V)
    assert reference["energy"] == f"total energy#{V}"
    assert reference["gradients"] == f"gradients#{V}"

    # The model alone, without the code
    reference = p.reference(model="DFT@WB97M-V/def2-TZVPD")
    assert reference["energy"] == f"total energy#{V}"

    reference = p.reference(model="ORCA#nothing")
    assert reference["energy"] is None and reference["model"] is None


def test_reference_never_mixes_models(configuration):
    """Gradients only from another model are not used."""
    p = configuration.properties
    _add(p, "total energy#ORCA#A", -1.0)
    _add(p, "gradients#ORCA#B", [[0.0, 0.0, 1.0]], _type="json", units="E_h/Å")
    reference = p.reference()
    assert reference["energy"] == "total energy#ORCA#A"
    assert reference["gradients"] is None


def test_reference_energy_kinds(configuration):
    """DfE0 is preferred, unless a kind is asked for; statistics are never used."""
    p = configuration.properties
    _add(p, "potential energy, stderr#LAMMPS#ff", 0.1, units="kJ/mol")
    _add(p, "total energy#ORCA#A", -1.0)
    _add(p, "DfE0#ORCA#A", 10.0, units="kJ/mol")
    _add(p, "energy gap#ORCA#A", 0.3)

    assert p.reference()["energy"] == "DfE0#ORCA#A"
    reference = p.reference(energy="total energy")
    assert reference["energy"] == "total energy#ORCA#A"
    assert reference["energy kind"] == "total energy"
    assert p.reference(energy="potential energy")["energy"] is None


def test_reference_order_is_first_stored(configuration):
    """Storing a value again keeps its place: the order is when first stored."""
    p = configuration.properties
    _add(p, "total energy#ORCA#A", -1.0)
    _add(p, "total energy#ORCA#B", -2.0)
    p.put("total energy#ORCA#A", -1.5)
    assert p.latest(["total energy#ORCA#A", "total energy#ORCA#B"]) == (
        "total energy#ORCA#B"
    )
    assert p.latest([]) is None


def test_reference_without_energy(configuration):
    p = configuration.properties
    _add(p, "gradients#ORCA#A", [[0.0, 0.0, 1.0]], _type="json", units="E_h/Å")
    reference = p.reference()
    assert reference["energy"] is None
    assert reference["gradients"] == "gradients#ORCA#A"
    assert reference["model"] == "ORCA#A"
