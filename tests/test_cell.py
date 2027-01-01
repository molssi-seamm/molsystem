#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Tests for `cell` in the `molsystem` package."""

import pytest  # noqa: F401
import numpy as np

from molsystem import Cell


def test_construction(configuration):
    """Simplest test that we can make a Cell object"""
    configuration.periodicity = 3
    cell = configuration.cell
    assert str(type(cell)) == "<class 'molsystem.cell._Cell'>"


def test_construction_error(configuration):
    """Test that we get an error for nonperiodic systems"""
    with pytest.raises(TypeError) as e:
        configuration.cell
    if str(e.value) != "The configuration is not periodic!":
        print(e.value)
    assert str(e.value) == "The configuration is not periodic!"


def test_periodic_system(configuration):
    """Test making a simple periodic system."""
    configuration.periodicity = 3
    configuration.coordinate_system = "fractional"
    configuration.cell.parameters = (3.03, 3.03, 3.03, 90, 90, 90)
    configuration.atoms.append(x=[0.0, 0.5], y=[0.0, 0.5], z=[0.0, 0.5], symbol="V")
    assert configuration.atoms.n_atoms == 2
    assert configuration.version == 0


def test_periodic_context(configuration):
    """Test using context."""
    with configuration as tmp:
        tmp.periodicity = 3
        tmp.coordinate_system = "fractional"
        tmp.cell.parameters = (3.03, 3.03, 3.03, 90, 90, 90)
        tmp.atoms.append(x=[0.0, 0.5], y=[0.0, 0.5], z=[0.0, 0.5], symbol="V")
    assert configuration.atoms.n_atoms == 2
    assert configuration.version == 1


def test_cell_object(vanadium):
    """Test getting the cell as a Cell object."""
    cell = vanadium.cell
    assert str(type(cell)) == "<class 'molsystem.cell._Cell'>"
    assert cell == [3.03, 3.03, 3.03, 90.0, 90.0, 90.0]


def test_cell_strain_yy(vanadium):
    """Test straining the cell in the yy direction."""
    cell = vanadium.cell
    assert str(type(cell)) == "<class 'molsystem.cell._Cell'>"
    cell.strain(0, 0.01, 0, 0, 0, 0)
    assert cell == [3.03, 3.0603, 3.03, 90.0, 90.0, 90.0]


def test_cell_strain_xz(vanadium):
    """Test getting the cell as a Cell object."""
    cell = vanadium.cell
    assert str(type(cell)) == "<class 'molsystem.cell._Cell'>"
    cell.strain([0, 0, 0, 0, 0.01, 0])
    answer = [3.030037874763284, 3.03, 3.030037874763284, 90.0, 89.42704697944585, 90.0]
    if not np.allclose(cell.parameters, answer):
        print(cell)
    assert np.allclose(cell.parameters, answer)


def test_cell_vectors():
    """Test the simple Cell objects handling of vectors."""
    cell1 = Cell(2.456, 2.456, 6.696, 90.0, 90.0, 120.0)
    vectors = cell1.vectors()
    cell2 = Cell(1, 1, 1, 90, 90, 90)
    cell2.from_vectors(vectors)
    if cell1 != cell2:
        print(f"{cell1=}")
        print(f"{cell2=}")
    assert cell1 == cell2


@pytest.mark.parametrize(
    "parameters",
    [
        (3.1398, 3.1398, 4.7681, 90.0, 90.0, 120.0),
        (3.8669, 3.8669, 3.8669, 60.0, 60.0, 60.0),
        (5.1, 6.2, 7.3, 81.0, 97.0, 112.0),
        (4.0, 5.0, 6.0, 90.0, 90.0, 90.0),
    ],
)
def test_reciprocal_vectors(parameters):
    """a*, b* and c* are the rows, and their lengths those of the rows."""
    cell = Cell(*parameters)
    vectors = cell.vectors(as_array=True)
    correct = 2 * np.pi * np.linalg.inv(vectors).T

    reciprocal = cell.reciprocal_vectors(as_array=True)
    assert np.allclose(reciprocal, correct)
    assert np.allclose(vectors @ reciprocal.T, 2 * np.pi * np.eye(3))
    assert np.allclose(cell.reciprocal_vectors(), correct)
    assert np.allclose(cell.reciprocal_lengths(), np.linalg.norm(correct, axis=1))


def test_reciprocal_lengths_hexagonal():
    """Brucite: a* and b* must be equal, or a k-point grid breaks the symmetry."""
    lengths = Cell(3.1398, 3.1398, 4.7681, 90, 90, 120).reciprocal_lengths()
    assert np.allclose(lengths, [2.3107, 2.3107, 1.3178], atol=1.0e-4)


def rotation_matrix(axis, angle):
    """Rotate row vectors by the angle, in degrees, about the axis."""
    x, y, z = np.array(axis) / np.linalg.norm(axis)
    K = np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]])
    t = np.radians(angle)
    return np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K


CELLS = [
    (4.0, 5.0, 6.0, 90.0, 90.0, 90.0),
    (3.1398, 3.1398, 4.7681, 90.0, 90.0, 120.0),
    (21.101, 21.101, 21.101, 12.406, 12.406, 12.406),
    (5.1, 6.2, 7.3, 81.0, 97.0, 112.0),
]


@pytest.mark.parametrize("parameters", CELLS)
@pytest.mark.parametrize(
    "axis, angle", [((0, 0, 1), 90), ((1, 2, 3), 77), ((1, 1, 0), 180)]
)
def test_from_turned_vectors(parameters, axis, angle):
    """The rotation returned takes the vectors given to those of the cell."""
    standard = Cell(*parameters).vectors(as_array=True)
    vectors = standard @ rotation_matrix(axis, angle)

    cell = Cell(1, 1, 1, 90, 90, 90)
    R = cell.from_vectors(vectors)

    assert np.allclose(cell.parameters, parameters)
    assert np.allclose(R @ R.T, np.eye(3)) and np.isclose(np.linalg.det(R), 1)
    assert np.allclose(vectors @ R, cell.vectors(), atol=2.0e-6)
    # Fractional coordinates are those of the original vectors
    uvw = np.array([[0.1, 0.2, 0.3], [0.9, 0.5, 0.7]])
    assert np.allclose(cell.to_fractionals(uvw @ vectors @ R), uvw, atol=1.0e-5)


@pytest.mark.parametrize("parameters", CELLS)
def test_from_standard_vectors(parameters):
    """Nothing changes, not even by rounding, if the cell is not turned."""
    vectors = Cell(*parameters).vectors()
    R = Cell(1, 1, 1, 90, 90, 90).from_vectors(vectors)
    assert np.array_equal(R, np.eye(3))


@pytest.mark.parametrize("parameters", CELLS)
@pytest.mark.parametrize("how", ["swap", "mirror"])
def test_from_left_handed_vectors(parameters, how):
    """The structure keeps its handedness: R is a rotation, and the lattice fits."""
    vectors = Cell(*parameters).vectors(as_array=True)
    if how == "swap":
        vectors = vectors[[1, 0, 2]]
    else:
        vectors = vectors * [1, 1, -1]
    assert np.linalg.det(vectors) < 0

    cell = Cell(1, 1, 1, 90, 90, 90)
    R = cell.from_vectors(vectors)
    assert np.isclose(np.linalg.det(R), 1)
    assert np.allclose(vectors @ R, -cell.vectors(as_array=True), atol=2.0e-6)
    assert np.allclose(cell.parameters[:3], np.linalg.norm(vectors, axis=1))


def test_from_vectors_sets_the_configuration(configuration):
    """Atoms and cell still fit together in a configuration."""
    configuration.periodicity = 3
    configuration.coordinate_system = "fractional"
    standard = Cell(3.1, 3.1, 4.8, 90, 90, 120).vectors(as_array=True)
    vectors = standard @ rotation_matrix((1, 2, 3), 40)
    uvw = np.array([[0.0, 0.0, 0.0], [1 / 3, 2 / 3, 0.25]])
    configuration.atoms.append(x=[0, 0], y=[0, 0], z=[0, 0], symbol=["Mg", "O"])

    R = configuration.cell.from_vectors(vectors)
    configuration.atoms.set_coordinates(uvw @ vectors @ R, fractionals=False)
    result = configuration.atoms.get_coordinates(fractionals=True, as_array=True)
    assert np.allclose(result, uvw, atol=1.0e-5)


@pytest.mark.parametrize(
    "vectors",
    [[[1, 0, 0], [2, 0, 0], [0, 0, 1]], [[0, 0, 0]] * 3, [[1, 0, 0], [0, 1, 0]]],
)
def test_from_bad_vectors(vectors):
    with pytest.raises(ValueError):
        Cell(1, 1, 1, 90, 90, 90).from_vectors(vectors)
