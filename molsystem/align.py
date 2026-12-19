# -*- coding: utf-8 -*-

"""Alignment methods for configurations"""

import logging
from math import sqrt

import numpy as np

try:
    import openbabel  # noqa: F401
    import openbabel.openbabel as ob
except ModuleNotFoundError:
    print(
        "Please install openbabel using conda:\n"
        "conda install -c conda-forge openbabel"
    )
    raise

try:
    import rdkit
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign, rdmolops, AllChem
except ModuleNotFoundError:
    print("Please install rdkit using conda:\n     conda install -c conda-forge rdkit")
    raise

logger = logging.getLogger(__name__)

#: Symmetry-aware RMSD lists the ways the structure maps onto itself. RDKit keeps
#: each as a map of all the atoms, about 26 bytes per atom per map, so the number
#: of maps is capped at about this many atoms x maps (~1 GB).
MAX_ATOM_MATCHES = 40_000_000
#: RDKit's own cap on the number of maps
RDKIT_MAX_MATCHES = 1_000_000


def _max_matches(n_atoms):
    """How many symmetry maps RDKit may list for a structure of n_atoms."""
    return max(1, min(RDKIT_MAX_MATCHES, MAX_ATOM_MATCHES // max(1, n_atoms)))


def _align_in_order(structure, reference):
    """The RMSD and 4x4 transform aligning ``structure`` onto ``reference``, atom i
    onto atom i, as RDKit's ``GetAlignmentTransform`` gives them.

    Computed here with numpy (the Kabsch method), since RDKit's overflows the
    stack for structures of more than about 45,000 atoms.
    """
    P = structure.GetConformer(0).GetPositions()
    Q = reference.GetConformer(0).GetPositions()
    if P.shape != Q.shape:
        raise ValueError(
            f"The structures have different numbers of atoms: {len(P)} and {len(Q)}"
        )
    p0 = P.mean(axis=0)
    q0 = Q.mean(axis=0)
    H = (P - p0).T @ (Q - q0)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    moved = (P - p0) @ R.T + q0
    rmsd = float(np.sqrt(((moved - Q) ** 2).sum(axis=1).mean()))
    transform = np.identity(4)
    transform[:3, :3] = R
    transform[:3, 3] = q0 - R @ p0
    return rmsd, transform


def _n_fragments_ob(mol):
    """The number of separate molecules (connected pieces) in an OBMol."""
    parent = list(range(mol.NumAtoms()))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for bond in ob.OBMolBondIter(mol):
        i = find(bond.GetBeginAtomIdx() - 1)
        j = find(bond.GetEndAtomIdx() - 1)
        if i != j:
            parent[i] = j
    return len({find(i) for i in range(mol.NumAtoms())})


def RMSD(
    structure,
    reference,
    include_h=False,
    symmetry=False,
    align=False,
    flavor=None,
    symmetrize_terminal_groups=False,
):
    """Compute the RMSD between configurations.

    Parameters
    ----------
    structure : Configuration, RDKMol, or OBMol

    reference : Configuration, RDKMol, or OBMol
        A single configuration to match. if 'structure' is not a configuration,
        this must match the type of 'structure'.

    include_h : bool = True
        Whether to include hydrogen atoms in the RMSD

    symmetry : bool = False
        Whether to detect symmetric flips. Only atoms equivalent by the molecule's
        graph are swapped; the two O atoms of an acid group (COOH) are not, so
        rotamers of it differ. Only used for a single molecule: in a structure of
        several molecules the atoms are compared in order, since swapping whole
        identical molecules is not a symmetric flip, and listing those swaps takes
        memory without bound (a box of 16,667 waters took ~490 GB).

    symmetrize_terminal_groups : bool = False
        RDKit's option to also treat the terminal atoms of conjugated groups as
        equivalent (the two O of a COOH or NO2). Only with RDKit and symmetry.

    align : bool = False
        Whether to transform the structure to the best alignment with
        the reference.

    flavor : str = None
        The flavor to use. Currently 'rdkit' or 'openbabel'

    Returns
    -------
    {str: float|int}
        RMSD: The RMS between the structure and the reference.
        maximum displacement: The maximum displacement of any atom.
        displaced atom: The index of the atom with the maximum displacement.
        symmetry: Whether symmetric flips were used.
    """
    from .configuration import _Configuration

    if isinstance(structure, _Configuration):
        if isinstance(reference, _Configuration):
            if flavor is None or flavor == "rdkit":
                _structure = structure.to_RDKMol()
                _reference = reference.to_RDKMol()
            elif flavor == "openbabel":
                _structure = structure.to_OBMol()
                _reference = reference.to_OBMol()
            else:
                raise ValueError(f"Cannot handle flavor '{flavor}'")
        elif isinstance(reference, Chem.RWMol):
            if flavor is None or flavor == "rdkit":
                _structure = structure.to_RDKMol()
                _reference = Chem.RWMol(reference)
            else:
                raise ValueError(
                    f"Cannot use flavor '{flavor}' with an RDKMol reference"
                )
        elif isinstance(reference, ob.OBMol):
            if flavor is None or flavor == "openbabel":
                _structure = structure.to_OBMol()
                _reference = ob.OBMol(reference)
            else:
                raise ValueError(
                    f"Cannot use flavor '{flavor}' with an OBMol reference"
                )
        else:
            raise ValueError(
                "Reference must be a Configuration, RDKMol, or OBMol, not "
                f"{type(reference)}"
            )
    elif isinstance(structure, rdkit.Chem.rdchem.RWMol):
        if flavor is not None and flavor != "rdkit":
            raise ValueError(f"Cannot use flavor '{flavor}' with an RDKMol structure")
        if isinstance(reference, _Configuration):
            _structure = Chem.rdchem.RWMol(structure)
            _reference = reference.to_RDKMol()
        elif isinstance(reference, rdkit.Chem.rdchem.RWMol):
            _structure = Chem.rdchem.RWMol(structure)
            _reference = Chem.rdchem.RWMol(reference)
        elif isinstance(reference, ob.OBMol):
            raise ValueError(
                "If the structure is an RDKMol, the reference "
                f"must be a Configuration or RDKMol, not {type(reference)}"
            )
        else:
            raise ValueError(
                "Reference must be a Configuration, RDKMol, or OBMol, not "
                f"{type(reference)}"
            )
    elif isinstance(structure, ob.OBMol):
        if flavor is not None and flavor != "openbabel":
            raise ValueError(f"Cannot use flavor '{flavor}' with an OBMol structure")
        if isinstance(reference, _Configuration):
            _structure = ob.OBMol(structure)
            _reference = reference.to_OBMol()
        elif isinstance(reference, rdkit.Chem.rdchem.RWMol):
            raise ValueError(
                "If the structure is an OBMol, the reference "
                f"must be a Configuration or OBMol, not {type(reference)}"
            )
        elif isinstance(reference, ob.OBMol):
            _structure = ob.OBMol(structure)
            _reference = ob.OBMol(reference)
        else:
            raise ValueError(
                f"Reference must be a Configuration, or OBMol, not {type(reference)}"
            )
    else:
        raise ValueError(
            "Structure must be a Configuration, RDKMol, or OBMol, "
            f"not {type(structure)}"
        )

    if isinstance(_structure, rdkit.Chem.rdchem.RWMol):
        result = RDK_RMSD(
            _structure,
            _reference,
            include_h=include_h,
            symmetry=symmetry,
            symmetrize_terminal_groups=symmetrize_terminal_groups,
        )
        if align:
            if isinstance(structure, _Configuration):
                structure.coordinates_from_RDKMol(_structure)
            else:
                structure.GetConformer(0).SetPositions(
                    _structure.GetConformer(0).GetPositions()
                )
    elif isinstance(_structure, ob.OBMol):
        result = OB_RMSD(
            _structure,
            _reference,
            include_h=include_h,
            symmetry=symmetry,
        )
        if align:
            if isinstance(structure, _Configuration):
                structure.coordinates_from_OBMol(_structure)
            else:
                for at1, at2 in zip(
                    ob.OBMolAtomIter(structure), ob.OBMolAtomIter(_structure)
                ):
                    at1.SetVector(at2.GetVector())

    return result


def RDK_RMSD(
    structure,
    reference,
    include_h=True,
    symmetry=False,
    symmetrize_terminal_groups=False,
):
    """Compute the RMSD between configurations using RDKit.

    Parameters
    ----------
    structure: RDKMol
        The structure to align

    reference : RDKMol
        The structure to compare to.

    include_h : bool = True
        Whether to include hydrogen atoms in the RMSD

    symmetry : bool = False
        Whether to detect symmetric flips. Only atoms equivalent by the molecule's
        graph are swapped; the two O atoms of an acid group (COOH) are not, so
        rotamers of it differ. Only used for a single molecule: in a structure of
        several molecules the atoms are compared in order, since swapping whole
        identical molecules is not a symmetric flip, and listing those swaps takes
        memory without bound (a box of 16,667 waters took ~490 GB).

    symmetrize_terminal_groups : bool = False
        RDKit's option to also treat the terminal atoms of conjugated groups as
        equivalent (the two O of a COOH or NO2). Only with RDKit and symmetry.

    Returns
    -------
    {str: float|int}
        RMSD: The RMS between the structure and the reference.
        maximum displacement: The maximum displacement of any atom.
        displaced atom: The index of the atom with the maximum displacement.

    Note
    ----
    The structure is modified in place to be optimally aligned with the
    reference.
    """
    if not include_h:
        structure = rdmolops.RemoveHs(structure)
        reference = rdmolops.RemoveHs(reference)

    if symmetry and len(Chem.GetMolFrags(structure)) > 1:
        # Several molecules: compare the atoms in order (see the docstring)
        symmetry = False

    if symmetry:
        # RDKit by default treats the terminal atoms of conjugated groups as
        # equivalent: the two O of a COOH once its H is removed, so two rotamers
        # of an acid group look the same (0.10 vs 0.95 A for an Ala-Ala pair).
        # By default only true symmetry is used here.
        max_matches = _max_matches(structure.GetNumAtoms())
        rmsd, transform, atom_map = rdMolAlign.GetBestAlignmentTransform(
            structure,
            reference,
            maxMatches=max_matches,
            symmetrizeConjugatedTerminalGroups=symmetrize_terminal_groups,
        )
        if max_matches < RDKIT_MAX_MATCHES:
            # The maps listed may not include the atoms in order, which may be best
            plain, plain_transform = _align_in_order(structure, reference)
            if plain < rmsd:
                rmsd, transform = plain, plain_transform
                atom_map = [(i, i) for i in range(structure.GetNumAtoms())]
        AllChem.TransformMol(structure, transform)

        max_displacement = -1.0
        displaced_atom = None
        XYZ1 = structure.GetConformer(0).GetPositions()
        XYZ2 = reference.GetConformer(0).GetPositions()
        for at1, at2 in atom_map:
            dist = np.linalg.norm(XYZ1[at1] - XYZ2[at2])
            if dist > max_displacement:
                max_displacement = float(dist)
                displaced_atom = at1
    else:
        rmsd, transform = _align_in_order(structure, reference)
        AllChem.TransformMol(structure, transform)

        XYZ1 = structure.GetConformer(0).GetPositions()
        XYZ2 = reference.GetConformer(0).GetPositions()
        distances = np.linalg.norm(XYZ1 - XYZ2, axis=1)
        displaced_atom = int(np.argmax(distances))
        max_displacement = float(distances[displaced_atom])
        if max_displacement == 0.0:
            displaced_atom = None  # as before: no atom moved
    return {
        "RMSD": rmsd,
        "maximum displacement": max_displacement,
        "displaced atom": displaced_atom,
        "symmetry": symmetry,
    }


def OB_RMSD(structure, reference, include_h=True, symmetry=False):
    """Compute the RMSD between configurations using OpenBabel.

    Parameters
    ----------
    structure: OBMol
        The structure to align

    reference : OBMol
        The structure to compare to.

    include_h : bool = True
        Whether to include hydrogen atoms in the RMSD

    symmetry : bool = False
        Whether to detect symmetric flips. Only used for a single molecule: in a
        structure of several molecules the atoms are compared in order.

    Returns
    -------
    {str: float|int}
        RMSD: The RMS between the structure and the reference.
        maximum displacement: The maximum displacement of any atom.
        displaced atom: The index of the atom with the maximum displacement.

    Note
    ----
    The structure is modified in place to be optimally aligned with the
    reference.
    """
    if symmetry and _n_fragments_ob(structure) > 1:
        # Several molecules: compare the atoms in order (see the docstring)
        symmetry = False
    align = ob.OBAlign(include_h, symmetry)
    align.SetTargetMol(structure)

    try:
        align.SetRefMol(reference)
        align.Align()
        align.UpdateCoords(structure)
        rmsd = align.GetRMSD()

        max_displacement = -1.0
        displaced_atom = None
        for count, at1_at2 in enumerate(
            zip(ob.OBMolAtomIter(structure), ob.OBMolAtomIter(reference))
        ):
            at1, at2 = at1_at2
            dist = sqrt(
                (at1.x() - at2.x()) ** 2
                + (at1.y() - at2.y()) ** 2
                + (at1.z() - at2.z()) ** 2
            )
            if dist > max_displacement:
                max_displacement = float(dist)
                displaced_atom = count
    except TypeError:
        raise
    except Exception as e:
        logger.error(f"Configuration.RMSD {e}")
        raise
    return {
        "RMSD": rmsd,
        "maximum displacement": max_displacement,
        "displaced atom": displaced_atom,
        "symmetry": symmetry,
    }


class AlignMixin:
    """A mixin for handling alignment of configuration."""

    def RMSD(
        self,
        reference,
        include_h=False,
        symmetry=False,
        align=False,
        flavor="rdkit",
        symmetrize_terminal_groups=False,
    ):
        """Compute the RMSD between configurations.

        Parameters
        ----------
        reference : Configuration|OBMol|RDKMol
            The structure to compare and possibly align to

        include_h : bool = True
            Whether to include hydrogen atoms in the RMSD

        symmetry : bool = False
            Whether to detect symmetric flips. Only atoms equivalent by the
            molecule's graph are swapped; the two O atoms of an acid group (COOH)
            are not, so rotamers of it differ. Only used for a single molecule: in
            a structure of several molecules the atoms are compared in order.

        symmetrize_terminal_groups : bool = False
            RDKit's option to also treat the terminal atoms of conjugated groups as
            equivalent (the two O of a COOH or NO2). Only with RDKit and symmetry.

        align : bool = False
            Whether to transform the structure to the best alignment with
            the target.

        flavor : str = "rdkit"
            The flavor to use. Currently 'rdkit' or 'openbabel'

        Returns
        -------
        float or [float]
            The RMS between the structure configuration and the target(s).
        """
        return RMSD(
            self,
            reference,
            include_h=include_h,
            symmetry=symmetry,
            align=align,
            flavor=flavor,
            symmetrize_terminal_groups=symmetrize_terminal_groups,
        )
