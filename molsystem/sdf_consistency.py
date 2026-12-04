# -*- coding: utf-8 -*-

"""Consistency of the SEAMM properties in an SDF file with the file's own data.

SEAMM writes the coordinates of a structure twice in an SDF file: in the atom block,
to the four decimals the format allows, and at full precision in the data item
``SEAMM|XYZ|json|``. The readers take the full-precision coordinates, and likewise the
net charge, spin multiplicity, radical electrons and cell from their SEAMM data items,
in preference to the file's own data.

That is right only while the two agree. A file whose atom block was edited and whose
data items were not (or the reverse) used to be read silently with the stale values;
a job then ran from a structure other than the one in the atom block. Now:

* coordinates that differ by more than :data:`XYZ_TOLERANCE` are refused, naming the
  record and the largest deviation, unless the caller explicitly chooses which to use
  (``xyz_mismatch="use property"`` or ``"use atom block"``);
* a net charge, spin multiplicity or radical electrons that disagree with the file's
  own data give a warning, and the SEAMM values are used as before.

:func:`sdf_set_coordinates` changes the coordinates of a record in both places at
once, which is how an SDF file written by SEAMM should be edited.

Nothing here needs Open Babel or RDKit.
"""

import json
import logging
import math

from seamm_util import CompactJSONEncoder

logger = logging.getLogger(__name__)

__all__ = [
    "XYZ_TOLERANCE",
    "XYZ_MISMATCH_CHOICES",
    "SDFConsistencyError",
    "check_xyz",
    "check_charge_and_spin",
    "check_radicals",
    "sdf_set_coordinates",
]

#: The largest difference, in Å, allowed between the atom block of an SDF record and
#: its ``SEAMM|XYZ|json|`` data item. The atom block holds four decimals, so a file
#: written by SEAMM differs by at most 5e-5 Å.
XYZ_TOLERANCE = 1.0e-3

#: How a reader may handle coordinates that disagree: refuse the record (the
#: default), or explicitly take those of the data item or of the atom block.
XYZ_MISMATCH_CHOICES = ("error", "use property", "use atom block")


class SDFConsistencyError(ValueError):
    """The SEAMM data items of an SDF record disagree with its atom block."""


def _record_name(name):
    return f"'{name}'" if name else "(no name)"


def _cell_vectors(parameters):
    """The lattice vectors (rows, Å) of a cell given as a, b, c, alpha, beta, gamma.

    a along x and b in the xy plane, as SEAMM and ASE place them.
    """
    a, b, c, alpha, beta, gamma = (float(v) for v in parameters)
    ca, cb, cg = (math.cos(math.radians(t)) for t in (alpha, beta, gamma))
    sg = math.sin(math.radians(gamma))
    cx = c * cb
    cy = c * (ca - cb * cg) / sg
    cz = math.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
    return [[a, 0.0, 0.0], [b * cg, b * sg, 0.0], [cx, cy, cz]]


def _minimum_image(d, vectors):
    """The shortest periodic image of the displacement d, for lattice vectors."""
    (ax, _, _), (bx, by, _), (cx, cy, cz) = vectors
    # fractional components, from the upper-triangular form of the vectors
    fc = d[2] / cz
    fb = (d[1] - fc * cy) / by
    fa = (d[0] - fb * bx - fc * cx) / ax
    fa, fb, fc = fa - round(fa), fb - round(fb), fc - round(fc)
    return [
        fa * ax + fb * bx + fc * cx,
        fb * by + fc * cy,
        fc * cz,
    ]


def check_xyz(
    block_xyz,
    stored_xyz,
    name=None,
    xyz_mismatch="error",
    tolerance=XYZ_TOLERANCE,
    cell=None,
):
    """The coordinates to use for an SDF record, after checking the two copies.

    Parameters
    ----------
    block_xyz : [[float]*3]
        The coordinates in the atom block, in Å.
    stored_xyz : [[float]*3] or str
        The coordinates in the ``SEAMM|XYZ|json|`` data item, as a list or as its
        JSON text.
    name : str = None
        The record's name (title, or system/configuration), for the message.
    xyz_mismatch : str = "error"
        What to do when they disagree: "error" refuses the record, "use property"
        takes the data item and "use atom block" the atom block, with a warning.
    tolerance : float = XYZ_TOLERANCE
        The largest difference allowed in any coordinate, in Å.
    cell : [float]*6 = None
        For a periodic record, its cell as a, b, c, alpha, beta, gamma (Å and
        degrees). Positions that differ by lattice vectors are then the same.

    Returns
    -------
    [[float]*3]
        The data item's coordinates when they agree with the atom block, else those
        chosen by `xyz_mismatch`.

    Raises
    ------
    SDFConsistencyError
        If they disagree and `xyz_mismatch` is "error", or if the data item has a
        different number of atoms and `xyz_mismatch` is not "use atom block".
    """
    if xyz_mismatch not in XYZ_MISMATCH_CHOICES:
        raise ValueError(
            f"xyz_mismatch must be one of {XYZ_MISMATCH_CHOICES}, not '{xyz_mismatch}'"
        )
    if isinstance(stored_xyz, str):
        stored_xyz = json.loads(stored_xyz)
    block_xyz = [[float(v) for v in xyz] for xyz in block_xyz]
    stored_xyz = [[float(v) for v in xyz] for xyz in stored_xyz]
    record = _record_name(name)
    fix = (
        " Edit an SDF file written by SEAMM with molsystem.sdf_set_coordinates, which "
        "changes both, or read it with xyz_mismatch='use atom block' or "
        "'use property' to choose one."
    )

    if len(stored_xyz) != len(block_xyz):
        if xyz_mismatch == "use atom block":
            logger.warning(
                f"SDF record {record}: SEAMM|XYZ|json| has {len(stored_xyz)} atoms but "
                f"the atom block {len(block_xyz)}; using the atom block, as asked."
            )
            return block_xyz
        raise SDFConsistencyError(
            f"SDF record {record}: the SEAMM|XYZ|json| data item has "
            f"{len(stored_xyz)} atoms but the atom block has {len(block_xyz)}." + fix
        )

    vectors = None
    if cell is not None:
        if isinstance(cell, str):
            cell = json.loads(cell)
        vectors = _cell_vectors(cell)
    worst, atom = 0.0, None
    for i, (a, b) in enumerate(zip(block_xyz, stored_xyz)):
        d = [x - y for x, y in zip(a, b)]
        if vectors is not None:
            d = _minimum_image(d, vectors)
        d = max(abs(v) for v in d)
        if d > worst or math.isnan(d):
            worst, atom = d, i
    if atom is None or worst <= tolerance:
        return stored_xyz

    text = (
        f"SDF record {record}: the SEAMM|XYZ|json| data item and the atom block "
        f"differ by up to {worst:.4f} Å (atom {atom + 1}), more than {tolerance} Å."
    )
    if xyz_mismatch == "use property":
        logger.warning(text + " Using SEAMM|XYZ|json|, as asked.")
        return stored_xyz
    if xyz_mismatch == "use atom block":
        logger.warning(text + " Using the atom block, as asked.")
        return block_xyz
    raise SDFConsistencyError(text + fix)


def check_charge_and_spin(
    atomic_numbers,
    formal_charges,
    radical_electrons,
    charge=None,
    multiplicity=None,
    name=None,
):
    """Warn when the SEAMM net charge or spin multiplicity disagree with the file.

    Only what the file states is compared: the formal charges in the atom block
    when it has any (a block without them may be a SEAMM file of an ion given only
    a net charge), and the parity of the multiplicity against the radical electrons
    when the block has any. The multiplicity must also suit the number of electrons.

    Parameters
    ----------
    atomic_numbers : [int]
    formal_charges : [int]
        The formal charges in the atom block.
    radical_electrons : [int]
        The radical electrons in the atom block.
    charge : int = None
        The ``SEAMM|net charge|int|`` value, if any.
    multiplicity : int = None
        The ``SEAMM|spin multiplicity|int|`` value, if any.
    name : str = None
        The record's name, for the message.

    Returns
    -------
    [str]
        The warnings given.
    """
    record = _record_name(name)
    warnings = []
    block_charge = sum(int(q) for q in formal_charges)
    if charge is not None and any(formal_charges) and int(charge) != block_charge:
        warnings.append(
            f"SDF record {record}: SEAMM|net charge|int| is {charge} but the formal "
            f"charges in the atom block add up to {block_charge}; using {charge}."
        )
    if multiplicity is not None:
        multiplicity = int(multiplicity)
        q = block_charge if charge is None else int(charge)
        n_electrons = sum(int(z) for z in atomic_numbers) - q
        if multiplicity < 1 or (multiplicity - 1) % 2 != n_electrons % 2:
            warnings.append(
                f"SDF record {record}: SEAMM|spin multiplicity|int| is {multiplicity}, "
                f"which is impossible with {n_electrons} electrons (charge {q})."
            )
        elif any(radical_electrons):
            n_radicals = sum(int(r) for r in radical_electrons)
            if (multiplicity - 1) % 2 != n_radicals % 2:
                warnings.append(
                    f"SDF record {record}: SEAMM|spin multiplicity|int| is "
                    f"{multiplicity} but the atom block has {n_radicals} radical "
                    "electrons."
                )
    for text in warnings:
        logger.warning(text)
    return warnings


def check_radicals(block_radicals, stored_radicals, name=None):
    """The radical electrons to use, warning if they disagree with the atom block.

    MDL files hold at most two radical electrons per atom, so SEAMM keeps the full
    count in ``SEAMM|radical electrons|json|``. The two disagree when an atom with at
    most two radical electrons in the data item has them in one and not the other;
    atoms with three or more cannot be shown in the atom block, so are not compared.

    Parameters
    ----------
    block_radicals : [int]
        The radical electrons in the atom block.
    stored_radicals : [int] or str
        The data item, as a list or its JSON text.
    name : str = None
        The record's name, for the message.

    Returns
    -------
    [int]
        The stored values, or those of the atom block if the number of atoms differs.
    """
    if isinstance(stored_radicals, str):
        stored_radicals = json.loads(stored_radicals)
    record = _record_name(name)
    if len(stored_radicals) != len(block_radicals):
        logger.warning(
            f"SDF record {record}: SEAMM|radical electrons|json| has "
            f"{len(stored_radicals)} atoms but the atom block {len(block_radicals)}; "
            "using the atom block."
        )
        return [int(r) for r in block_radicals]
    stored_radicals = [int(r) for r in stored_radicals]
    differ = [
        i + 1
        for i, (a, b) in enumerate(zip(block_radicals, stored_radicals))
        if b <= 2 and (int(a) > 0) != (b > 0)
    ]
    if differ:
        atoms = ", ".join(str(i) for i in differ[:10])
        logger.warning(
            f"SDF record {record}: SEAMM|radical electrons|json| and the atom block "
            f"disagree on which atoms are radicals (atom {atoms}); using "
            "SEAMM|radical electrons|json|."
        )
    return stored_radicals


def _set_record_coordinates(record, xyz):
    """Set the coordinates of one SDF record in the atom block and SEAMM|XYZ|json|."""
    lines = record.split("\n")
    if len(lines) < 4:
        raise ValueError("Not an SDF record: it has fewer than four lines.")
    counts = lines[3]
    if "V3000" in counts:
        i = next(
            (k for k, line in enumerate(lines) if line.startswith("M  V30 BEGIN ATOM")),
            None,
        )
        if i is None:
            raise ValueError("V3000 record without an atom block.")
        k = i + 1
        n = 0
        while not lines[k].startswith("M  V30 END ATOM"):
            fields = lines[k].split()
            if n >= len(xyz):
                raise ValueError(f"The record has more than {len(xyz)} atoms.")
            x, y, z = xyz[n]
            fields[4:7] = [f"{x:.6f}", f"{y:.6f}", f"{z:.6f}"]
            lines[k] = " ".join(fields)
            n += 1
            k += 1
    else:
        n = int(counts[0:3])
        if n != len(xyz):
            raise ValueError(f"The record has {n} atoms, not {len(xyz)}.")
        for k, (x, y, z) in enumerate(xyz):
            line = lines[4 + k]
            for v in (x, y, z):
                if not -9999.99995 < v < 99999.99995:
                    raise ValueError(f"Coordinate {v} does not fit an SDF atom block.")
            lines[4 + k] = f"{x:10.4f}{y:10.4f}{z:10.4f}" + line[30:]
    if n != len(xyz):
        raise ValueError(f"The record has {n} atoms, not {len(xyz)}.")

    # The data item: its value runs from the line after the header to a blank line
    for k, line in enumerate(lines):
        if line.startswith(">") and "<SEAMM|XYZ|json|>" in line:
            end = k + 1
            while end < len(lines) and lines[end].strip() != "":
                end += 1
            value = json.dumps(
                [[float(v) for v in a] for a in xyz], indent=4, cls=CompactJSONEncoder
            )
            lines[k + 1 : end] = value.split("\n")
            break
    return "\n".join(lines)


def sdf_set_coordinates(text, coordinates, record=0):
    """Change the coordinates of a record of an SDF file, in both of its copies.

    The atom block and the ``SEAMM|XYZ|json|`` data item, if the record has one, are
    both set, so that the file reads back with these coordinates. Use this rather than
    editing the atom block of an SDF file written by SEAMM.

    Parameters
    ----------
    text : str
        The text of the SDF file.
    coordinates : [[float]*3]
        The new Cartesian coordinates, in Å, in the record's atom order.
    record : int = 0
        Which record of the file to change, counting from 0.

    Returns
    -------
    str
        The text of the file with the record changed; the rest is unchanged.
    """
    records = text.split("$$$$")
    # The last piece is what follows the last $$$$, usually just a newline
    n_records = len(records) - 1 if records[-1].strip() == "" else len(records)
    if not 0 <= record < n_records:
        raise IndexError(f"The file has {n_records} records, not {record + 1}.")
    piece = records[record]
    # After a $$$$ comes the end of its line; the record starts on the next line,
    # whose title may be empty
    lead = ""
    if record > 0:
        lead = "\r\n" if piece.startswith("\r\n") else "\n"
    body = piece[len(lead) :]
    records[record] = lead + _set_record_coordinates(body, coordinates)
    return "$$$$".join(records)
