# -*- coding: utf-8 -*-

"""Interface to openbabel."""

import logging
import json
from pathlib import Path
import string

try:
    import openbabel  # noqa: F401
    import openbabel.openbabel as ob
except ModuleNotFoundError:
    print(
        "Please install openbabel using conda:\n"
        "     conda install -c conda-forge openbabel"
    )
    raise

from seamm_util import CompactJSONEncoder

from .sdf_consistency import check_charge_and_spin, check_radicals, check_xyz

from .bonds import dative_donor_acceptor, DATIVE

logger = logging.getLogger(__name__)

references = [
    """\
@Misc{openbabel1,
    title = {The Open Babel Package},
    month = {$month},
    year = {$year},
    author = {Geoffrey R. Hutchinson, et al.},
    url = {http://openbabel.org},
    version = {$version}
}
    """,
    """\
@Article{openbabel2,
    author={O'Boyle, Noel M.
    and Banck, Michael
    and James, Craig A.
    and Morley, Chris
    and Vandermeersch, Tim
    and Hutchison, Geoffrey R.},
    title={Open Babel: An open chemical toolbox},
    journal={Journal of Cheminformatics},
    year={2011},
    month={Oct},
    day={07},
    volume={3},
    number={1},
    pages={33},
    issn={1758-2946},
    doi={10.1186/1758-2946-3-33},
    url={https://doi.org/10.1186/1758-2946-3-33}
}
    """,
]


def openbabel_version():
    """Return the version of openbabel."""
    return ob.OBReleaseVersion()


def openbabel_citations():
    """Return the BibTeX citations for OpenBabel"""
    citations = []
    try:
        version = openbabel_version()
        tmp = version.split(".")
        year = tmp[0]
        if len(tmp) > 1:
            month = tmp[1]
        else:
            month = "?"

        for reference in references:
            template = string.Template(reference)
            citation = template.substitute(month=month, version=version, year=year)
            citations.append(citation)
    except Exception:
        pass
    return citations


class OpenBabelMixin:
    """A mixin for handling OpenBabel via its Python interface."""

    def to_OBMol(self, properties=None, canonical=False):
        """Return an OBMol object for the configuration, template, or subset.

        Parameters
        ----------
        properties : str = None
            Which properties to attach as data, e.g. "*" for all; None for none.
        canonical : bool = False
            Make the molecule depend only on the configuration, not on the order in
            which its bonds and properties were stored: the bonds are added sorted
            by their atoms, and the properties sorted by name. (Open Babel chooses
            the bonds it draws as stereo wedges by their order, and the database
            returns properties in no defined order.)
        """
        atoms = self.atoms

        # The atomic formal charges, if any. Note that these belong to the individual
        # atoms: the molecular charge and spin multiplicity are set below, with
        # SetTotalCharge() and SetTotalSpinMultiplicity(). Putting them on the first
        # atom instead gives that atom a bogus formal charge and, since Open Babel's
        # atomic spin convention is not the molecular one -- atomic 1 means a singlet
        # carbene, not a closed shell -- a spurious radical flag, e.g. "RAD=1" in SDF.
        if "formal_charge" in atoms:
            formal_charges = atoms.get_column_data("formal_charge")
        else:
            formal_charges = [0] * atoms.n_atoms
        if "radical_electrons" in atoms:
            radicals = [int(r or 0) for r in atoms.get_column_data("radical_electrons")]
        else:
            radicals = [0] * atoms.n_atoms

        ob_mol = ob.OBMol()
        for atno, xyz, formal_charge in zip(
            atoms.atomic_numbers,
            atoms.get_coordinates(fractionals=False, in_cell="molecule"),
            formal_charges,
        ):
            ob_atom = ob_mol.NewAtom()
            ob_atom.SetAtomicNum(atno)
            ob_atom.SetVector(*xyz)
            if formal_charge != 0:
                ob_atom.SetFormalCharge(formal_charge)
            if radicals[ob_atom.GetIdx() - 1] > 0:
                # Open Babel's spin multiplicity of an atom: 2 for one radical
                # electron, 3 for two ...
                ob_atom.SetSpinMultiplicity(radicals[ob_atom.GetIdx() - 1] + 1)

        # 1-based indices in ob.
        index = {j: i for i, j in enumerate(self.atoms.ids, start=1)}
        has_dative = False
        bonds = self.bonds.bonds()
        if canonical:
            bonds = sorted(
                bonds,
                key=lambda row: sorted((index[row["i"]], index[row["j"]])),
            )
        for row in bonds:
            dative = dative_donor_acceptor(row["i"], row["j"], row["bondorder"])
            if dative is not None:
                # MDL bond type 9 runs from the donor, the bond's begin atom
                ob_mol.AddBond(index[dative[0]], index[dative[1]], DATIVE)
                has_dative = True
            else:
                ob_mol.AddBond(index[row["i"]], index[row["j"]], row["bondorder"])
        if has_dative:
            # Open Babel would perceive stereocentres (the Sn of SnPh4) and write a
            # wedge from one, turning a dative bond around (Sn -> C). The 3D
            # coordinates hold the stereochemistry.
            ob_mol.SetChiralityPerceived(True)

        if self.__class__.__name__ == "_Configuration":
            ob_mol.SetTotalCharge(self.charge)
            if self.spin_multiplicity is None:
                n_electrons = sum(self.atoms.atomic_numbers) - self.charge
                if n_electrons % 2 == 0:
                    multiplicity = 1
                else:
                    multiplicity = 2
                self.spin_multiplicity = multiplicity
            ob_mol.SetTotalSpinMultiplicity(self.spin_multiplicity)

        # Set local radical character
        ob_mol.AssignSpinMultiplicity(True)

        # Add the net charge and spin multiplicity as properties for configurations
        pair = ob.OBPairData()

        if self.__class__.__name__ == "_Configuration":
            pair.SetAttribute("SEAMM|net charge|int|")
            pair.SetValue(str(self.charge))
            ob_mol.CloneData(pair)

            pair.SetAttribute("SEAMM|spin multiplicity|int|")
            pair.SetValue(str(self.spin_multiplicity))
            ob_mol.CloneData(pair)

            # Add the coordinates to keep more precision than e.g. SDF files keep.
            pair.SetAttribute("SEAMM|XYZ|json|")
            pair.SetValue(
                json.dumps(
                    self.atoms.get_coordinates(fractionals=False),
                    indent=4,
                    cls=CompactJSONEncoder,
                )
            )
            ob_mol.CloneData(pair)

            # Radical electrons: MDL files hold only one or two per atom (M  RAD),
            # not e.g. the three of each Ge in [Ge][Ge]
            if any(radicals):
                pair.SetAttribute("SEAMM|radical electrons|json|")
                pair.SetValue(json.dumps(radicals))
                ob_mol.CloneData(pair)

            # If periodic, add cell
            if self.periodicity != 0:
                pair.SetAttribute("SEAMM|cell|json|")
                pair.SetValue(
                    json.dumps(self.cell.parameters, indent=4, cls=CompactJSONEncoder)
                )
                ob_mol.CloneData(pair)

            # Add the system and configuration names.
            if self.system.name is not None:
                pair.SetAttribute("SEAMM|system name|str|")
                pair.SetValue(self.system.name)
                ob_mol.CloneData(pair)

            if self.name is not None:
                pair.SetAttribute("SEAMM|configuration name|str|")
                pair.SetValue(self.name)
                ob_mol.CloneData(pair)

        if properties is not None:
            data = self.properties.get(properties, include_system_properties=True)
            items = sorted(data.items()) if canonical else data.items()
            for _property, value in items:
                _type = self.properties.type(_property)
                units = self.properties.units(_property)
                value = value["value"]
                key = f"SEAMM|{_property}|{_type}|"
                if units is not None and units != "":
                    key += units

                if _type == "json":
                    value = json.dumps(value)

                pair.SetAttribute(key)
                pair.SetValue(str(value))
                ob_mol.CloneData(pair)
        return ob_mol

    def from_OBMol(
        self,
        ob_mol,
        properties="all",
        atoms=True,
        coordinates=True,
        bonds=True,
        xyz_mismatch="error",
    ):
        """Transform an Open Babel molecule into the current object.

        Parameters
        ----------
        rdk_mol : rdkit.chem.molecule
            The RDKit molecule object

        properties : str = "all"
            Whether to include all properties or none

        atoms : bool = True
            Recreate the atoms

        coordinates : bool = True
            Update the coordinates

        bonds : bool = True
            Recreate the bonds from the RDKit molecule

        xyz_mismatch : str = "error"
            What to do if the coordinates in the SEAMM|XYZ|json| data item differ
            from the molecule's (the atom block of an SDF file) by more than
            molsystem.XYZ_TOLERANCE: "error" raises SDFConsistencyError, "use
            property" or "use atom block" choose one. A molecule from to_OBMol
            whose atoms were then moved must have that data item deleted.

        Returns
        -------
        (str, str) : system_name, configuration_name
        """
        system_name = None
        configuration_name = None
        record = ob_mol.GetTitle()

        atnos = []
        Xs = []
        Ys = []
        Zs = []
        qs = []
        rs = []
        for ob_atom in ob.OBMolAtomIter(ob_mol):
            atno = ob_atom.GetAtomicNum()
            atnos.append(atno)
            Xs.append(ob_atom.x())
            Ys.append(ob_atom.y())
            Zs.append(ob_atom.z())
            logger.debug(f"atom {atno} {ob_atom.x()} {ob_atom.z()} {ob_atom.z()}")
            qs.append(ob_atom.GetFormalCharge())
            rs.append(max(0, ob_atom.GetSpinMultiplicity() - 1))

        Is = []
        Js = []
        BondOrders = []
        for ob_bond in ob.OBMolBondIter(ob_mol):
            ob_i = ob_bond.GetBeginAtom()
            ob_j = ob_bond.GetEndAtom()
            i = ob_i.GetIdx()
            j = ob_j.GetIdx()
            bondorder = ob_bond.GetBondOrder()
            Is.append(i)
            Js.append(j)
            BondOrders.append(bondorder)
            logger.debug(f"bond {i} - {j} {bondorder}")

        if atoms:
            self.clear()

        # Get the property data, cast to correct type
        data = {}
        for item in ob_mol.GetData():
            key = item.GetAttribute()
            if not key.startswith("SEAMM|") and (
                item.GetDataType() != ob.PairData
                or item.GetOrigin() in (ob.perceived, ob.local)
            ):
                # Open Babel's own data (SSSR, LSSR, StereoData, "MOL Chiral
                # Flag", "OpenBabel Symmetry Classes"), not the file's
                continue
            value = item.GetValue()
            if key.startswith("SEAMM|"):
                data[key] = value
            else:
                try:
                    value = int(value)
                except Exception:
                    try:
                        value = float(value)
                    except Exception:
                        pass
                data[key] = value

        # Check for property items for charge and multiplicity
        if self.__class__.__name__ == "_Configuration":
            self.charge = ob_mol.GetTotalCharge()
            self.spin_multiplicity = ob_mol.GetTotalSpinMultiplicity()
            stored_charge = data.get("SEAMM|net charge|int|")
            stored_multiplicity = data.get("SEAMM|spin multiplicity|int|")
            if "SEAMM|net charge|int|" in data:
                self.charge = int(data["SEAMM|net charge|int|"])
                del data["SEAMM|net charge|int|"]
            if "SEAMM|spin multiplicity|int|" in data:
                self.spin_multiplicity = int(data["SEAMM|spin multiplicity|int|"])
                del data["SEAMM|spin multiplicity|int|"]
            if "SEAMM|radical electrons|json|" in data:
                rs = check_radicals(
                    rs, data["SEAMM|radical electrons|json|"], name=record
                )
                del data["SEAMM|radical electrons|json|"]
            check_charge_and_spin(
                atnos,
                qs,
                rs,
                charge=stored_charge,
                multiplicity=stored_multiplicity,
                name=record,
            )
            if "SEAMM|XYZ|json|" in data:
                XYZ = check_xyz(
                    [[x, y, z] for x, y, z in zip(Xs, Ys, Zs)],
                    data["SEAMM|XYZ|json|"],
                    name=record,
                    xyz_mismatch=xyz_mismatch,
                    cell=data.get("SEAMM|cell|json|"),
                )
                Xs = [x for x, y, z in XYZ]
                Ys = [y for x, y, z in XYZ]
                Zs = [z for x, y, z in XYZ]
                del data["SEAMM|XYZ|json|"]
            if "SEAMM|cell|json|" in data:
                if atoms or coordinates:
                    self.periodicity = 3
                    self.cell.parameters = json.loads(data["SEAMM|cell|json|"])
                    self.coordinate_system = "fractional"
                del data["SEAMM|cell|json|"]
            if "SEAMM|system name|str|" in data:
                system_name = data["SEAMM|system name|str|"]
                del data["SEAMM|system name|str|"]
            if "SEAMM|configuration name|str|" in data:
                configuration_name = data["SEAMM|configuration name|str|"]
                del data["SEAMM|configuration name|str|"]

        if atoms:
            extra = {}
            if any([i != 0.0 for i in qs]):
                if "formal_charge" not in self.atoms:
                    self.atoms.add_attribute("formal_charge", coltype="int", default=0)
                extra["formal_charge"] = qs
            if any(r != 0 for r in rs):
                if "radical_electrons" not in self.atoms:
                    self.atoms.add_attribute(
                        "radical_electrons", coltype="int", default=0
                    )
                extra["radical_electrons"] = rs
            ids = self.atoms.append(x=Xs, y=Ys, z=Zs, atno=atnos, **extra)
            if self.periodicity != 0:
                xyz = [[x, y, z] for x, y, z in zip(Xs, Ys, Zs)]
                self.atoms.set_coordinates(xyz, fractionals=False)
        else:
            ids = self.atoms.ids

            if coordinates:
                xyz = [[x, y, z] for x, y, z in zip(Xs, Ys, Zs)]
                self.atoms.set_coordinates(xyz, fractionals=False)

        if atoms or bonds:
            i = [ids[x - 1] for x in Is]
            j = [ids[x - 1] for x in Js]
            self.bonds.append(i=i, j=j, bondorder=BondOrders)

        # Record any properties in the database if desired
        if properties == "all":
            for key, value in data.items():
                if key.startswith("SEAMM|"):
                    # SEAMM|<property>|<type>|<units>. A property's name may hold
                    # '|' (density#LAMMPS#LAMMPS:MD|FF@oplsaa+), so split the
                    # type and units off the end.
                    _property, _type, units = key[len("SEAMM|") :].rsplit("|", 2)
                    # Keep dimensionless units as "", matching the property
                    # definitions, rather than turning them into None (NULL).
                    units = units.strip()
                    if not self.properties.exists(_property):
                        self.properties.add(_property, _type=_type, units=units)
                    if _type == "int":
                        value = int(value)
                    elif _type == "float":
                        value = float(value)
                    elif _type == "json":
                        value = json.loads(value)
                    else:
                        pass

                    if not self.properties.exists(_property):
                        self.properties.add(_property, _type=_type, units=units)

                    self.properties.put(_property, value)
                else:
                    if not self.properties.exists(key):
                        _type = value.__class__.__name__
                        self.properties.add(key, _type)
                    self.properties.put(key, value)
        return system_name, configuration_name

    def coordinates_from_OBMol(self, ob_mol):
        """Update the coordinates from an Open Babel molecule."""
        XYZs = []
        for ob_atom in ob.OBMolAtomIter(ob_mol):
            XYZs.append([ob_atom.x(), ob_atom.y(), ob_atom.z()])

        self.coordinates = XYZs

    def coordinates_to_OBMol(self, ob_mol):
        """Update the coordinates of an Open Babel molecule from the configuration."""
        XYZs = self.coordinates
        for XYZ, ob_atom in zip(XYZs, ob.OBMolAtomIter(ob_mol)):
            ob_atom.SetVector(*XYZ)

    def find_substructures(self, template):
        """Find the substructures matching the template.

        Parameters
        ----------
        template : str, _Configuration, _Template, or _Subset
            The template, which may be a SMARTS string, or a molecular object.

        Returns
        -------
        [[int]]
            Lists of atom ids for matches.
        """
        if isinstance(template, str):
            smarts = template
        else:
            smarts = self.smiles

        ob_mol = self.to_OBMol()

        pattern = ob.OBSmartsPattern()
        pattern.Init(smarts)
        pattern.Match(ob_mol)
        maplist = pattern.GetUMapList()

        return [x for x in maplist]

    def from_sdf_text(self, text, properties="all", xyz_mismatch="error"):
        """Get the text of an SDF file for the configuration.

        Parameters
        ----------
        text : str
            The text of an SDF file

        properties : str = "all"
            Whether to include all properties or none

        xyz_mismatch : str = "error"
            If the SEAMM|XYZ|json| data item disagrees with the atom block: "error",
            "use property" or "use atom block". See from_OBMol.

        Returns
        -------
        (str, str)
            system name, configuration name
        """
        obConversion = ob.OBConversion()
        obConversion.SetInFormat("sdf")
        obMol = ob.OBMol()
        obConversion.ReadString(obMol, text)
        self._restore_text_values(obMol, text)

        sysname, confname = self.from_OBMol(
            obMol, properties=properties, xyz_mismatch=xyz_mismatch
        )

        if sysname is None and confname is None:
            # See if the system and configuration names are encoded in the tit
            title = obMol.GetTitle()
            if "SEAMM=" in title:
                for tmp in title.split("|"):
                    if "SEAMM=" in tmp and "/" in tmp:
                        sysname, confname = tmp.split("=", 1)[1].split("/")
                        sysname = sysname.strip()
                        confname = confname.strip()

        return sysname, confname

    @staticmethod
    def _restore_text_values(ob_mol, text):
        """Put back the leading and trailing spaces of SEAMM text properties.

        Open Babel strips the spaces from each line of a data item when it reads an
        SDF file, so text such as a MOPAC input line (' PM7 UHF') or an indented
        BibTeX entry would change on reading. The values are taken from the first
        record of the text instead, where they agree with Open Babel's apart from
        those spaces.
        """
        raw = {}
        lines = text.split("\n")
        n = len(lines)
        i = 0
        while i < n and not lines[i].startswith("M  END"):
            i += 1
        while i < n and not lines[i].startswith("$$$$"):
            line = lines[i]
            i += 1
            if line.startswith(">") and "<" in line and ">" in line[1:]:
                key = line[line.index("<") + 1 : line.rindex(">")]
                value = []
                while i < n and lines[i].rstrip("\r") != "":
                    if lines[i].startswith("$$$$"):
                        break
                    value.append(lines[i].rstrip("\r"))
                    i += 1
                raw[key] = "\n".join(value)

        for item in ob_mol.GetData():
            key = item.GetAttribute()
            if not (key.startswith("SEAMM|") and key in raw):
                continue
            if item.GetDataType() != ob.PairData:
                continue
            _, _type, _ = key[len("SEAMM|") :].rsplit("|", 2)
            if _type != "str":
                continue
            pair = ob.toPairData(item)
            value = raw[key]
            stripped = "\n".join(line.strip() for line in value.split("\n"))
            if value != pair.GetValue() and stripped == pair.GetValue().strip():
                pair.SetValue(value)

    def from_sdf(self, path, xyz_mismatch="error"):
        """Directly read an SDF file for the configuration.

        Parameters
        ----------
        path : pathlib.Path or str
            The path or name of the file to write.

        xyz_mismatch : str = "error"
            If the SEAMM|XYZ|json| data item disagrees with the atom block: "error",
            "use property" or "use atom block". See from_OBMol.

        Returns
        -------
        (str, str)
            system name, configuration name
        """
        path = Path(path)
        text = path.read_text()

        return self.from_sdf_text(text, xyz_mismatch=xyz_mismatch)

    def to_sdf_text(self, canonical=False):
        """Get the text of an SDF file for the configuration.

        Parameters
        ----------
        canonical : bool = False
            Write the canonical form, which depends only on the configuration: the
            second line of the header has a fixed program name and no date and time
            (OpenBabel writes the time of writing there), and the properties are
            sorted by name. Reading the text and writing it again then gives the
            same bytes. Bonds are written in order of their atoms, rather than in
            the order they were stored.

        Returns
        -------
        str
            The text of the SDF file
        """
        obMol = self.to_OBMol(properties="*", canonical=canonical)
        title = f"SEAMM={self.system.name}/{self.name}"
        obMol.SetTitle(title)

        obConversion = ob.OBConversion()
        obConversion.SetOutFormat("sdf")
        text = obConversion.WriteString(obMol)

        if canonical:
            text = self._canonical_sdf_header(text)

        return text

    @staticmethod
    def _canonical_sdf_header(text):
        """Replace the second line of a molfile header by a fixed one.

        The line is 'IIPPPPPPPPMMDDYYHHmmdd...': initials (2), program (8), date and
        time (10) and the dimensional code (2, e.g. '3D'). The canonical line keeps
        only the dimensional code: '  SEAMM   00000000003D'.
        """
        lines = text.split("\n", 2)
        if len(lines) < 3:
            return text
        dimension = lines[1][20:22]
        lines[1] = f"  {'SEAMM':8s}{'0' * 10}{dimension}".rstrip()
        return "\n".join(lines)

    def to_sdf(self, path, canonical=False):
        """Directly write an SDF file for the configuration.

        Parameters
        ----------
        path : pathlib.Path or str
            The path or name of the file to write.
        canonical : bool = False
            Write the canonical form; see ``to_sdf_text``.

        Returns
        -------
        str
            The text of the SDF file
        """
        text = self.to_sdf_text(canonical=canonical)

        path = Path(path)
        path.write_text(text)

        return text
