# -*- coding: utf-8 -*-

"""Property methods for configurations."""

import logging
import pprint  # noqa: F401

logger = logging.getLogger(__name__)

#: The kinds of energy used as reference energies, in order of preference
REFERENCE_ENERGIES = (
    "DfE0",
    "enthalpy of formation",
    "potential energy",
    "E",
    "total energy",
    "energy",
)


def split_property_name(name):
    """The kind of a property and its code and model: 'total energy#ORCA#HF' gives
    ('total energy', 'ORCA#HF'); a name without '#' gives (name, '')."""
    kind, _, model = name.partition("#")
    return kind, model


class _ConfigurationProperties(object):
    """A class for handling the properties of a configuration in the star schema."""

    def __init__(self, configuration):
        self._configuration = configuration
        self._cid = configuration.id
        self._properties = None

    @property
    def configuration(self):
        """The configuration these properties are connected with."""
        return self._configuration

    @property
    def properties(self):
        """The general properties object."""
        if self._properties is None:
            self._properties = self.configuration.system_db.properties
        return self._properties

    @property
    def standard_properties(self):
        """A thin wrapper of the _Properties method."""
        return self.properties.standard_properties()

    def add(self, name, _type="float", units=None, description="", noerror=False):
        """A thin wrapper of the _Properties method."""
        return self.properties.add(
            name, _type=_type, units=units, description=description, noerror=noerror
        )

    def description(self, _property):
        """The description of a property

        Parameters
        ----------
        _property : int or str
            The id or name of the property.

        Returns
        -------
        str
            The description of the property.
        """
        return self.properties.description(_property)

    def exists(self, name):
        """A thin wrapper of the _Properties method."""
        return self.properties.exists(name)

    def get(
        self,
        pattern="*",
        match="glob",
        include_system_properties=False,
        types=["float", "int", "str", "json"],
    ):
        """Get the property value(s)

        Parameters
        ----------
        pattern : str = "*"
            The pattern of the property.
        match : str="glob"
            Whether to use exact, glob, or 'like' matching.
        include_system_properties : bool=False
            For a configuration, whether to include properties that are on the system.
        types : [str] = ["float", "int", "str", "json"]
            The type of results to return.

        Returns
        -------
        {str: {str: value}}
            The matching property values.
        """
        return self.properties.get(
            self._cid,
            pattern=pattern,
            match=match,
            include_system_properties=include_system_properties,
            types=types,
        )

    def id(self, name):
        """The id for a property

        Parameters
        ----------
        name : str
            The name of the property.

        Returns
        -------
        int
            The database id for the property.
        """
        return self.properties.id(name)

    def known_properties(self):
        """List the known properties."""
        return self.properties.known_properties()

    def list(
        self,
        pattern="*",
        match="glob",
        include_system_properties=False,
        as_ids=False,
        types=["float", "int", "str", "json"],
    ):
        """Get the list of matching properties for the configuration.

        Parameters
        ----------
        pattern : str = "*"
            The pattern of the property.
        match : str="glob"
            Whether to use exact, glob, or 'like' matching.
        include_system_properties : bool=False
            Whether to include properties that are on the system, not any configuration
        as_ids : bool=False
            Whether to return the ids rather than names
        types : [str] = ["float", "int", "str", "json"]
            The type of results to return.

        Returns
        -------
        [str] or [int]
            The matching properties.
        """
        return self.properties.list(
            self._cid,
            is_system=False,
            pattern=pattern,
            match=match,
            include_system_properties=include_system_properties,
            as_ids=as_ids,
            types=types,
        )

    def stored_order(self, names):
        """The order in which properties were first stored for this configuration.

        Parameters
        ----------
        names : [str]
            The names of the properties.

        Returns
        -------
        {str: (str, int)}
            For each name stored for this configuration, the type of its value and
            the id of its row. Ids increase in the order the values were first
            stored, within a type. A value stored again replaces the old one in
            place, so keeps its id.
        """
        names = list(names)
        result = {}
        if len(names) == 0:
            return result
        marks = ", ".join("?" * len(names))
        for _type in ("float", "int", "str", "json"):
            sql = (
                f"SELECT property.name, MAX({_type}_data.id)"
                f"  FROM {_type}_data, property"
                f" WHERE {_type}_data.property = property.id"
                f"   AND {_type}_data.configuration = ?"
                f"   AND property.name IN ({marks})"
                " GROUP BY property.name"
            )
            for name, _id in self.properties.db.execute(sql, [self._cid, *names]):
                result[name] = (_type, _id)
        return result

    def latest(self, names):
        """Of these properties, the one first stored last for this configuration.

        See :meth:`stored_order`. Values of different types cannot be ordered, so
        the latest of the type stored last of all is given.

        Returns
        -------
        str or None
            The name, or None if none of them is stored.
        """
        order = self.stored_order(names)
        if len(order) == 0:
            return None
        return max(order, key=lambda name: order[name][1])

    def reference(self, model=None, energy=None):
        """The properties to use as the reference energy, forces and stress.

        The energy, gradients and stress always come from the same code and model,
        so that reference data never mixes models. The energy is the first kind in
        :data:`REFERENCE_ENERGIES` that the configuration has; if it has that kind
        from several models, the one first stored last (:meth:`latest`).

        Statistics stored with a quantity averaged over a trajectory, such as
        'potential energy, stderr#LAMMPS#...', are never used.

        Parameters
        ----------
        model : str, optional
            Use only this code and model, the part of a property's name after the
            first '#', e.g. 'ORCA#DFT@B3LYP/def2-SVP'; or the model alone, e.g.
            'DFT@B3LYP/def2-SVP'. By default, the latest model.
        energy : str, optional
            Use only this kind of energy, e.g. 'total energy'. By default the
            first of :data:`REFERENCE_ENERGIES` that is stored.

        Returns
        -------
        dict
            "energy", "gradients" and "stress": the property names, or None.
            "energy kind": e.g. "total energy", or None. "model": the code and model
            of the properties, or None if none matched. "models": the codes and
            models with an energy of the chosen kind, to say what the choice was
            among.
        """
        result = {
            "energy": None,
            "energy kind": None,
            "gradients": None,
            "stress": None,
            "model": None,
            "models": [],
        }

        def matches(suffix):
            if model is None:
                return True
            return suffix == model or suffix.endswith("#" + model)

        by_kind = {}
        for name in self.list("*"):
            kind, suffix = split_property_name(name)
            if "," in kind or not matches(suffix):
                continue
            by_kind.setdefault(kind, []).append(name)

        kinds = REFERENCE_ENERGIES if energy is None else (energy,)
        for kind in kinds:
            names = by_kind.get(kind, [])
            if len(names) > 0:
                name = self.latest(names)
                result["energy"] = name
                result["energy kind"] = kind
                result["model"] = split_property_name(name)[1]
                result["models"] = sorted(split_property_name(n)[1] for n in names)
                break

        if result["energy"] is None:
            # No energy: the latest gradients, if any, set the model
            names = by_kind.get("gradients", [])
            if len(names) > 0:
                result["model"] = split_property_name(self.latest(names))[1]

        if result["model"] is not None:
            for kind in ("gradients", "stress"):
                for name in by_kind.get(kind, []):
                    if split_property_name(name)[1] == result["model"]:
                        result[kind] = name
                        break
        return result

    def metadata(self, _property):
        """The metadata for a property

        Parameters
        ----------
        _property : int or str
            The id or name of the property.

        Returns
        -------
        str, str, str, str
            The name, type, units, and description of the property
        """
        return self.properties.metadata(_property)

    def name(self, pid):
        """The name of a property

        Parameters
        ----------
        pid : int
            The id of the property.

        Returns
        -------
        str
            The name of the property.
        """
        return self.property.name(pid)

    def property_id(self, name):
        "Obsolete routine kept for compatibility"
        return self.id(name)

    def property_name(self, pid):
        "Obsolete routine kept for compatibility"
        return self.name(pid)

    def property_type(self, _property):
        "Obsolete routine kept for compatibility"
        return self.type(_property)

    def put(self, _property, value):
        """Store the given property value for this configuration.

        Parameters
        ----------
        _property : int or str
            The id or name of the property.
        value : int, float, or str
            The value to store.
        """
        self.properties.put(self._cid, _property, value)

    def type(self, _property):
        """The type of a property

        Parameters
        ----------
        _property : int or str
            The id or name of the property.

        Returns
        -------
        str
            The type of the property.
        """
        return self.properties.type(_property)

    def units(self, _property):
        """The unit string of a property

        Parameters
        ----------
        _property : int or str
            The id or name of the property.

        Returns
        -------
        str
            The units string for the property.
        """
        return self.properties.units(_property)
