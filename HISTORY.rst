=======
History
=======
2027.1.1 -- The rotation of a cell set from lattice vectors
    * ``Cell.from_vectors()`` now returns the rotation that takes the vectors it is given
      to the standard orientation in which SEAMM keeps cells: a along x, and b in the xy
      plane. Code that reads Cartesian coordinates, forces, velocities or stresses along
      with the lattice vectors needs it to turn them in the same way; without it the
      atoms do not fit the cell. The Extended XYZ reader in Read Structure needs this for
      crystals whose cell is not in the standard orientation.
    * Left-handed lattice vectors are handled without changing the structure to its
      mirror image, and vectors that do not make a cell give a clear error.

2026.12.29 -- Bugfix: k-point grids for cells that are not orthogonal
    * The lengths of the reciprocal lattice vectors were wrong for cells with angles
      other than 90º, so the k-point grids that the VASP, DFTB+ and FHI-aims steps make
      from a grid spacing were too fine along some axes, too coarse along others, and
      could break the symmetry of the crystal. For example, hexagonal brucite with a
      spacing of 0.35 1/Å and odd grids got 7x9x5 instead of 7x7x5. Orthogonal cells,
      and grids given explicitly, were not affected.
    * ``Cell.reciprocal_vectors()`` now has the vectors a*, b* and c* as its rows, as
      ``Cell.vectors()`` does for a, b and c. They were the columns.

2026.12.19 -- Bugfix: RMSD of a system of many molecules used all the memory
    * The RMSD with symmetry (used after optimizations and minimizations by the
      LAMMPS, MOPAC, DFTB+, Psi4, TorchANI and QuickMin steps, and by Conformer
      Search) listed every way the structure maps onto itself. For a system of many
      identical molecules that is every swap of the molecules: RDKit keeps up to a
      million maps of all the atoms, so a box of 16,667 waters (50,001 atoms) took
      about 490 GB after a LAMMPS minimization and was killed. Symmetry is now used
      only for a single molecule; for several molecules the atoms are compared in
      order, which is exact for an optimization. The number of maps is also capped
      at about 40 million atoms x maps (~1 GB), and the atoms in order are used if
      they fit better than the maps listed. The 50,001-atom case now takes 0.02 s
      and ~200 MB.
    * Aligning the atoms in order is computed with numpy: RDKit's alignment crashed
      (stack overflow) for more than about 45,000 atoms.
    * The result of RMSD() says whether symmetry was used ("symmetry").

2026.12.16 -- Reference energies, forces and stress from one model; PDB elements
    * Bugfix: reading a PDB file took the element from columns 76-78 rather than
      77-78, so a segment identifier in column 76 became part of it: Packmol.jl's
      'X' gave 'X n' for nitrogen, and the Packmol step could not read back its
      boxes (jobs of 45,000-100,000 atoms). Without element columns, the element now
      comes from the atom name.
    * New ``configuration.properties.reference(model=None, energy=None)`` gives the
      properties to use as the reference energy, gradients and stress, always from
      the same code and model, so reference data (e.g. an extended XYZ file for
      training) never mixes models. The energy is the first kind stored of DfE0,
      enthalpy of formation, potential energy, E, total energy and energy; from
      several models, the one stored last. Statistics such as ', stderr' are never
      used. ``model`` and ``energy`` choose explicitly.
    * New ``configuration.properties.stored_order(names)`` and ``latest(names)``: the
      order in which properties were first stored for a configuration.

2026.12.4 -- SDF files: the SEAMM data items must agree with the atom block
    * Reading an SDF file (from_sdf, from_sdf_text, from_OBMol and from_RDKMol) now
      refuses a record whose ``SEAMM|XYZ|json|`` coordinates differ from its atom block
      by more than ``molsystem.XYZ_TOLERANCE`` (1e-3 Å), with SDFConsistencyError
      naming the record, the atom and the largest deviation. Before, the data item
      silently replaced the atom block, so a file whose atom block had been edited
      was read with its old structure (a job ran from the wrong geometry). Periodic
      records are compared modulo the lattice vectors. ``xyz_mismatch="use atom
      block"`` or ``"use property"`` explicitly chooses one.
    * A net charge that disagrees with the formal charges in the atom block, a spin
      multiplicity impossible for the number of electrons or for the radical
      electrons, or radical electrons that disagree with the atom block, give a
      warning; the SEAMM values are used as before. Only what the file states is
      compared: an ion without formal charges, or an atom with three or more radical
      electrons (which MDL files cannot hold), is not a mismatch.
    * The RDKit reader now also takes the radical electrons and the cell from their
      SEAMM data items, as the Open Babel reader does.
    * New ``molsystem.sdf_set_coordinates(text, coordinates, record=0)`` changes the
      coordinates of a record in the atom block and ``SEAMM|XYZ|json|`` together;
      use it rather than editing the atom block of a file written by SEAMM.
    * ``from_inchi`` now keeps its rotation to the standard orientation, which the
      stale coordinates had undone.
    * A molecule from to_OBMol or to_RDKMol whose atoms are then moved is refused by
      from_OBMol or from_RDKMol: delete its ``SEAMM|XYZ|json|`` first, or use
      coordinates_from_OBMol / coordinates_from_RDKMol.
    * Every SDF file of pm8-data (1,934) reads as before, with no warnings.

2026.12.2 -- Bugfix: neutral hypervalent halogens are written as neutral
    * ``to_smiles`` (through ``to_RDKMol``) wrote a neutral BrF3 as ``F[Br+](F)F``, charge
      +1, and likewise BrF5, ClF3, ClF5 and ClF2: RDKit allows Cl and Br only valence
      1, so the search for formal charges had no neutral choice for them. Unless
      another molecule in the same database had given every atom a formal_charge
      column, in which case the stored zeros were used, so the same molecule was
      written differently depending on its neighbours (halogen H4, ChemAI 6103 vs
      6106). The halogens and xenon now have their hypervalent valences in that search
      (``HYPERVALENT_VALENCES``: neutral 1/3/5/7, anions 0/2/4/6; Xe 0-8): FBr(F)F,
      FBr(F)(F)(F)F, FCl(F)F, FCl(F)(F)(F)F, FClF.
    * Checked on every record of pm8-data 2026.12.02 (2,251, with and without the
      formal_charge column): only those five species change, all to their correct
      charge; nothing else changes.

2026.11.23 -- A canonical form for SDF files, and text properties keep their spaces
    * ``to_sdf_text(canonical=True)`` (and ``to_sdf``) writes a form that depends only
      on the configuration, so reading the file and writing it again gives the same
      bytes. The second line of the header has a fixed program name and no time of
      writing, the properties are written sorted by name, and the bonds are passed to
      Open Babel sorted by their atoms (it chooses which bonds to draw as stereo wedges
      by their order). The default output is unchanged.
    * Text properties read from SDF files keep the leading and trailing spaces of each
      line. Open Babel strips them, which changed e.g. a MOPAC keyword line
      (' PM7 UHF') or an indented BibTeX entry on reading.

2026.11.22 --Bugfix: symmetry-aware RMSD no longer merges rotamers of acid groups
    * RMSD with symmetry used RDKit's default of treating the terminal atoms of
      conjugated groups as equivalent. Without hydrogens, the two O atoms of a COOH then
      look interchangeable, so two rotamers of an acid group seemed almost identical
      (0.10 Å instead of 0.95 Å for a pair of Ala-Ala conformers). Conformer Search
      dropped such rotamers as duplicates before optimizing them.
    * Only atoms equivalent by the molecule's graph are now swapped. RDKit's behaviour
      is available with the new option ``symmetrize_terminal_groups=True``.

2026.11.19.2 -- Bugfix: dative bonds turned around in SDF files, and unbalanced ionic charges
    * Open Babel perceived a stereocentre at a metal with four different-looking ligands
      (the Sn of SnPh4, the Pb of Ph3PbBr) and wrote a wedge from it, which turned that
      dative bond around in the SDF file (Sn -> C), so RDKit rejected the file. Open
      Babel's stereo perception is now off for structures with dative bonds; their 3D
      coordinates hold the stereochemistry.
    * With only alkali and alkaline-earth metals, the fixed +1 and +2 left the charges
      unbalanced when a ligand or molecule beside them took its preferred charge: Cs2O2
      kept a neutral O=O. The ligands and molecules now take the closed-shell charges
      that balance the net charge (the peroxide O2 2-), and failing that the metals give
      way (SrOH: Sr+ and OH-).

2026.11.19.1 -- Bond orders: radicals, lone-atom ligands, and Open Babel's own data
    * A molecule with no closed-shell Lewis structure, such as Ge2, GeC or Ge3, was
      given charge-separated forms ([Ge+][Ge-], [C+2][Ge-2]); it now keeps its single
      bonds with radical electrons where its atoms lack valence ([Ge][Ge]). Radicals
      such as the ethyl and vinyl radicals get their structures too (they were left
      alone), and a structure is the same whatever the spin multiplicity: triplet AsN
      is N#[As], not [N+]#[As-]. The radical electrons are stored with the atoms
      (``radical_electrons``) and kept in SMILES, RDKit molecules and SDF files.
    * The Lewis structure of a molecule that is the only one in a configuration keeps
      the configuration's charge: acetate declared neutral is the acetoxyl radical.
    * In metal complexes a lone atom bonded to a metal is the anion of its default
      valence (H-, N3-, C4-, Si4-); hydrides were H+ before, and carbides and nitrides
      uncharged. Alkali and alkaline-earth metals bonded in a complex take +1 and +2
      before the other metals share the rest of the charge (NaZrF5 is Na+ and Zr4+).
    * Reading a structure no longer stores Open Babel's own data (SSSR, LSSR,
      StereoData, "MOL Chiral Flag", "OpenBabel Symmetry Classes") as properties.

2026.11.19 -- Metal complexes: dative bonds that keep their direction, ionic + dative bond orders
    * Dative bonds (bond order 9, MDL's bond type 9) lost their direction: bonds are
      stored with the lower atom index first, so a CO's C -> Fe bond was written back
      as Fe -> C, which RDKit rejects, and converting to RDKit failed outright. A dative
      bond whose donor is the second atom is now stored as bond order 10, and SDF and
      MDL files, Open Babel and RDKit all get the donor first;
      ``molsystem.dative_donor_acceptor()`` gives the donor and acceptor.
    * ``assign_bond_orders()`` now handles metal complexes, ionic + dative: every
      metal-ligand bond is a dative bond from the donor to the metal, each ligand has
      its closed-shell Lewis structure with the least charge separation (CO neutral,
      Cp-, Cl-, acetate, NMe2-), metal-metal bonds are single bonds, and the metals
      carry the rest of the net charge. Open-shell complexes are handled too, with the
      unpaired electrons on the metals; RDKit keeps the stored formal charges of a
      complex rather than putting radicals on its ligands.
    * ``perceive_bonds()`` has a wider tolerance for bonds to metals
      (``metal_tolerance``, 1.3), so the bonds to Cp, arene and diene ligands are found,
      and it does not bond a metal to the central atom of a four-membered chelate ring,
      e.g. the C of a kappa-2 acetate.

2026.10.31 -- Bond orders for perceived bonds
    * New ``assign_bond_orders()`` gives the bonds that ``perceive_bonds()`` finds
      their bond orders, and the atoms their formal charges, molecule by molecule with
      RDKit's DetermineBondOrders. Perceived bonds are single bonds, so a SMILES of a
      structure read from an extended XYZ file read ethylene as ``[CH2+][CH2-]`` and
      acetone as ``C[C+](C)[O-]``, and the Thermochemistry step built the wrong CBH
      fragments from them. Ions such as Li+ are recognized; hypervalent molecules such
      as PF6-, which RDKit cannot handle, keep their single bonds. Radicals and periodic
      configurations are left alone.

2026.10.28 -- Bugfix: SMILES of radicals and ions
    * The SMILES and RDKit molecules of radicals came out as anions -- the ethyl radical
      as [CH2-]C, the methoxy radical as C[O-] -- and of some cations as anions too
      ([CH3+] as [CH3-]). Hypervalent atoms got charges they do not have: sulfuric acid
      became O=[S+4](=O)(O)O and DMSO C[S+2](C)=O, and pyridinium lost its aromaticity.
      The charges and unpaired electrons of the configuration are now carried into
      RDKit: the atoms' formal charges when they add up to the configuration's charge,
      and otherwise charges and radical electrons that match the charge and spin
      multiplicity, so that [CH2]C, [CH2+]C and [CH2-]C all come back as written, as do
      nitro groups, zwitterions, aromatic ions and radicals, and PF6-.
    * RDKit no longer adds hydrogens to atoms short of their valence, since SEAMM's
      hydrogens are all explicit.
    * PF6-, SF6 and other centres with identical ligands no longer get an octahedral
      stereo label in isomeric SMILES (F[P@OH26-](F)(F)(F)(F)F).
    * A structure that RDKit cannot represent, such as CH4+, still gives a SMILES rather
      than an error, and the spin multiplicity stored in an RDKit molecule is read back.

2026.10.24 -- Bugfix: parallel loops are slow to start on slow disks
    * Setting up each iteration of a parallel Loop took about 6 seconds on a job
      directory where writes to disk are slow (ChemAI's /D3), so a 161-iteration loop
      spent 16 minutes before starting any calculation. The iteration's copy of the
      database was written in about 70 separate commits; it is now one, taking 0.1-0.2
      seconds.
    * The baseline copy each iteration is compared against when its results are merged
      is now forced to disk before the iteration is used, so that a crash or reboot
      cannot leave a damaged baseline that a restarted job would trust.

2026.10.22 -- Bugfix: sensible geometries for hypervalent and metal centres from SMILES
    * RDKit and Open Babel embedded centres with five or more electron pairs badly:
      PF6- from 'F[P-](F)(F)(F)(F)F' had fluorines 0.3-1.2 Å apart, which stopped an MD
      run at its first step. The ligands of such centres -- main-group atoms with a
      steric number of 5-7 (PF6-, SF6, SiF6 2-, AsF6-, SF4, XeF4, ...) and transition
      metals -- are now placed on the VSEPR polyhedron, with the lone pairs where VSEPR
      puts them, at standard bond lengths, and larger ligands are turned to keep clear
      of each other. Centres with four pairs (BF4-, ClO4-) are left as they were. The
      structure is checked afterwards, and an error raised rather than a broken
      structure returned.
    * When RDKit refuses the valences of a SMILES (AsF6-) or cannot embed it (some
      metal complexes), Open Babel now builds the structure, with a warning, instead
      of the step failing.

2026.10.21.1 -- Bugfix: the fragments of a SMILES no longer overlap
    * A structure made from a SMILES of several fragments, such as '[Na+].O' or 'O.O',
      had them on top of each other: RDKit and Open Babel place each fragment at the
      origin (Na 0.38 Å from O). The fragments are now placed side by side, at least
      3 Å apart, as a start for an optimization.

2026.10.21 -- Bugfix: formal charges from RDKit are kept
    * A structure made from SMILES with RDKit (the default) kept its total charge but
      not the formal charges of its atoms, as one made with Open Babel does. They are
      now kept in the atoms' "formal_charge" attribute.

2026.10.20 -- Bugfix: SDF files with results from LAMMPS could not be read back
    * A structure written to an SDF file stores each property as
      'SEAMM|<name>|<type>|<units>'. A property whose name holds '|' from its model
      chemistry, such as 'density#LAMMPS#LAMMPS:MD|FF@oplsaa+', could not be read
      back ("too many values to unpack"), so the structure of any system simulated
      with LAMMPS failed to load. The type and units are now taken from the end.

2026.10.18 -- Bugfix: atomic weights from mendeleev, in one table
    * For the elements whose weight varies in nature, the atomic weights were the
      midpoints of CIAAW's intervals rather than the conventional values: Li 6.9675
      instead of 6.94 (+0.4%), Ar 39.8775 instead of 39.948 (-0.18%), and B, S, C, O,
      Mg, Cl and Tl by 0.03% or less. The atomic weights now come from mendeleev: the
      standard atomic weights at full precision (F 18.998403163 rather than 18.998), the
      conventional values for those elements, and for elements with no standard atomic
      weight the mass of the representative isotope (Ra-226 226.025408186). Masses and
      densities change slightly, by up to 0.01% for most elements; 1000 argon atoms in
      47597 Å^3 now have a density of 1.3937 g/mL, not 1.3912.
    * molsystem.elements now uses seamm_util's table (seamm-util 2026.10.18) instead of
      its own copy; its lookups (masses, to_symbols, symbol_to_mass, ...) are unchanged.

2026.10.17 -- Bugfix: parallel loops over one structure failed on identical changes
    * Iterations of a parallel loop that changed a structure in the same way -- for
      example by reading its spin multiplicity before it was set, which stores the
      default -- were reported as two iterations changing the same configuration,
      stopping the job after all the iterations had run. A change the job already has
      from an earlier iteration is no longer a conflict; different changes still are.

2026.10.10 -- Bugfix: clearing the atoms or bonds of one configuration cleared all
    * ``configuration.atoms.clear()`` and ``configuration.bonds.clear()`` deleted the
      atoms or bonds of every configuration in the database, not just this one's.
      They now delete only those of the configuration. Clearing a subset's bonds
      raises NotImplementedError, as adding them does.
    * Requires Python 3.12 or later.

2026.10.6.1 -- Bugfix: an empty periodic configuration can be made non-periodic
    * Setting ``periodicity = 0`` on a periodic configuration with no atoms failed in the
      coordinate conversion; the cell's ``to_fractionals`` and ``to_cartesians`` now
      convert an empty list of coordinates to an empty one (#121).

2026.10.6 -- Bugfix: lowering the symmetry of structures with bonds
    * ``Configuration.lower_symmetry()`` failed for any structure with bonds: the bonds
      name atoms by id, but they were looked up by position. The P1 bonds now come from
      the symmetry's expansion, each with its asymmetric bond's order, so bonds across a
      symmetry operation are kept too.
    * ``lower_symmetry(other=...)``, which fills a configuration from another one, put
      the new atoms' coordinates on the other configuration, leaving the new one's
      atoms without coordinates, and in a Cartesian configuration took the fractional
      coordinates as Cartesian.

2026.10.5 -- Snapshots and merges for parallel loops
    * ``molsystem.snapshot`` supports loops that run their iterations in parallel
      (loop_step 2026.10.5): ``snapshot`` writes, from the committed state of a job's
      database, the structures an iteration works on -- with their ids and their
      systems' default configurations -- and all the tables, or a copy of the whole
      database; ``merge`` brings back what the iteration did, in iteration order: new
      structures (with new ids), changed structures and configurations, properties,
      appended table rows, changed cells, new tables and columns. Two iterations
      changing the same thing (a table cell, a structure or its atoms' coordinates)
      raise ``MergeConflict``, unless the later may win.
    * Bugfix: ``System.copy_configuration`` copied the new configuration's data rather
      than the previous configuration's.
2026.10.4 -- A step as one transaction; the same structure from the same SMILES
    * ``SystemDB(deferred_commit=True)`` defers the many commits molsystem makes until
      ``commit_transaction()`` (``rollback_transaction()`` abandons them), so a
      flowchart step's writes are saved together or not at all. SEAMM's flowchart
      evaluator uses this to checkpoint flowcharts (seamm 2026.10.4). A transaction is
      kept open while deferring, so even a step that starts by creating a table is
      covered. The default is unchanged.
    * ``with configuration:`` and the other backup-and-restore blocks restore
      correctly inside such a transaction, and deleting a column no longer commits it.
    * Building a structure from SMILES with RDKit (the default) gives the same
      structure every time for the same SMILES. Before, each call in a process gave a
      different conformer, depending on what had been built before, so a resumed job
      or a parallel loop iteration built other structures than an uninterrupted run.
      **The conformers built from SMILES differ from those of earlier releases.**

2026.10.3 -- Tables in the database
    * SEAMM's flowchart tables can now be stored in the job's database:
      ``SystemDB.user_tables`` holds named tables with declared column types and
      defaults, an optional index column and a current row. Values are stored exactly
      as written and read back by the declared type; ``to_dataframe()`` gives a pandas
      copy. See "User tables" in the user guide.
    * A registry (``_tables``) and a change journal (``_table_changes``) are kept
      beside the tables; row ids are never reused.
    * A database opened read-only can be read, but creating or changing a table raises
      ``PermissionError`` with a clear message.
    * Bugfix: a string column default containing a quote (``'``) no longer breaks
      ``add_attribute``.

2026.9.25 -- Bugfix: Open Babel is now a declared dependency
    * ``pip install molsystem`` did not install Open Babel, so molsystem failed to
      import outside a conda environment (whose recipe supplied it). Open Babel has
      had official PyPI wheels for every current platform since 3.2.1, so it is now
      an ordinary requirement.
    * A request that PubChem refuses (throttled, blocked or down) now raises
      ``PubChemUnavailableError`` rather than being reported as "not found", and
      the test-suite skips, rather than fails, the PubChem tests in that case.

2026.9.20 -- Bugfix: spurious radicals and misplaced charges in structure files
    * Every SDF written from a closed-shell structure carried a spurious radical flag
      on its first atom -- ``RAD=1`` in V3000 files, ``M  RAD`` in V2000 -- because the
      molecular spin multiplicity was being written as an atomic property of that atom,
      where Open Babel reads 1 as a singlet carbene rather than a closed shell. The
      molecular charge and multiplicity are now only written as molecular quantities,
      which is how they are read back.
    * For the same reason, a charged structure had its entire net charge written as a
      formal charge on its first atom, wherever the charge actually belonged, which
      distorted the valence, the hydrogen count and the SMILES on reading the file
      back. The real per-atom formal charges are now written instead, so they survive
      a round trip through a structure file.
    * A property with no units, such as a statistical inefficiency, lost its units on
      being read from a structure file: it came back with the units undefined rather
      than empty. A step storing a new value for such a property then tried to convert
      between the two and failed, warning that it could not save the property, or in
      the case of a vector property stopping the job altogether.

2026.9.18 -- Bugfix: pip metadata was missing several dependencies
    * ``pip install molsystem`` did not install ``seekpath``, ``spglib``, ``requests``,
      ``seamm-util``, ``pubchempy`` or ``rdkit``, all of which molsystem imports, so it
      failed to import outside a conda-forge environment (which supplied them through
      the conda recipe). The install requirements now mirror the conda recipe, except
      ``openbabel``, which has no usable PyPI wheels and still needs conda-forge.

2026.9.17.1 -- Bugfix: perceive_bonds failed with "No module named 'mendeleev'"
    * ``perceive_bonds()`` (added in 2026.9.17) uses ``mendeleev`` for the covalent
      radii and ``scipy`` for the neighbour search, but neither was declared as a
      dependency, so a pip-installed molsystem raised ``ModuleNotFoundError`` on the
      first call. Both are now install requirements (and in the conda recipe).

2026.9.17 -- Added bond perception from the geometry
    * Added ``perceive_bonds()`` to configurations, which finds the bonds from the
      atomic positions and adds them, for structures read from formats that carry
      no bonds such as extended XYZ trajectory frames. Atoms are bonded when closer
      than a tolerance (default 1.2) times the sum of their covalent radii; hydrogen
      is limited to one bond (the shortest); and alkali and alkaline-earth metals
      are treated as ions and left unbonded unless requested. In periodic
      configurations every image within reach is considered and bonds carry their
      cell offsets, so molecules straddling the cell boundary and covalent crystals
      (e.g. diamond in any cell setting) are bonded correctly; any cell shape is
      handled.
    * The method is designed to grow: ``method="covalent radii"`` is the first;
      others such as a Voronoi tessellation can be added behind the same call.
    * Internal: the test of Open Babel's format list now ignores formats that depend
      on how Open Babel was built (the XML family, Chemical JSON, KET), which changed
      in a recent conda-forge build.

2026.6.29 -- Added geometric transforms and combining of configurations
    * Added rigid-body transforms for a (molecular) configuration: the center of mass
      or geometric centroid, and in-place translate, rotate (about the center of mass,
      centroid, origin, or an explicit point), and a general affine transform. Helpers
      are provided to build rotation matrices from an axis and angle, from a quaternion,
      or as a uniformly random orientation.
    * Added a method to combine two or more configurations into a new system -- for
      example assembling a dimer or larger cluster from separate molecules -- optionally
      rotating and displacing each molecule into place as it is added. Combining always
      makes a new system, so further configurations added to it are conformers with the
      same atoms and bonds.
    * These operations are supported for molecular (non-periodic) systems.

2026.2.25 -- Bugfix: Fixed issues getting atoms and bonds for subsets.
    * Also replaced deprecated pkg_index module with the importlib module.
      
2026.1.28 -- Bugfix: Ensured molecules are in the cell for PDB files.
    * The code previously allowed molecules in PDB files to be outside the periodic
      cell. It is not clear if this is a problem, but e.g. Packmol seems to assume that
      they are in the cell.
      
2025.12.21 -- Bugfix: Fixed errors writing PDB files
    * No cell information (CRYST1) line was written for periodic systems.
    * The code to write a PDB file did not enforce using Cartesian coordinates, which
      caused problems with periodic systems.
      
2025.9.4 -- Bugfixes: periodic cells and bonds
    * Fixed an error reading periodic CIF files that have symmetry
    * Corrected an error lowering the periodicity of a configuration from periodic to
      molecular. The coordinates are now automatically converted from fractionals to
      Cartesians
    * Protected against an error using RDKit if a bond order was zero.

2025.8.12 -- Bugfix: fixed error with duplicate property values
    * Fixed a bug where if a property value was put in the database more than once, it
      created multiple entries rather than updating the original value. This led to
      e.g. bad property values in SDF files.
    * Added the 'spin_state' property to Configurations, which returns the spin
      state, e.g. singlet, triplet,  corresponding to the spin multiplicity.

2025.8.5 -- Bugfix: Ensure that the name of systems and configurations is a string.
    * The name of a system or configuration could be None, not a string, which then
      caused problems in other parts of the code. Now, if there is no name, it is
      returned as an empty string.

2025.5.19 -- Enhancements to SMILES and added PubChem standardization
    * Added special handling for the valency of boron ions to handle compounds like BH4-,
      which have a negative charge because boron only has 3 valence electrons.
    * Added ability to use PubChem to standardize a molecule.
      
2025.5.14 -- Enhanced handling of RDKit conformers
    * Added the ability to translate a given conformer from a RDKit molecule to a SEAMM
      configuration.
    * Added a function to provide the correct citations for RDKit and OpenBabel
      
2025.5.8 -- Release error
    * Fixed an issue in the release due to a formatting error in this file.
      
2025.5.7.1 -- Bugfix: Error aligning molecules in certain cases.
    * Fixed an error that caused a crash in certain cases when aligning molecules.
      
2025.5.7 -- Bugfix: accidentally deleting atoms in configurations
    * Fixed an issue where atoms in a configuration were being deleted due to improper
      handling of shared atoms when updating coordinates from an RDKMol object. The code
      now updates the coordinates directly without recreating the atoms, ensuring that
      configurations retain their atoms as expected. This change prevents unintended
      data loss and ensures consistency when working with shared atoms across multiple
      configurations.
      
2025.4.1 -- Enhancement to OpenBabel/SDF to handle periodic systems
    * Enhanced the OpenBabel molecule interface to handle periodic systems better, which
      in turn supports using SDF files for periodic systems using SEAMM-specific
      customization. The coordinates are always stored as Cartesians, and the cell
      information is added as a property, and used when reading periodic systems written
      by SEAMM.
    * Added code to the RDKit interface to allow setting/getting just the coordinates
      to/from a RDKit Molecule object. This is in analogy to the implementation in
      OpenBabel.
    * Added code to truncate near zero coordinates and cell parameters (< 1.0e-6) to make
      coordinates and the cell parameters easier to read.
      
2025.3.16 -- Bugfix: Error if system of configuration name is None
    * This fixes an error in toRDKMol and toOBMol when the system or configuration name
      is None.
      
2025.3.4 -- Generalized the alignment/RMSD code
    * Generalized the alignment/RMSD code to make it easier to do berofe and after
      comparisons in optimizations and similar applications.
    * Fixed a bug in the handling of spacegroup names. The full inetrnational symbols
      with added setting information were not properly recognized.
      
2025.2.23 -- Bugfix in SMILES and enhancements to SMILES and SDF files
    * Fixed bug in isomeric SMILES and generally improved the handling of SMILES using
      RDKit.
    * Improved error checking for types when saving properties to the database.
    * Added control of properties when going to/from RDKit and OpenBabel.
	
2025.1.14 -- Bugfix: error reading JSON properties from SDF files
    * JSON properties were read as strings, not as JSON objects. This is fixed.
      
2025.1.3 -- Enhanced coordinate precision in SDF files
    * The full precision coordinates are added as a property to the SDF file. If the
      full-precision coordinates are aavailable they are used when reading the SDF file.
      
2024.12.14 -- Bugfix: yet more issues with property handling
    * This release ensures that types of properties are correctly handled when reading
      SDF files.

2024.12.14 -- Bugfix: more issues with property handling.
    * The types of properties were not kept when using Open Babel or RDKit, so when
      properties were reread from an SDF file the JSON properties were converted into
      strings, causing various errors. This is fixed.
      
2024.12.11 -- Bugfix: Properties in SDF files
    * Transferring properties to the Open Babel and RDKit molecules was incorrect after
      recent changes to the handling of properties. This fixes the problem, and now SDF
      files have the properties correctly.
      
2024.12.7 -- Significant internal enhancement to property handling.
    * An internal change, allowing listing and getting properties with wildcards,
      working with multiple values at once. This is a significant change, but should
      not affect the user interface. Also consolidated the property handling code for
      configurations vs systems.
      
2024.11.27.1 -- Added support for charge in chemical formulae
    * Added support for charge in chemical formulae, e.g. [H2 O]+.

2024.11.27 -- Bugfix: error with charge and multiplicity
    * The charge and multiplicity of the system were not correctly set when creating a
      system from a SMILES string using RDKit. More generally, the charge and
      multiplicity were not correctly set from an RDKit molecule unless explicitly given
      in the properties.
    
2024.11.23 -- Bugfix: error if OpenEye not available
    * Fixed an issue with the import of OpenEye that caused an error if OpenEye was not
      available.
      
2024.11.21.1 -- Versions of openbabel, openeye, and rdkit
    * Added functions to get the versions of openbabel, openeye, and rdkit that are
      installed.
      
2024.11.21 -- Added access to OpenEye mols and SMILES
    * Added the ability to create a system from an OpenEye molecule and vice versa.
      This gives access to the OpenEye toolkit for generating conformers, etc.
    * Added the ability to create a system from a SMILES string and create the SMILES
      string from a system using OpenEye.
      
2024.11.12 -- Added units to properties in Openbabel molecules
    * Any properties on the system and configuration are optionally added to the
      Openbabel Molecule object for e.g. writing to an SDF file. This adds the units of
      the properties explicitly
      
2024.10.1 -- Bugfix: Incorrect coordinates from PubChem
    * Fixed bug where the coordinates from PubChem were accidentally the 2-D rather than
      3-D coordinates.

2024.8.17 -- Bugfix: current configuration not updated properly
    * Existing instances of systems did not correctly update when the default
      configuration was changed. This is release fixes the problem.
      
2024.8.5 -- Bugfix: creating H2 from SMILES failed
    * Fixed bug where creating molecules consisting of just hydrogen failed because
      RDKit by default ignores all hydrogens when reorienting the molecule.

2024.6.21 -- Switching default for SMILES to RDKit rather than OpenBabel
    * RDKit seems more robust, and also the atom typing uses RDkit, so compatibility is
      important.
      
2024.5.8 -- Added more control over RDKit and OpenBabel creating systems
    * Added control to from_RDKMol and from_OBMol to allow selectively updating
      the atoms, coordinates, and bonds
      
2024.5.6 -- Rotated molecule from SMILES, InChI, or InChIKey to standard orientation
    * Molecules created from line notation are created in an random orientation. This
      enhancement rotates them to the standard orientation, which will look nice for
      small, symmetric molecules.
      
2024.5.5 -- Bugfix: bonds in RDKit
    * There was an indexing bug translating bonds back from RDKit to SEAMM. The famous
      0/1 problem!
      
2024.4.6 -- Added gradients
    * Added gradient on atoms as a separate table alongside atoms, so they take no space
      unless actually used.
      
2024.3.13 -- Handle uppercase X, Y, Z in strings for symmetry operators
    * the Crystallographic Open Database CIF files seems to use upper case X, Y, Z in
      explicit symmetry operators. These need to be lowercased in the code.

2023.12.5 -- Bugfixes for symmetry
    * Fixed issue #72, where symmetry was not correctly handled for trigonal and
      hexagonal cells where atoms had coordinates of 1/3 or 2/3.

2023.11.19 -- Bugfixes in symmetry and CIF files
    * Reading CIF files could fail if the symmetry operators were given
    * The symmetry handling did not recognize hexagonal spacegroups without :H. Changed
      so if the hexagonal group name has neither :H or :R, the hexagonal setting is
      assumed.
    * When finding the spacegroup from the symmetry operators, hard-coded to the P1 case
      to avoid what seems like a bug in spglib.
    * Enhanced to use the full International Tables HM name for spacegroups, translating
      the input to that standard name.
      
2023.11.5 -- Bugfix and improved symmetry handling
    * Fixed bug with symmetry operators containing blanks, e.g. 'x, y, z' rather than
      'x,y,z'
    * Added handling of symmetry when get properties of atoms
    * Added method to lower symmetry to P1/C1

2023.10.30 -- Support for InChI improved, RMSD and PubChem added...
    * Adds support for aligning structures and calculating RMSD
    * Adds support for working directly with PubChem to get structures, IUPAC names,
      etc.
    * Improves support for InChI, working around issues in both OpenBabel and RDKit.
    * Added substantial new functionality for spacegroups and primitive cell handling,
      but still not complete.

2023.9.20 -- Better support for primitive cells and spacegroups
    * Added getting the spacegroup from the symmetry operators
    * Fixed updating the coordinates from the primitive cell

2023.9.5 -- Support for velocities of atoms.

2023.8.30 -- Support for spacegroup symmetry.

2023.8.27 -- Bugfix: writing SDF did not handle charge and multiplicity.

2023.7.30 -- Improved handling of properties
    * Added ability to get lists of systems or configurations filtered by name
    * Improved handling of properties on just a system, not configuration
    * Added ability to filter properties retrieved
    * Improved handling of properties when creating OpenBabel OB_MOL object
      
2023.7.26 -- Bugfix: error in QCSchema bonds; enhancement: RDKit
    * Fixed bug in the bond indices in QCSchema
    * Added ability to use RDKit for SMILES and InChI

2023.7.18.1 -- Added support for creating structures from InChIKeys
    * Uses PubChem to translate the InChiKey to InChI.
       
2023.7.18 -- Added support for InChI and InChIKeys

2023.7.9 -- Added JSON properties
    * Added properties stored as JSON, which allows, vectors, tensors, etc.
      
2023.4.6 -- Enhancements for CIF files
    * Handle uncertainties in CIF files expressed as '(x)' at end of value.

2023.3.30 -- Enhancements to QCSchema support
    * Improved naming of molecule in QCSchema
    * Added creation of configurations from QCSchema objects.

2023.2.13 -- Fixed issue with valence in RDkit for cations like NH4+

2022.11.20 -- Added a method to copy a configuration.
  Added a new method to the `system` class, `copy_configuration`, that creates a copy of
  the configuration using the same atomset and bonset, but new coordinates and cell so
  that any changes to coordinates and cell are not shared between the configurations. By
  default it copies the current configuration.

2022.11.18 -- Fixed bug with handling for Open Babel
  The total charge and multiplicity were not correctly set when creating an Open Babel
  molecule.

2022.11.3 -- Add handling of strain and improved handling of properties
  Added methods for straining the unit cell, and also straining a configuration,
  correctly handling the coordinates for an affine transformation. In the future will
  add e.g. affine transformation of the centers of molecules, which is useful for
  molecular fluids.

  Added the system for properties, in addition to the configuration. This allows system
  properties that are not associated with a particular configuration, which is often
  appropriate for experimental results. It also makes it much easier to search for
  systems where any configuration has a particular property.

2022.10.26 -- Improved database write performance.
  Switched to write-ahead mode and tweaked memory settings. This gives a large
  performance improvement (10x or more) for large database (~1 GB).
