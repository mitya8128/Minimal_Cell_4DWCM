"""
Cell configuration for the 4DWCM.

One TOML file describes the cell: genome, gene roles, data tables, geometry,
the exchange schedule between solvers and the membrane model. All of this used
to be hardcoded in .py files, so running another cell meant editing the code.

The model code reads values through cellconfig.get(). The main script picks the
file with cellconfig.activate(path, head_directory); without an explicit call
cells/syn3A/cell.toml is used, so the default behaviour is unchanged.

Checking a configuration (what is there and what is missing):

    python3 cellconfig.py --config cells/syn3A/cell.toml
"""

import os

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        raise ModuleNotFoundError(
            "Needs tomllib (Python 3.11+) or the tomli package: pip install tomli")


HERE = os.path.dirname(os.path.abspath(__file__))

DEFAULT_CONFIG = os.path.join(HERE, "cells", "syn3A", "cell.toml")

_MISSING = object()

# Keys the model cannot be built without, and the type expected for each.
REQUIRED = [
    ("cell.name", str),
    ("cell.genome", str),
    ("cell.genetic_code", int),
    ("cell.locus_prefix", str),
    ("cell.gene_roles.dnaa", str),
    ("cell.gene_roles.replisome", str),
    ("cell.gene_roles.secy", str),
    ("cell.gene_roles.rnase_y", str),
    ("cell.gene_roles.rnase_j1", str),
    ("cell.gene_roles.rnap_alpha", str),
    ("cell.gene_roles.rnap_beta", str),
    ("cell.gene_roles.rnap_beta_prime", str),
    ("cell.gene_roles.smc", str),
    ("cell.gene_roles.rrna_5s", list),
    ("cell.gene_roles.rrna_23s", list),
    ("cell.gene_roles.rrna_16s", list),
    ("cell.gene_roles.ribosomal_protein_product_match", str),
    ("geometry.lattice_spacing_m", float),
    ("geometry.lattice_edges", list),
    ("geometry.radius_m", float),
    ("geometry.division_rule", str),
    ("schedule.timestep_s", float),
    ("schedule.hook_steps", int),
    ("schedule.write_steps", int),
    ("schedule.wide_counts_every_s", int),
    ("schedule.save_every_hooks", int),
    ("schedule.rnap_spacing_nt", int),
    ("kinetics.avogadro", float),
    ("kinetics.rnap_kcat_nt_s", float),
    ("kinetics.rnap_kcat_cap_nt_s", float),
    ("kinetics.rnap_kd_mM", float),
    ("kinetics.rrna_kcat_nt_s", float),
    ("kinetics.rnap_count", int),
    ("kinetics.promoter_strength_reference", float),
    ("kinetics.dna_pol_kd_mM", float),
    ("kinetics.ribosome_kcat_s", float),
    ("kinetics.ribosome_kd_mM", float),
    ("kinetics.ribosome_count", int),
    ("kinetics.charged_trna_count", int),
    ("kinetics.mrna_degradation_rate_s", float),
    ("kinetics.protein_degradation_rate_s", float),
    ("kinetics.degradosome_kcat_s", float),
    ("kinetics.degradosome_count", int),
    ("kinetics.reference_cell_volume_L", float),
    ("kinetics.default_protein_count", int),
    ("kinetics.ntp_mM", dict),
    ("processes.transcription.method", str),
    ("processes.translation.method", str),
    ("processes.translation.update_hooks", int),
    ("processes.metabolism.method", str),
    ("processes.metabolism.update_s", float),
    ("processes.global_cme.method", str),
    ("processes.global_cme.update_s", float),
    ("processes.chromosome.method", str),
    ("processes.chromosome.update_s", float),
    ("run.mode", str),
    ("membrane.protein_area_nm2", (int, float)),
    ("membrane.lipid_packing", float),
    ("membrane.proteins", list),
    ("membrane.lipid_areas_nm2", dict),
]

# Processes and formalisms. For each process this lists what is implemented in
# this repository and what the rest would need: otherwise the switch in the
# config promises more than the code can do.
#
# The main thing found while reading the code: in the 4DWCM transcription is
# split into two halves. RNA polymerase binding to the gene is computed in RDME
# (spatially), elongation in the global CME. So "cme" here is not an alternative
# to "rdme" but its second half. The well-stirred model of 2022 (repository
# Minimal_Cell/CME_ODE) writes transcription as one reaction gene -> gene + mRNA
# with a different rate law: it has a (1 + rnaPolK0/RnaPconc) factor and a kcat
# cap of 180, neither of which is in GIP_rates (which is why rnaPolK0 is unused
# there). Porting that mode means porting the rate law too, not just switching
# the solver.
PROCESSES = {
    "transcription": {
        "rdme+cme": None,
        # The binding half is written: Rxns_CME.RNAPbinding puts the same
        # reaction in the global CME with the constant converted to the whole
        # cell, which is the D -> infinity limit of the RDME one. What is still
        # missing before a run: the long rRNA genes, whose RDME and CME halves
        # use different species names, and who owns the gene and polymerase
        # counts while both solvers hold them.
        "cme": "the binding half is written but not yet connected: the long "
               "rRNA genes still bind in RDME, and count ownership between "
               "RDME and the global CME is not settled",
        "cme_2022": "needs the lumped rate law of Minimal_Cell/CME_ODE (one "
                    "reaction gene -> gene + mRNA, kcat 0.155*187/493*20)",
        "off": None,
    },
    "translation": {
        "rdme": None,
        "cme": "needs the well-stirred translation rate law from "
               "Minimal_Cell/CME_ODE",
        "off": None,
    },
    "metabolism": {
        "ode": None,
        "cme": "metabolism as a CME is not implemented",
        "fba": "there is no FBA flux path in this repository",
        "off": None,
    },
    "global_cme": {
        "cme": None,
        "off": None,
    },
    "chromosome": {
        "bd": None,
        "static": "needs a fixed-chromosome mode: right now the configuration "
                  "always comes from btree_chromo",
        "off": None,
    },
}

# Run modes. well_stirred and hybrid need an implemented "cme" for
# transcription and translation, which does not exist yet.
RUN_MODES = {
    "4d": None,
    # A well-stirred run has no lattice at all, so besides well-stirred
    # transcription it needs translation, growth and division, and the writing
    # of results, none of which can read particle positions.
    "well_stirred": "needs well-stirred transcription and translation, and a "
                    "path through Hook that never touches the lattice",
    "hybrid": "needs well-stirred transcription and translation",
}


# Data files the model reads.
DATA_FILES = [
    "proteomics", "kinetic_params", "metabolism_sbml",
    "protein_metabolites", "ribosome_small_subunit", "ribosome_large_subunit",
    "bd_lengths", "loop_params",
]

# Paths that must be in the config although the file may not exist yet:
# the membrane directory is created by FreeDTS before the run.
DATA_PATHS = ["membrane_template"]


class CellConfig(object):
    """A parsed cell file plus the directory its data lives in."""

    def __init__(self, data, path, head_directory):
        self.data = data
        self.path = path
        self.head_directory = head_directory

    # --- reading values ------------------------------------------------------
    def get(self, dotted, default=_MISSING):
        node = self.data
        for part in dotted.split("."):
            if not isinstance(node, dict) or part not in node:
                if default is _MISSING:
                    raise KeyError("%s has no key %s" % (self.path, dotted))
                return default
            node = node[part]
        return node

    def path_to(self, dotted):
        """Absolute path of a data file named in the config."""
        return os.path.join(self.head_directory, self.get(dotted))

    def data_file(self, name):
        return self.path_to("cell.data." + name)

    # --- what the code asks for most often -----------------------------------
    @property
    def name(self):
        return self.get("cell.name")

    @property
    def genetic_code(self):
        return self.get("cell.genetic_code")

    @property
    def locus_prefix(self):
        return self.get("cell.locus_prefix")

    @property
    def gene_roles(self):
        return self.get("cell.gene_roles")

    @property
    def lattice_spacing_m(self):
        return self.get("geometry.lattice_spacing_m")

    @property
    def lattice_edges(self):
        return list(self.get("geometry.lattice_edges"))

    @property
    def radius_m(self):
        return self.get("geometry.radius_m")

    @property
    def membrane_proteins(self):
        return list(self.get("membrane.proteins"))

    @property
    def lipid_areas_nm2(self):
        return dict(self.get("membrane.lipid_areas_nm2"))

    def schedule(self, key):
        return self.get("schedule." + key)

    def kinetics(self, key):
        return self.get("kinetics." + key)

    def process(self, name, key, default=_MISSING):
        return self.get("processes.%s.%s" % (name, key), default)

    def method(self, name):
        """The formalism of a process: 'rdme', 'cme', 'ode', 'bd' or 'off'."""
        return self.get("processes.%s.method" % name)

    def enabled(self, name):
        return self.method(name) != "off"

    @property
    def run_mode(self):
        return self.get("run.mode")

    @property
    def ntp_mM(self):
        return dict(self.get("kinetics.ntp_mM"))

    def locus_number(self, tag):
        """'JCVISYN3A_0069' -> '0069'. Particle names are built from this number."""
        return tag.split("_")[-1]

    def role(self, name):
        """The locus tag of a gene by its role: role('secy') -> 'JCVISYN3A_0652'."""
        return self.get("cell.gene_roles." + name)

    def role_locus(self, name):
        """The locus number of a gene by role: role_locus('secy') -> '0652'."""
        return self.locus_number(self.role(name))

    def role_list(self, name):
        """Locus tags of a role that exists in several copies."""
        value = self.get("cell.gene_roles." + name)
        return list(value) if isinstance(value, list) else [value]

    def role_species(self, prefix, name):
        """Particle names for a role: role_species('R_', 'rrna_16s') -> ['R_0069', 'R_0534']."""
        return [prefix + self.locus_number(tag) for tag in self.role_list(name)]

    # --- validation ----------------------------------------------------------
    def problems(self):
        """Everything that stops the model from running with this config."""
        found = []
        for key, kind in REQUIRED:
            value = self.get(key, None)
            if value is None:
                found.append("missing key %s" % key)
            elif not isinstance(value, kind):
                found.append("key %s: expected %s, got %s"
                             % (key, kind, type(value).__name__))

        for name, methods in sorted(PROCESSES.items()):
            method = self.get("processes.%s.method" % name, None)
            if method is None:
                continue
            if method not in methods:
                found.append("processes.%s.method: %r is not one of %s"
                             % (name, method, sorted(methods)))
            elif methods[method] is not None:
                found.append("processes.%s.method = %r does not work yet: %s"
                             % (name, method, methods[method]))

        mode = self.get("run.mode", None)
        if mode is not None:
            if mode not in RUN_MODES:
                found.append("run.mode: %r is not one of %s" % (mode, sorted(RUN_MODES)))
            elif RUN_MODES[mode] is not None:
                found.append("run.mode = %r does not work yet: %s"
                             % (mode, RUN_MODES[mode]))

        edges = self.get("geometry.lattice_edges", [])
        if len(edges) != 3 or not all(isinstance(e, int) and e > 0 for e in edges):
            found.append("geometry.lattice_edges: needs three positive integers")

        genome = self.get("cell.genome", None)
        if genome and not os.path.isfile(os.path.join(self.head_directory, genome)):
            found.append("genome file not found: %s" % genome)

        for name in DATA_PATHS:
            if self.get("cell.data." + name, None) is None:
                found.append("missing key cell.data.%s" % name)

        for name in DATA_FILES:
            rel = self.get("cell.data." + name, None)
            if rel is None:
                found.append("missing key cell.data.%s" % name)
            elif not os.path.isfile(os.path.join(self.head_directory, rel)):
                found.append("file not found for %s: %s" % (name, rel))

        return found

    def problems_against_genome(self, genome):
        """Check gene roles against a genome: sim_properties['genome'] works,
        and so does a plain set of locus tags."""
        found = []
        for role, tag in sorted(self.gene_roles.items()):
            if role.endswith("_product_match"):
                continue
            for one in (tag if isinstance(tag, list) else [tag]):
                if one not in genome:
                    found.append("gene of role %s not in the genome: %s" % (role, one))
        missing = [t for t in self.membrane_proteins if t not in genome]
        if missing:
            found.append("membrane proteins not in the genome: %d (%s...)"
                         % (len(missing), ", ".join(missing[:5])))
        return found

    def __repr__(self):
        return "CellConfig(%s, %s)" % (self.name, self.path)


def load(path=None, head_directory=None):
    path = os.path.abspath(path or DEFAULT_CONFIG)
    if head_directory is None:
        # by default the repository directory, the one input_data sits in
        head_directory = HERE
    with open(path, "rb") as fh:
        data = tomllib.load(fh)
    return CellConfig(data, path, os.path.abspath(head_directory))


_active = None
_listeners = []


def activate(path=None, head_directory=None):
    """Select the configuration the whole model code uses."""
    global _active
    _active = load(path, head_directory)
    for listener in _listeners:
        listener(_active)
    return _active


def get():
    """The current configuration; without activate() it is syn3A, as before."""
    if _active is None:
        activate()
    return _active


def on_activate(listener):
    """Subscribe to configuration changes.

    Needed by modules that hold module-level constants: the import happens
    before the main script picks a cell, so the values have to be reassigned.
    A listener is called immediately (on the current configuration, syn3A by
    default) and then on every activate().
    """
    _listeners.append(listener)
    listener(get())
    return listener


def main():
    import argparse
    import json

    ap = argparse.ArgumentParser(description="Check a cell configuration")
    ap.add_argument("--config", default=DEFAULT_CONFIG)
    ap.add_argument("--head", default=None,
                    help="directory holding input_data (the repository by default)")
    ap.add_argument("--genome", action="store_true",
                    help="also check gene roles against the genome file")
    args = ap.parse_args()

    cfg = load(args.config, args.head)
    problems = cfg.problems()

    if args.genome and not any(p.startswith("genome file not found") for p in problems):
        # read the genome file directly, without the model's modules: the
        # validator has to work where Lattice Microbes is not installed
        from Bio import SeqIO
        record = next(SeqIO.parse(cfg.path_to("cell.genome"), "gb"))
        tags = set()
        for feature in record.features:
            tag = feature.qualifiers.get("locus_tag", [None])[0]
            if tag:
                tags.add(tag)
        problems += cfg.problems_against_genome(tags)

    print("Cell: %s" % cfg.name)
    print("Config: %s" % cfg.path)
    print("Data: %s" % cfg.head_directory)
    print("Lattice: %s voxels of %g m, radius %g m"
          % (cfg.lattice_edges, cfg.lattice_spacing_m, cfg.radius_m))
    print("Membrane proteins: %d, lipids: %d"
          % (len(cfg.membrane_proteins), len(cfg.lipid_areas_nm2)))
    print("Run mode: %s" % cfg.get("run.mode", "not set"))
    print("Processes: %s"
          % ", ".join("%s=%s" % (name, cfg.get("processes.%s.method" % name, "—"))
                      for name in sorted(PROCESSES)))

    if problems:
        print("\nMissing (%d):" % len(problems))
        for p in problems:
            print("  - %s" % p)
        return 1

    print("\nConfiguration is complete.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
