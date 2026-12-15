import pdb_io as legacy_pdb
import proteinParser as legacy_parser

PdbAtom = legacy_pdb.PdbAtom
parse_pdb_atoms = legacy_pdb.parse_pdb_atoms
export_pdb = legacy_pdb.export_pdb
write_pdb = export_pdb

__all__ = [
    "PdbAtom",
    "parse_pdb_atoms",
    "export_pdb",
    "write_pdb",
]
