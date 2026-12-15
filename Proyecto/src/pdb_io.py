from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

from Bio.PDB import PDBParser
import numpy as np

from aminoacid_translation import Atoms_composition


@dataclass(frozen=True)
class PdbAtom:
    residue_index: int
    residue_name: str
    chain: str
    name: str
    coord: np.ndarray


def parse_pdb_atoms(filepath, atom_name=None):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", str(filepath))
    atoms = []

    for model in structure:
        for chain in model:
            for residue in chain:
                residue_name = residue.get_resname()
                for atom in residue:
                    if atom_name is not None and atom.name != atom_name:
                        continue

                    atoms.append((
                        residue.get_id()[1],
                        atom.name,
                        atom.get_vector().get_array(),
                    ))
        break

    return atoms


def export_pdb(protein, filename, output_directory=None):
    if output_directory is None:
        from project_paths import get_project_paths
        output_directory = get_project_paths().data

    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)

    path = Path(filename)
    if not path.is_absolute():
        path = output_directory / path

    atom_serial = 1
    with path.open("w", encoding="utf-8") as pdb:
        for residue in protein.residues:
            residue_name = residue.name[:3].upper()
            atom_lookup = {
                atom.name: atom
                for atom in residue.get_atoms()
            }
            ordered_names = Atoms_composition.get(
                residue_name,
                list(atom_lookup.keys()),
            )

            for atom_name in ordered_names:
                atom = atom_lookup.get(atom_name)
                if atom is None:
                    continue

                x, y, z = atom.coord
                element = atom_name[0]

                if len(atom_name) >= 4:
                    name_field = atom_name[:4].ljust(4)
                elif len(atom_name) == 1:
                    name_field = f" {atom_name}  "
                else:
                    name_field = f" {atom_name:<3}"

                line = (
                    f"{'ATOM':<6}"
                    f"{atom_serial:>5} "
                    f"{name_field:<4}"
                    f" "
                    f"{residue_name:<3} "
                    f"A"
                    f"{residue.index:>4}    "
                    f"{x:>8.3f}"
                    f"{y:>8.3f}"
                    f"{z:>8.3f}"
                    f"{'1.00':>6}"
                    f"{'0.00':>6}          "
                    f"{element:>2}"
                )
                pdb.write(line + "\n")
                atom_serial += 1

        pdb.write("END\n")

    return path
