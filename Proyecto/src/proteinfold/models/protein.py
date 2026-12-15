import aminoacid_translation as translation
from .atom import Atom
from .residue import Residue


class Protein:
    def __init__(self, sequence):
        self.sequence = sequence.upper()
        self.residues = []
        self.build_residue()

    def build_residue(self):
        for i, aminoacid in enumerate(self.sequence, start=1):
            residue_name = translation.Aminoacid_map[aminoacid]
            residue = Residue(residue_name, i)

            for atom_name in translation.Atoms_composition[residue_name]:
                residue.add_atom(Atom(atom_name, [0.0, 0.0, 0.0]))

            self.residues.append(residue)

    def get_residue(self, i):
        return self.residues[i]

    def __len__(self):
        return len(self.residues)

    def __repr__(self):
        return f"Protein(n_residues={len(self)})"

    def init_random_structure(self):
        import protein_geometry

        protein_geometry.init_random_structure(self)
