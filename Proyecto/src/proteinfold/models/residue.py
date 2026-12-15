class Residue:
    def __init__(self, name, index):
        self.name = name
        self.index = index
        self.atoms = {}

    def add_atom(self, atom):
        self.atoms[atom.name] = atom

    def get_atom(self, name):
        return self.atoms.get(name)

    def get_atoms(self):
        return list(self.atoms.values())

    def __repr__(self):
        return f"{self.name} {self.index}"
