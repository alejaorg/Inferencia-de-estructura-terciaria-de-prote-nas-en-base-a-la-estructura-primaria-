import numpy as np


class Atom:
    def __init__(self, name, coord):
        self.name = name
        self.coord = np.array(coord, dtype=float)

    def set_coor(self, new_coord):
        self.coord = np.array(new_coord, dtype=float)

    def __repr__(self):
        return f"{self.name}: {self.coord}"
