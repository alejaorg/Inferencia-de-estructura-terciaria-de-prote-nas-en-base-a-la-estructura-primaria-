import os
import sys
import tempfile
import unittest


PROJECT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SRC_DIR = os.path.join(PROJECT_DIR, "src")
sys.path.insert(0, SRC_DIR)

from proteinfold.models import Protein
from proteinfold.io import export_pdb, parse_pdb_atoms
from proteinfold.energy import Energy, EnergyModel
from proteinfold.optimization import Annealing
from proteinfold.analysis import align_coords, calculate_rmsd


class RefactorSmokeTests(unittest.TestCase):
    def test_create_and_initialize_small_protein(self):
        protein = Protein("ACD")
        protein.init_random_structure()

        self.assertEqual(len(protein), 3)
        self.assertIsNotNone(protein.residues[0].get_atom("CA"))
        self.assertIsNotNone(protein.residues[1].get_atom("CA"))
        self.assertIsNotNone(protein.residues[2].get_atom("CA"))

    def test_export_and_parse_pdb(self):
        protein = Protein("ACD")
        protein.init_random_structure()

        with tempfile.TemporaryDirectory() as directory:
            filename = os.path.join(directory, "small.pdb")
            export_pdb(protein, filename)

            atoms = parse_pdb_atoms(filename)
            self.assertGreater(len(atoms), 0)

    def test_energy_and_annealing_smoke(self):
        protein = Protein("ACD")
        protein.init_random_structure()

        model = EnergyModel()
        energy = Energy(model)
        initial, terms = energy.getEnergies(protein)
        self.assertIsInstance(initial, float)
        self.assertEqual(set(terms), {"bond", "local", "nonlocal", "hydrophobic"})

        optimizer = Annealing(
            energy,
            T0=10.0,
            alpha=0.995,
            steps=5,
            seed=123,
        )
        best, best_energy, history = optimizer.run(protein)

        self.assertEqual(len(best), 3)
        self.assertIsInstance(best_energy, float)
        self.assertEqual(len(history), 5)

    def test_identical_coordinates_have_zero_rmsd(self):
        coordinates = __import__("numpy").array([
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        ])
        aligned = align_coords(coordinates, coordinates)
        rmsd = calculate_rmsd(aligned, coordinates)

        self.assertLess(rmsd, 1e-10)


if __name__ == "__main__":
    unittest.main()
