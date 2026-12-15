from pathlib import Path

from .models import Protein
from .energy import Energy, EnergyModel
from .optimization import Annealing
from .io import export_pdb
from .analysis import compare_structures
from .configuration import get_project_paths


class FoldingAPI:
    def build(
        self,
        sequence,
        output="protein.pdb",
        temperature=10.0,
        alpha=0.995,
        steps=1000,
        seed=None,
        output_directory=None,
    ):
        protein = Protein(sequence)
        protein.init_random_structure()

        model = EnergyModel()
        optimizer = Annealing(
            Energy(model),
            T0=temperature,
            alpha=alpha,
            steps=steps,
            seed=seed,
        )
        best, energy, history = optimizer.run(protein)

        if output_directory is None:
            output_directory = get_project_paths().data

        output_path = export_pdb(
            best,
            output,
            output_directory=output_directory,
        )

        return {
            "protein": best,
            "energy": energy,
            "history": history,
            "path": Path(output_path),
        }

    def compare(self, generated, reference):
        rmsd, similarity = compare_structures(generated, reference)
        return {
            "rmsd": rmsd,
            "similarity": similarity,
        }
