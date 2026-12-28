import argparse
import sys
import time
from pathlib import Path


PROJECT_DIR = Path(__file__).resolve().parents[1]
SRC_DIR = PROJECT_DIR / "src"
sys.path.insert(0, str(SRC_DIR))

from proteinfold.configuration import get_project_paths
from proteinfold.energy import Energy, EnergyModel
from proteinfold.io import export_pdb
from proteinfold.models import Protein
from proteinfold.optimization import EvolutionaryAlgorithm


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Ejecutar el algoritmo evolutivo para una secuencia proteica",
    )
    parser.add_argument("--sequence", default="ACDEFGHIK")
    parser.add_argument("--population-size", type=int, default=20)
    parser.add_argument("--generations", type=int, default=20)
    parser.add_argument("--tournament-size", type=int, default=3)
    parser.add_argument("--elite-size", type=int, default=None)
    parser.add_argument("--crossover-probability", type=float, default=0.8)
    parser.add_argument("--mutation-probability", type=float, default=None)
    parser.add_argument("--mutation-strength", type=float, default=20.0)
    parser.add_argument("--resample-probability", type=float, default=0.2)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args(argv)

    elite_size = args.elite_size
    if elite_size is None:
        elite_size = max(1, args.population_size // 10)

    energy = Energy(EnergyModel())
    optimizer = EvolutionaryAlgorithm(
        energy,
        population_size=args.population_size,
        generations=args.generations,
        tournament_size=args.tournament_size,
        elite_size=elite_size,
        crossover_probability=args.crossover_probability,
        mutation_probability=args.mutation_probability,
        mutation_strength=args.mutation_strength,
        seed=args.seed,
        resample_probability=args.resample_probability,
    )

    started_at = time.perf_counter()
    best_protein, best_fitness, history = optimizer.run(Protein(args.sequence))
    elapsed = time.perf_counter() - started_at

    print(f"Secuencia: {args.sequence.upper()}")
    print(
        f"Población: {args.population_size} | "
        f"Generaciones: {args.generations} | Semilla: {args.seed}"
    )
    for generation, fitness in enumerate(history):
        print(f"Generación {generation:4d} | mejor fitness: {fitness:.3f}")

    initial_fitness = history[0]
    print(f"Fitness inicial: {initial_fitness:.3f}")
    print(f"Fitness final:   {best_fitness:.3f}")
    print(f"Mejora:          {initial_fitness - best_fitness:.3f}")
    print(f"Tiempo:          {elapsed:.2f} s")

    paths = get_project_paths()
    output = args.output or Path("evolution_result.pdb")
    output_path = export_pdb(
        best_protein,
        output,
        output_directory=paths.generated,
    )
    print(f"PDB generado: {output_path}")


if __name__ == "__main__":
    main()
