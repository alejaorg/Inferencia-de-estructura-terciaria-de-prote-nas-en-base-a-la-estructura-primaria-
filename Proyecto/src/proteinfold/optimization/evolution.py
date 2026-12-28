import copy
import random
from dataclasses import dataclass
from typing import Iterable, Optional

import numpy as np

from proteinfold.models import Protein
from random_state import seeded_random


@dataclass
class Individual:
    genes: np.ndarray
    protein: Optional[Protein] = None
    fitness: float = float("inf")


def random_genes(sequence_length: int) -> np.ndarray:
    from experimental_data import RAMACHANDRAN

    if sequence_length < 0:
        raise ValueError("sequence_length no puede ser negativo")

    genes = np.empty(max(sequence_length - 1, 0) * 2, dtype=float)
    regions = list(RAMACHANDRAN)
    weights = [RAMACHANDRAN[region]["weight"] for region in regions]

    for i in range(sequence_length - 1):
        region = random.choices(regions, weights=weights)[0]
        region_data = RAMACHANDRAN[region]
        genes[2 * i] = random.uniform(*region_data["phi"])
        genes[2 * i + 1] = random.uniform(*region_data["psi"])

    return genes


def normalize_angle(angle: float) -> float:
    angle = ((angle + 180.0) % 360.0) - 180.0
    return float(angle)


def decode(sequence: str, genes: np.ndarray) -> Protein:
    import protein_geometry

    protein = Protein(sequence)
    genes = np.asarray(genes, dtype=float)
    expected_gene_count = max(len(protein) - 1, 0) * 2

    if genes.ndim != 1 or len(genes) != expected_gene_count:
        raise ValueError(
            f"El genotipo debe contener exactamente {expected_gene_count} "
            "ángulos phi/psi"
        )
    if not np.all(np.isfinite(genes)):
        raise ValueError("El genotipo debe contener solo ángulos finitos")

    if len(protein) == 0:
        return protein

    previous, built = protein_geometry.initialize_first_residue(protein)
    for i in range(1, len(protein)):
        residue = protein.residues[i]
        gene_index = 2 * (i - 1)
        phi = normalize_angle(float(genes[gene_index]))
        psi = normalize_angle(float(genes[gene_index + 1]))

        previous = protein_geometry.build_backbone(residue, previous, phi, psi)
        protein_geometry.try_build_sidechain(residue, built) #TODO: Si no puede construir la sidechain, no revienta. Lo mismo habria q penalizarlo o cortar la ejecucion.
        built.append(residue)

    return protein


def initialize_population(
    sequence: str,
    population_size: int,
) -> list[Individual]:
    if population_size <= 0:
        raise ValueError("population_size debe ser mayor que cero")

    return [
        Individual(genes=random_genes(len(sequence)))
        for _ in range(population_size)
    ]


def tournament_selection(
    population: Iterable[Individual],
    tournament_size: int = 3,
) -> Individual:
    population = list(population)
    if not population:
        raise ValueError("No hay individuos disponibles")
    if tournament_size <= 0:
        raise ValueError("tournament_size debe ser mayor que cero")

    contenders = random.sample(
        population,
        k=min(tournament_size, len(population)),
    )
    return min(contenders, key=lambda individual: individual.fitness)


def crossover(
    parent1: Individual,
    parent2: Individual,
    probability: float = 0.8,
) -> np.ndarray:
    if len(parent1.genes) != len(parent2.genes):
        raise ValueError("Los individuos deben tener genotipos del mismo tamaño")
    if not 0.0 <= probability <= 1.0:
        raise ValueError("probability debe estar entre cero y uno")
    if random.random() >= probability:
        return parent1.genes.copy()

    if len(parent1.genes) < 4:
        return parent1.genes.copy()

    cut = random.randrange(2, len(parent1.genes) - 1, 2)
    child = np.concatenate((parent1.genes[:cut], parent2.genes[cut:]))
    return child


def mutate(
    genes: np.ndarray,
    probability: Optional[float] = None,
    strength: float = 20.0,
    resample_prob: float = 0.2,
) -> np.ndarray:
    if len(genes) % 2 != 0:
        raise ValueError("El genotipo debe contener pares phi/psi")
    if probability is not None and not 0.0 <= probability <= 1.0:
        raise ValueError("probability debe estar entre cero y uno")
    if strength < 0.0:
        raise ValueError("strength no puede ser negativo")
    if not 0.0 <= resample_prob <= 1.0:
        raise ValueError("resample_prob debe estar entre cero y uno")

    mutated = genes.copy()
    n_pairs = len(mutated) // 2
    pair_probability = (
        min(0.2, 2.0 / max(n_pairs, 1))
        if probability is None
        else probability
    )

    for pair_index in range(n_pairs):
        if random.random() >= pair_probability:
            continue

        gene_start = pair_index * 2
        if random.random() < resample_prob:
            mutated[gene_start:gene_start + 2] = random_genes(2)
        else:
            for gene_index in range(gene_start, gene_start + 2):
                mutated[gene_index] = normalize_angle(
                    mutated[gene_index] + random.gauss(0.0, strength)
                )

    return mutated


class EvolutionaryAlgorithm:
    def __init__(
        self,
        energy_model,
        population_size: int = 100,
        generations: int = 500,
        tournament_size: int = 3,
        elite_size: int = 10,
        crossover_probability: float = 0.8,
        mutation_probability: Optional[float] = None,
        mutation_strength: float = 20.0,
        seed: Optional[int] = None,
        resample_probability: float = 0.2,
    ):
        if population_size <= 0:
            raise ValueError("population_size debe ser mayor que cero")
        if generations < 0:
            raise ValueError("generations no puede ser negativo")
        if elite_size < 0 or elite_size > population_size:
            raise ValueError("elite_size debe estar entre cero y population_size")
        if tournament_size <= 0:
            raise ValueError("tournament_size debe ser mayor que cero")
        if not 0.0 <= crossover_probability <= 1.0:
            raise ValueError("crossover_probability debe estar entre cero y uno")
        if (
            mutation_probability is not None
            and not 0.0 <= mutation_probability <= 1.0
        ):
            raise ValueError("mutation_probability debe estar entre cero y uno")
        if mutation_strength < 0.0:
            raise ValueError("mutation_strength no puede ser negativo")
        if not 0.0 <= resample_probability <= 1.0:
            raise ValueError("resample_probability debe estar entre cero y uno")

        self.energy_model = energy_model
        self.population_size = population_size
        self.generations = generations
        self.tournament_size = tournament_size
        self.elite_size = elite_size
        self.crossover_probability = crossover_probability
        self.mutation_probability = mutation_probability
        self.mutation_strength = mutation_strength
        self.resample_probability = resample_probability
        self.seed = seed

    def evaluate(self, individual: Individual, sequence: str) -> Individual:
        individual.protein = decode(sequence, individual.genes)
        fitness, _ = self.energy_model.getEnergies(individual.protein)
        individual.fitness = float(fitness)
        return individual

    def run(self, protein: Protein) -> tuple[Protein, float, list[float]]:
        if len(protein) == 0:
            raise ValueError("La proteína debe contener al menos un residuo")

        with seeded_random(self.seed):
            population = initialize_population(
                protein.sequence,
                self.population_size,
            )

            for individual in population:
                self.evaluate(individual, protein.sequence)

            population.sort(key=lambda individual: individual.fitness)
            best = copy.deepcopy(population[0])
            history = [best.fitness]

            for _generation in range(self.generations):
                population.sort(key=lambda individual: individual.fitness)
                next_population = population[:self.elite_size]

                while len(next_population) < self.population_size:
                    parent1 = tournament_selection(
                        population,
                        self.tournament_size,
                    )
                    parent2 = tournament_selection(
                        population,
                        self.tournament_size,
                    )

                    genes = crossover(
                        parent1,
                        parent2,
                        self.crossover_probability,
                    )
                    genes = mutate(
                        genes,
                        self.mutation_probability,
                        self.mutation_strength,
                        self.resample_probability,
                    )

                    child = Individual(genes=genes)
                    self.evaluate(child, protein.sequence)
                    next_population.append(child)

                population = next_population
                population.sort(key=lambda individual: individual.fitness)

                if population[0].fitness < best.fitness:
                    best = copy.deepcopy(population[0])

                history.append(best.fitness)

        if best.protein is None:
            raise RuntimeError("El algoritmo no produjo una proteína")

        return best.protein, best.fitness, history