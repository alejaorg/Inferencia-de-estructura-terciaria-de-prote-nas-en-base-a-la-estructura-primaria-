import numpy as np


def bond_term(protein, model):
    energy = 0.0

    for i in range(len(protein.residues) - 1):
        ca1 = protein.residues[i].get_atom("CA").coord
        ca2 = protein.residues[i + 1].get_atom("CA").coord
        distance = np.linalg.norm(ca1 - ca2)
        energy += model.bond_k * (distance - model.ca_distance) ** 2

    return energy


def local_term(protein, model):
    energy = 0.0

    for i in range(len(protein.residues)):
        for offset, params in model.local_terms.items():
            j = i + offset
            if j >= len(protein.residues):
                continue

            ca1 = protein.residues[i].get_atom("CA").coord
            ca2 = protein.residues[j].get_atom("CA").coord
            distance = np.linalg.norm(ca1 - ca2)
            energy += params["k"] * (distance - params["d0"]) ** 2

    return energy


def non_local_term(protein, model):
    energy = 0.0

    for i in range(len(protein.residues)):
        for j in range(i + 4, len(protein.residues)):
            ca1 = protein.residues[i].get_atom("CA").coord
            ca2 = protein.residues[j].get_atom("CA").coord
            distance = np.linalg.norm(ca1 - ca2)

            if distance == 0:
                continue

            sigma_over_r6 = (model.sigma / distance) ** 6
            sigma_over_r12 = sigma_over_r6 ** 2
            energy += 4 * model.epsilon * (
                sigma_over_r12 - sigma_over_r6
            )

    return energy


def hydrophobic_term(protein, model):
    energy = 0.0
    center = np.mean(
        [residue.get_atom("CA").coord for residue in protein.residues],
        axis=0,
    )

    for residue in protein.residues:
        ca = residue.get_atom("CA").coord
        distance = np.linalg.norm(ca - center)
        hydrophobicity = model.hydrophobic_scale.get(residue.name, 0)
        energy += model.hydrophobic_k * hydrophobicity * distance ** 2

    return energy

