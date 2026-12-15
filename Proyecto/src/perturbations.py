import copy
import random

import numpy as np


def perturb(protein, temperature, try_build_sidechain):
    i = random.randint(1, len(protein.residues) - 2)
    move = random.choice(["phi", "psi", "sidechain"])

    if move == "phi":
        rotate_phi(protein, i, temperature)
    elif move == "psi":
        rotate_psi(protein, i, temperature)
    else:
        rotate_sidechain(protein, i, try_build_sidechain)


def rotate_phi(protein, i, temperature):
    delta = np.radians(random.uniform(-20, 20)) * (temperature / 10)
    rotate_backbone(protein, i, delta_phi=delta, delta_psi=0)


def rotate_psi(protein, i, temperature):
    delta = np.radians(random.uniform(-20, 20)) * (temperature / 10)
    rotate_backbone(protein, i, delta_phi=0, delta_psi=delta)


def rotate_backbone(protein, origin, delta_phi=0, delta_psi=0):
    from protein_geometry import (
        build_backbone,
        sample_phi_psi,
        try_build_sidechain,
    )

    previous = [
        protein.residues[origin - 1].get_atom("N").coord,
        protein.residues[origin - 1].get_atom("CA").coord,
        protein.residues[origin - 1].get_atom("C").coord,
    ]
    built = protein.residues[:origin]

    for i in range(origin, len(protein.residues)):
        residue = protein.residues[i]
        phi, psi = sample_phi_psi()

        if i == origin:
            phi += delta_phi
            psi += delta_psi

        previous = build_backbone(residue, previous, phi, psi)
        try_build_sidechain(residue, built)
        built.append(residue)


def rotate_sidechain(protein, i, try_build_sidechain):
    residue = protein.residues[i]
    success = try_build_sidechain(
        residue,
        protein.residues[:i],
    )

    if not success:
        for atom in residue.get_atoms():
            if atom.name not in ["N", "CA", "C", "O"]:
                atom.coord += np.random.normal(0, 0.1, 3)
