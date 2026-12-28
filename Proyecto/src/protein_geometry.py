import random
from itertools import product

import numpy as np

try:
    from .aminoacid_translation import Aminoacid_map, Atoms_composition
    from .experimental_data import (
        ARG_BIFURCATION,
        BIFURCATIONS,
        BOND_ANGLES,
        BOND_LENGTHS,
        GEOMETRY,
        OMEGA,
        RAMACHANDRAN,
        VAN_DER_WAALS_RADIUS,
        VAN_DER_WAALS_TOLERANCE,
    )
except ImportError:
    from aminoacid_translation import Aminoacid_map, Atoms_composition
    from experimental_data import (
        ARG_BIFURCATION,
        BIFURCATIONS,
        BOND_ANGLES,
        BOND_LENGTHS,
        GEOMETRY,
        OMEGA,
        RAMACHANDRAN,
        VAN_DER_WAALS_RADIUS,
        VAN_DER_WAALS_TOLERANCE,
    )


def normalize(vector):
    return vector / np.linalg.norm(vector)


def place_atom(a, b, c, length, angle_deg, dihedral_deg):
    angle = np.radians(angle_deg)
    dihedral = np.radians(dihedral_deg)

    bc = normalize(c - b)
    n = normalize(np.cross(b - a, bc))
    m = np.cross(n, bc)

    d = c + length * (
        -np.cos(angle) * bc
        + np.sin(angle) * (
            np.cos(dihedral) * m + np.sin(dihedral) * n
        )
    )

    return d


def sample_phi_psi():
    keys = list(RAMACHANDRAN.keys())
    weights = [RAMACHANDRAN[key]["weight"] for key in keys]

    region = random.choices(keys, weights=weights)[0]
    region_data = RAMACHANDRAN[region]

    phi = random.uniform(*region_data["phi"])
    psi = random.uniform(*region_data["psi"])

    return phi, psi


def sample_rotamer():
    angles = list(GEOMETRY["rotamer_probs"].keys())
    probabilities = list(GEOMETRY["rotamer_probs"].values())

    return random.choices(angles, weights=probabilities)[0]


def place_CB(N, CA, C):
    return place_atom(C, N, CA, BOND_LENGTHS[("CA", "CB")], 109.5, 122.5)


def place_aromatic_ring(residue, atoms, chi2):
    CB = atoms["CB"]
    CG = atoms["CG"]
    CA = atoms["CA"]

    if residue.name == "HIS":
        CD2 = place_atom(
            CA,
            CB,
            CG,
            BOND_LENGTHS.get(("CG", "CD2")),
            122.0,
            chi2 + 180.0,
        )
        residue.get_atom("CD2").set_coor(CD2)
        atoms["CD2"] = CD2

        ND1 = atoms["ND1"]
        CE1 = place_atom(
            CB,
            CG,
            ND1,
            BOND_LENGTHS.get(("CD1", "CE1")),
            BOND_ANGLES.get(("CG", "CD1", "CE1")),
            180.0,
        )
        residue.get_atom("CE1").set_coor(CE1)
        atoms["CE1"] = CE1

        NE2 = place_atom(
            CG,
            ND1,
            CE1,
            BOND_LENGTHS.get(("CE1", "NE2")),
            BOND_ANGLES.get(("ND1", "CE1", "NE2")),
            0.0,
        )
        residue.get_atom("NE2").set_coor(NE2)
        atoms["NE2"] = NE2
        return

    CD2 = place_atom(
        CA,
        CB,
        CG,
        BOND_LENGTHS.get(("CG", "CD2")),
        BOND_ANGLES.get(("CB", "CG", "CD2")),
        chi2 + 180.0,
    )
    residue.get_atom("CD2").set_coor(CD2)
    atoms["CD2"] = CD2

    CD1 = atoms["CD1"]
    CE1 = place_atom(
        CB,
        CG,
        CD1,
        BOND_LENGTHS.get(("CD1", "CE1")),
        BOND_ANGLES.get(("CG", "CD1", "CE1")),
        180.0,
    )
    residue.get_atom("CE1").set_coor(CE1)
    atoms["CE1"] = CE1

    CE2 = place_atom(
        CB,
        CG,
        CD2,
        BOND_LENGTHS.get(("CD2", "CE2")),
        BOND_ANGLES.get(("CG", "CD2", "CE2")),
        180.0,
    )
    residue.get_atom("CE2").set_coor(CE2)
    atoms["CE2"] = CE2

    CZ = place_atom(
        CG,
        CD1,
        CE1,
        BOND_LENGTHS.get(("CE1", "CZ")),
        BOND_ANGLES.get(("CD1", "CE1", "CZ")),
        0.0,
    )
    residue.get_atom("CZ").set_coor(CZ)
    atoms["CZ"] = CZ

    if residue.name == "TYR":
        OH = place_atom(
            CE1,
            CE2,
            CZ,
            BOND_LENGTHS.get(("CZ", "OH"), 1.36),
            BOND_ANGLES.get(("CE1", "CZ", "OH"), 120.0),
            180.0,
        )
        residue.get_atom("OH").set_coor(OH)
        atoms["OH"] = OH


def build_sidechain(residue):
    name = residue.name

    if name == "GLY":
        return

    N = residue.get_atom("N").coord
    CA = residue.get_atom("CA").coord
    C = residue.get_atom("C").coord

    CB = place_CB(N, CA, C)
    residue.get_atom("CB").set_coor(CB)

    atom_coords = {
        "N": N,
        "CA": CA,
        "CB": CB,
        "C": C,
    }

    chi_defs = GEOMETRY["chi_definitions"].get(name, [])
    chi_angles = []

    for chi in chi_defs:
        a_name, b_name, c_name, d_name = chi

        a = atom_coords[a_name]
        b = atom_coords[b_name]
        c = atom_coords[c_name]

        chi_angle = sample_rotamer()
        chi_angles.append(chi_angle)

        length = BOND_LENGTHS.get((c_name, d_name), 1.53)
        angle = BOND_ANGLES.get((b_name, c_name, d_name), 109.5)

        d = place_atom(a, b, c, length, angle, chi_angle)

        residue.get_atom(d_name).set_coor(d)
        atom_coords[d_name] = d

    if name in ("VAL", "ILE", "THR"):
        cg2_atom = residue.get_atom("CG2")
        if cg2_atom is not None:
            length = BOND_LENGTHS.get(("CB", "CG2"), 1.521)
            cg2 = place_atom(N, CA, CB, length, 110.1, chi_angles[0] + 120.0)
            cg2_atom.set_coor(cg2)
            atom_coords["CG2"] = cg2

    atoms = residue.get_atoms()

    for atom in atoms:
        if np.all(atom.coord == 0.0):
            parent = infer_parent(atom.name)

            if parent is None or parent not in atom_coords:
                continue

            ref = choose_reference_atoms(atom_coords, parent)

            if ref is None:
                continue

            a, b, c = ref
            length = BOND_LENGTHS.get((parent, atom.name), 1.53)
            d = place_atom(a, b, c, length, 109.5, sample_rotamer())

            atom.set_coor(d)
            atom_coords[atom.name] = d


def try_build_sidechain(residue, built_residues):
    chi_defs = GEOMETRY["chi_definitions"].get(residue.name, [])

    if not chi_defs:
        build_sidechain(residue)
        return not detect_clashes_between(residue, built_residues)

    rotamers = GEOMETRY["rotamers"]["default"]
    combinations = list(product(rotamers, repeat=len(chi_defs)))

    for combination in combinations:
        N = residue.get_atom("N").coord
        CA = residue.get_atom("CA").coord
        C = residue.get_atom("C").coord

        CB = place_CB(N, CA, C)
        residue.get_atom("CB").set_coor(CB)

        atoms = {"N": N, "CA": CA, "C": C, "CB": CB}
        chi_angles = []

        for chi, angle in zip(chi_defs, combination):
            a_name, b_name, c_name, d_name = chi

            a = atoms[a_name]
            b = atoms[b_name]
            c = atoms[c_name]

            length = BOND_LENGTHS.get((c_name, d_name), 1.53)
            bond_angle = BOND_ANGLES.get((b_name, c_name, d_name), 109.5)

            d = place_atom(a, b, c, length, bond_angle, angle)
            residue.get_atom(d_name).set_coor(d)
            atoms[d_name] = d
            chi_angles.append(angle)

        if residue.name in ("VAL", "ILE", "THR"):
            cg2_atom = residue.get_atom("CG2")
            if cg2_atom is not None:
                length = BOND_LENGTHS.get(("CB", "CG2"), 1.521)
                cg2 = place_atom(
                    N,
                    CA,
                    CB,
                    length,
                    110.1,
                    chi_angles[0] + 120.0,
                )
                cg2_atom.set_coor(cg2)
                atoms["CG2"] = cg2

        if residue.name in ("PHE", "TYR", "HIS"):
            place_aromatic_ring(residue, atoms, chi_angles[1])

        if residue.name in BIFURCATIONS:
            place_bifurcation(residue, atoms)

        if residue.name == "TRP":
            place_TRP(residue, atoms, chi_angles[1])

        if not detect_clashes_between(residue, built_residues):
            return True

    return False


def infer_parent(atom_name):
    hierarchy = {
        "CG2": "CB",
        "CD1": "CG",
        "CD2": "CG",
        "CE1": "CD1",
        "CE2": "CD2",
        "CZ": "CE1",
        "NZ": "CE",
        "OE1": "CD",
        "OE2": "CD",
        "OD1": "CG",
        "OD2": "CG",
        "NE": "CD",
        "NH1": "CZ",
        "NH2": "CZ",
        "OH": "CZ",
    }

    return hierarchy.get(atom_name)


def choose_reference_atoms(atom_coords, parent):
    if parent == "CB":
        if "N" in atom_coords and "CA" in atom_coords:
            return atom_coords["N"], atom_coords["CA"], atom_coords["CB"]

    if parent == "CG":
        if "CA" in atom_coords and "CB" in atom_coords:
            return atom_coords["CA"], atom_coords["CB"], atom_coords["CG"]

    if parent == "CD":
        if "CB" in atom_coords and "CG" in atom_coords:
            return atom_coords["CB"], atom_coords["CG"], atom_coords["CD"]

    keys = list(atom_coords.keys())
    if len(keys) >= 3:
        return (
            atom_coords[keys[-3]],
            atom_coords[keys[-2]],
            atom_coords[keys[-1]],
        )

    return None


def detect_clashes(protein, tolerance=VAN_DER_WAALS_TOLERANCE):
    clashes = []
    atoms = []

    for residue in protein.residues:
        for atom in residue.get_atoms():
            if not np.all(atom.coord == 0.0):
                atoms.append((residue, atom))

    for i in range(len(atoms)):
        residue_i, atom_i = atoms[i]
        for j in range(i + 1, len(atoms)):
            residue_j, atom_j = atoms[j]

            if residue_i.index == residue_j.index:
                continue

            backbone = {"N", "CA", "C", "O"}
            if abs(residue_i.index - residue_j.index) == 1:
                if atom_i.name in backbone and atom_j.name in backbone:
                    continue

            distance = np.linalg.norm(atom_i.coord - atom_j.coord)
            radius_i = VAN_DER_WAALS_RADIUS.get(atom_i.name[0], 1.70)
            radius_j = VAN_DER_WAALS_RADIUS.get(atom_j.name[0], 1.70)
            threshold = (radius_i + radius_j) * tolerance

            if distance < threshold:
                clashes.append({
                    "res1": residue_i,
                    "atom1": atom_i.name,
                    "res2": residue_j,
                    "atom2": atom_j.name,
                    "dist": round(distance, 3),
                    "min_allowed": round(threshold, 3),
                })

    return clashes


def detect_clashes_between(residue, other_residues, tolerance=VAN_DER_WAALS_TOLERANCE):
    backbone = {"N", "CA", "C", "O"}

    new_atoms = [
        atom
        for atom in residue.get_atoms()
        if not np.all(atom.coord == 0.0)
    ]
    if not new_atoms:
        return []

    coords_new = np.array([atom.coord for atom in new_atoms])
    names_new = [atom.name for atom in new_atoms]
    radii_new = np.array([
        VAN_DER_WAALS_RADIUS.get(atom.name[0], 1.70)
        for atom in new_atoms
    ])

    old_atoms = []
    old_indices = []
    for old_residue in other_residues:
        for atom in old_residue.get_atoms():
            if not np.all(atom.coord == 0.0):
                old_atoms.append(atom)
                old_indices.append(old_residue.index)

    if not old_atoms:
        return []

    coords_old = np.array([atom.coord for atom in old_atoms])
    names_old = [atom.name for atom in old_atoms]
    radii_old = np.array([
        VAN_DER_WAALS_RADIUS.get(atom.name[0], 1.70)
        for atom in old_atoms
    ])
    old_indices = np.array(old_indices)

    diff = coords_new[:, np.newaxis, :] - coords_old[np.newaxis, :, :]
    distances = np.sqrt(np.sum(diff ** 2, axis=2))
    thresholds = (
        radii_new[:, np.newaxis]
        + radii_old[np.newaxis, :]
    ) * tolerance
    clash_mask = distances < thresholds

    residue_index = residue.index
    consecutive = np.abs(residue_index - old_indices) == 1

    for new_index, name_new in enumerate(names_new):
        if name_new in backbone:
            for old_index, name_old in enumerate(names_old):
                if consecutive[old_index] and name_old in backbone:
                    clash_mask[new_index, old_index] = False

    if not np.any(clash_mask):
        return []

    clashes = []
    new_indices, old_indices = np.where(clash_mask)
    for new_index, old_index in zip(new_indices, old_indices):
        clashes.append(
            (
                names_new[new_index],
                names_old[old_index],
                float(distances[new_index, old_index]),
            )
        )

    return clashes


def place_bifurcation(residue, atoms):
    if residue.name == "ARG":
        bifurcation = ARG_BIFURCATION

        pre = grand_grandparent(atoms, bifurcation["grandparent"])
        if pre is None:
            return

        for atom, offset in (
            (bifurcation["atom1"], bifurcation["offset1"]),
            (bifurcation["atom2"], bifurcation["offset2"]),
        ):
            length = BOND_LENGTHS.get(("CZ", atom))
            bond_angle = BOND_ANGLES.get(("NE", "CZ", atom))
            coord = place_atom(
                pre,
                atoms[bifurcation["grandparent"]],
                atoms[bifurcation["parent"]],
                length,
                bond_angle,
                offset,
            )
            residue.get_atom(atom).set_coor(coord)
            atoms[atom] = coord
        return

    atom1, atom2, parent, grandparent, offset = BIFURCATIONS[residue.name]

    pre = grand_grandparent(atoms, grandparent)
    if pre is None:
        return

    chi = calculate_dihedral(
        pre,
        atoms[grandparent],
        atoms[parent],
        atoms[atom1],
    )
    length = BOND_LENGTHS.get((parent, atom2))
    bond_angle = BOND_ANGLES.get((grandparent, parent, atom2))

    coord = place_atom(
        pre,
        atoms[grandparent],
        atoms[parent],
        length,
        bond_angle,
        chi + offset,
    )
    residue.get_atom(atom2).set_coor(coord)
    atoms[atom2] = coord


def grand_grandparent(atoms, grandparent):
    chain = ["N", "CA", "CB", "CG", "CD", "NE", "CZ"]
    if grandparent in chain:
        index = chain.index(grandparent)
        if index > 0:
            grand_grandparent_name = chain[index - 1]
            return atoms.get(grand_grandparent_name)

    return None


def calculate_dihedral(a, b, c, d):
    b1 = b - a
    b2 = c - b
    b3 = d - c

    n1 = normalize(np.cross(b1, b2))
    n2 = normalize(np.cross(b2, b3))
    m = np.cross(n1, normalize(b2))

    x = np.dot(n1, n2)
    y = np.dot(m, n2)

    return np.degrees(np.arctan2(y, x))


def place_TRP(residue, atoms, chi2):
    CA = atoms["CA"]
    CB = atoms["CB"]
    CG = atoms["CG"]
    CD1 = atoms["CD1"]

    CD2 = place_atom(
        CA,
        CB,
        CG,
        BOND_LENGTHS[("CG", "CD2")],
        BOND_ANGLES[("CB", "CG", "CD2")],
        chi2 + 180.0,
    )
    residue.get_atom("CD2").set_coor(CD2)
    atoms["CD2"] = CD2

    NE1 = place_atom(
        CB,
        CG,
        CD1,
        BOND_LENGTHS[("CD1", "NE1")],
        BOND_ANGLES[("CG", "CD1", "NE1")],
        180.0,
    )
    residue.get_atom("NE1").set_coor(NE1)
    atoms["NE1"] = NE1

    CE2 = place_atom(
        CG,
        CD1,
        NE1,
        BOND_LENGTHS[("NE1", "CE2")],
        BOND_ANGLES[("CD1", "NE1", "CE2")],
        180.0,
    )
    residue.get_atom("CE2").set_coor(CE2)
    atoms["CE2"] = CE2

    CE3 = place_atom(
        CB,
        CG,
        CD2,
        BOND_LENGTHS[("CD2", "CE3")],
        BOND_ANGLES[("CG", "CD2", "CE3")],
        180.0,
    )
    residue.get_atom("CE3").set_coor(CE3)
    atoms["CE3"] = CE3

    CZ2 = place_atom(
        CD1,
        NE1,
        CE2,
        BOND_LENGTHS[("CE2", "CZ2")],
        BOND_ANGLES[("NE1", "CE2", "CZ2")],
        180.0,
    )
    residue.get_atom("CZ2").set_coor(CZ2)
    atoms["CZ2"] = CZ2

    CZ3 = place_atom(
        CG,
        CD2,
        CE3,
        BOND_LENGTHS[("CE3", "CZ3")],
        BOND_ANGLES[("CD2", "CE3", "CZ3")],
        180.0,
    )
    residue.get_atom("CZ3").set_coor(CZ3)
    atoms["CZ3"] = CZ3

    CH2 = place_atom(
        NE1,
        CE2,
        CZ2,
        BOND_LENGTHS[("CZ2", "CH2")],
        BOND_ANGLES[("CE2", "CZ2", "CH2")],
        180.0,
    )
    residue.get_atom("CH2").set_coor(CH2)
    atoms["CH2"] = CH2


def build_backbone(residue, previous, phi, psi):
    omega = OMEGA["trans"]["angle"]

    new_N = place_atom(
        previous[0],
        previous[1],
        previous[2],
        BOND_LENGTHS[("C", "N")],
        BOND_ANGLES[("CA", "C", "N")],
        omega,
    )
    new_CA = place_atom(
        previous[1],
        previous[2],
        new_N,
        BOND_LENGTHS[("N", "CA")],
        BOND_ANGLES[("C", "N", "CA")],
        phi,
    )
    new_C = place_atom(
        previous[2],
        new_N,
        new_CA,
        BOND_LENGTHS[("CA", "C")],
        BOND_ANGLES[("N", "CA", "C")],
        psi,
    )
    new_O = place_atom(
        new_N,
        new_CA,
        new_C,
        BOND_LENGTHS[("C", "O")],
        BOND_ANGLES[("CA", "C", "O")],
        0.0,
    )

    residue.get_atom("N").set_coor(new_N)
    residue.get_atom("CA").set_coor(new_CA)
    residue.get_atom("C").set_coor(new_C)
    residue.get_atom("O").set_coor(new_O)

    return [new_N, new_CA, new_C]


def build_residue_clashes(residue, built, previous, max_backbone=50):
    phi, psi = sample_phi_psi()
    new_previous = build_backbone(residue, previous, phi, psi)

    if try_build_sidechain(residue, built):
        return new_previous, True, "chi"

    for _attempt in range(max_backbone):
        phi, psi = sample_phi_psi()
        new_previous = build_backbone(residue, previous, phi, psi)

        if try_build_sidechain(residue, built):
            return new_previous, True, "backbone"

    return new_previous, False, "failed"


def initialize_first_residue(protein):
    if not protein.residues:
        raise ValueError("La proteína debe contener al menos un residuo")

    N = np.array([0.0, 0.0, 0.0])
    CA = np.array([
        BOND_LENGTHS[("N", "CA")],
        0.0,
        0.0,
    ])
    angle = np.radians(BOND_ANGLES[("N", "CA", "C")])
    C = np.array([
        CA[0] + BOND_LENGTHS[("CA", "C")] * np.cos(angle),
        BOND_LENGTHS[("CA", "C")] * np.sin(angle),
        0.0,
    ])

    protein.residues[0].get_atom("N").set_coor(N)
    protein.residues[0].get_atom("CA").set_coor(CA)
    protein.residues[0].get_atom("C").set_coor(C)

    O = place_atom(
        N,
        CA,
        C,
        BOND_LENGTHS[("C", "O")],
        BOND_ANGLES[("CA", "C", "O")],
        0.0,
    )
    protein.residues[0].get_atom("O").set_coor(O)

    try_build_sidechain(protein.residues[0], [])
    return [N, CA, C], [protein.residues[0]]


def init_random_structure(protein):
    previous, built_residues = initialize_first_residue(protein)

    for residue in protein.residues[1:]:
        previous, success, level = build_residue_clashes(
            residue,
            built_residues,
            previous,
        )

        if not success:
            print(f"{residue}: no se encontró conformación sin clashes")
        else:
            print(f"{residue}: aceptado via {level}")

        built_residues.append(residue)
