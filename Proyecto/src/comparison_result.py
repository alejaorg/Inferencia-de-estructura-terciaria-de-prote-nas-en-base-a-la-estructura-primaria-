from dataclasses import dataclass


@dataclass(frozen=True)
class ComparisonResult:
    rmsd: float
    similarity: float
    compared_atoms: int
