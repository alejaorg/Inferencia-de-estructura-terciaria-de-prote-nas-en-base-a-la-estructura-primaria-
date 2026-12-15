from dataclasses import dataclass
from typing import List

from protein_core import Protein


@dataclass
class OptimizationResult:
    protein: Protein
    energy: float
    history: List[float]
