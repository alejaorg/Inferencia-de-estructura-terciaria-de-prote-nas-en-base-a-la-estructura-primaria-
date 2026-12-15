from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

try:
    from .project_paths import get_project_paths
except ImportError:
    from project_paths import get_project_paths


@dataclass(frozen=True)
class AnnealingConfig:
    temperature: float = 10.0
    alpha: float = 0.995
    steps: int = 1000
    stuck_threshold: int = 150
    seed: Optional[int] = None


@dataclass(frozen=True)
class EnergyWeights:
    bond: float = 1.0
    local: float = 0.8
    non_local: float = 1.2
    hydrophobic: float = 0.5


@dataclass(frozen=True)
class EnergyConfig:
    weights: EnergyWeights = field(default_factory=EnergyWeights)
    bond_k: float = 100.0
    ca_distance: float = 3.8
    sigma: float = 6.5
    epsilon: float = 2.0
    hydrophobic_k: float = 1.0


@dataclass(frozen=True)
class PipelineConfig:
    annealing: AnnealingConfig = field(default_factory=AnnealingConfig)
    energy: EnergyConfig = field(default_factory=EnergyConfig)
    output_directory: Path = field(default_factory=lambda: get_project_paths().generated)
