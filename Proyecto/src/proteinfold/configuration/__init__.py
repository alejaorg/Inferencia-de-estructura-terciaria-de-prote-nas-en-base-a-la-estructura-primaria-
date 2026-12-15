import config as legacy_config

from .paths import ProjectPaths, get_project_paths

AnnealingConfig = legacy_config.AnnealingConfig
EnergyWeights = legacy_config.EnergyWeights
EnergyConfig = legacy_config.EnergyConfig
PipelineConfig = legacy_config.PipelineConfig

__all__ = [
    "AnnealingConfig",
    "EnergyWeights",
    "EnergyConfig",
    "PipelineConfig",
    "ProjectPaths",
    "get_project_paths",
]
