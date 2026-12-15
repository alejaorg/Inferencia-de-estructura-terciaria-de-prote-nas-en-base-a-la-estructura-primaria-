from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class ProjectPaths:
    root: Path

    @property
    def proyecto(self) -> Path:
        return self.root

    @property
    def src(self) -> Path:
        return self.root / "src"

    @property
    def data(self) -> Path:
        return self.root / "data"

    @property
    def generated(self) -> Path:
        return self.root / "generated_data"

    @property
    def ground_truth(self) -> Path:
        return self.root / "ground_truth"

    @property
    def results_csv(self) -> Path:
        return self.root / "resultados_batch.csv"

    @property
    def results_txt(self) -> Path:
        return self.root / "resultados_batch.txt"

    @property
    def protein_list(self) -> Path:
        return self.ground_truth / "proteinas_reales.txt"

    def ensure_output_dirs(self) -> None:
        self.data.mkdir(parents=True, exist_ok=True)
        self.generated.mkdir(parents=True, exist_ok=True)
        self.ground_truth.mkdir(parents=True, exist_ok=True)


def get_project_paths() -> ProjectPaths:
    return ProjectPaths(root=Path(__file__).resolve().parent.parent)
