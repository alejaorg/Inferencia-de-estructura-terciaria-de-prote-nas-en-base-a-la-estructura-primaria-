def run_pipeline():
    import os
    import sys

    from pathlib import Path

    simulation_dir = Path(__file__).resolve().parents[3] / "simulation"
    simulation_dir_str = str(simulation_dir)
    if simulation_dir_str not in sys.path:
        sys.path.insert(0, simulation_dir_str)

    import test_pipeline

    return test_pipeline.run_pipeline()
