import sys
import os


BASE_DIR = os.path.dirname(os.path.abspath(__file__))
src = os.path.abspath(os.path.join(BASE_DIR, '..', 'src'))
sys.path.insert(0, src)


from proteinfold.visualization import ProteinViewer
from proteinfold.configuration import get_project_paths


paths = get_project_paths()
DATA_DIR = paths.generated

viewer = ProteinViewer(os.path.join(DATA_DIR, "Crambin"))
viewer.show(style="full", color_by="residue")