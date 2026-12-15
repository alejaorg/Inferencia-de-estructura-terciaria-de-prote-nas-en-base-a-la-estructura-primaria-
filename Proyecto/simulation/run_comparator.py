import sys
import os


BASE_DIR = os.path.dirname(os.path.abspath(__file__))
src = os.path.abspath(os.path.join(BASE_DIR, '..', 'src'))
sys.path.insert(0, src)


from proteinfold.analysis import compare_structures
from proteinfold.configuration import get_project_paths


paths = get_project_paths()
GENERATED_DATA_DIR = paths.generated
GROUND_DATA_DIR = paths.ground_truth
     

compare_structures(os.path.join(GENERATED_DATA_DIR, "Crambin"), os.path.join(GROUND_DATA_DIR, "1CRN.pdb"))