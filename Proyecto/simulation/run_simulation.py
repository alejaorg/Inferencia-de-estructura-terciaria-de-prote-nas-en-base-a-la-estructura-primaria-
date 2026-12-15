import sys
import os

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
src = os.path.abspath(os.path.join(BASE_DIR, '..', 'src'))
sys.path.insert(0, src)

from proteinfold.models import Protein
from proteinfold.energy import Energy, EnergyModel
from proteinfold.optimization import Annealing
from proteinfold.io import export_pdb
from proteinfold.configuration import get_project_paths

import time

start = time.time()

p = Protein("FVNQHLCGSHLVEALYLVCGERGFFYTPKT")
p.init_random_structure()
        
model = EnergyModel()   
e = Energy(model)
energy = e.getEnergies(p)
optimization = Annealing(e, T0=10.0, alpha=0.995, steps=1500, seed=12345)
best_p, best_E, history = optimization.run(p)

print("\n=== FINAL RESULT ===")

paths = get_project_paths()
DATA_DIR = paths.generated

export_pdb(best_p, "prueba_cadenaB_insulina_presentacion", paths.data)
print(f"Total time: {time.time() - start:.2f}s")


