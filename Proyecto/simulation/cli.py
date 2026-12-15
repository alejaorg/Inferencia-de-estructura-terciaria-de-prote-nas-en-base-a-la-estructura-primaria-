import os
import sys

"""
Available modes: 
    build
    view
    compare
    pipeline
    
    build example: python cli.py build ACDPE --steps 100 --seed 123 -o resultado.pdb
    
    Params: 
        sequence: sequence to optimice 
        -o, --output: name for the generated PDB file
        --temperature: starting temperature for the annealing algorithm
        --alpha: cooling factor for the annealing algorithim 
        --steps: number of iterations
        --seed: seed to replicate the results 
        
    view example: python cli.py view ".\Proyecto\data\protein.pdb" --style full --color residue
    
    Params: 
        pdb: PDB file to view 
        --style: type of representation (backbone, ribbon, spheres, sticks, ca_spheres, full)
        --color: type of coloration (chain, elements, residue)
        --background: darkness of the background
        
    compare example: python cli.py compare "./PDB1.pdb" "./PDB2.pdb"
    
    pipeline example: python cli.py pipeline
"""

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR = os.path.abspath(os.path.join(BASE_DIR, ".."))
SRC_DIR = os.path.join(PROJECT_DIR, "src")
sys.path.insert(0, SRC_DIR)

from proteinfold.cli.main import main

if __name__ == "__main__":
    main()
