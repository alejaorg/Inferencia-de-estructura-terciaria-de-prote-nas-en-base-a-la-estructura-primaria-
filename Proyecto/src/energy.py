import numpy as np
from energy_terms import bond_term, hydrophobic_term, local_term, non_local_term

class Energy:
    
    def __init__(self, model):
        self.model = model
                
    def getEnergies(self, protein):
        
        terms = {
            "bond" : self.bond(protein) * self.model.weights["bond"],
            "local" : self.local(protein) * self.model.weights["local"],
            "nonlocal" : self.non_local(protein) * self.model.weights["non_local"],
            "hydrophobic" : self.hydrophobic(protein) * self.model.weights["hydrophobic"] 
        }
        
        total = sum(terms.values())
        
        return total, terms

    def bond(self, protein):
        return bond_term(protein, self.model)

    def local(self, protein):
        return local_term(protein, self.model)
    
    def non_local(self, protein):
        return non_local_term(protein, self.model)
    
    def hydrophobic(self, protein):
        return hydrophobic_term(protein, self.model)
        