from rdkit import Chem
from rdkit.Chem import Draw, AllChem

smiles = 'O=C(O)[C@(CO)]C'
mol_name = 'test'

mol = Chem.MolFromSmiles(smiles)

Draw.MolToFile(mol, "mol_drawings/{}_mol.png".format(mol_name), size=(300, 250))