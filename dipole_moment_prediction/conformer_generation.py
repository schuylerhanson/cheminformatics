from rdkit import Chem
from rdkit.Chem import Draw, AllChem
import matplotlib.pyplot as plt


## Define molecule
mol = Chem.MolFromSmiles('C1=CC=CN=C1')

## Draw image of molecule, w/o hydrogens
mol_name = 'pyridine'
Draw.MolToFile(mol, "{}_mol.png".format(mol_name), size=(300, 250))

## Optimize geometry
mol = Chem.AddHs(mol)

## Test EmbedConf to see if returns lowest energy conformer as default
mol2 = mol
AllChem.EmbedMolecule(mol2, AllChem.ETKDG())
AllChem.MMFFOptimizeMolecule(mol2)
prop_mol2 = AllChem.MMFFGetMoleculeProperties(mol2)
ff_mol2 = AllChem.MMFFGetMoleculeForceField(mol2, prop_mol2)
energy_mol2 = ff_mol2.CalcEnergy()
print('energy_mol2:', energy_mol2)


## Generate multiple conformers
conf_ids = AllChem.EmbedMultipleConfs(
    mol,
    numConfs=20,
    params=AllChem.ETKDG()
)

energies = []
for cid in conf_ids:
    AllChem.MMFFOptimizeMolecule(mol, confId=cid)
    props = AllChem.MMFFGetMoleculeProperties(mol)
    ff = AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)
    energies.append((cid, ff.CalcEnergy()))

print(sorted(energies, key=lambda x: x[1])[:5])


