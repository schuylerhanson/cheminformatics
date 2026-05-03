from rdkit import Chem
from rdkit.Chem import Draw, AllChem
from pathlib import Path
import deepchem as dc

draw_molecule = False

path = Path.cwd()
target_dir = path
while target_dir.name != 'cheminformatics':
    target_dir = target_dir.parent


mol = Chem.MolFromSmiles('C1CCCCC1')
mol_name = 'cyclohexane'
mol = Chem.AddHs(mol)
if draw_molecule:
    Draw.MolToFile(mol, "{}/mol_drawings/{}_mol.png".format(target_dir, mol_name), size=(300, 250))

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

print(energies)


