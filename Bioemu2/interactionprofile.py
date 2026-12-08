import MDAnalysis as mda
import prolif as plf
import pandas as pd
from rdkit import Chem

import numpy as np
from scipy.spatial.distance import cdist
from pathlib import Path

import os
import tempfile
from pdbfixer import PDBFixer
from openmm.app import PDBFile

import matplotlib.pyplot as plt

cif = Path("4hydroxy.cif")
xtc = "4hydroxy.xtc"
lig="UNK"

offset=9

# IMPORTANT: No escaping before the parentheses
smiles = "CC(C)c1ccc(CN[N-]C(=O)c2ccc([O-])cc2)cc1"

u = mda.Universe(cif, xtc)

ligand = u.select_atoms(f"resname {lig}")
protein = u.select_atoms("protein")
protein.residues.resids += offset

# Reference chemical structure
ref = Chem.MolFromSmiles(smiles)

if ref is None:
    raise ValueError("Invalid reference SMILES")

ref_heavy = Chem.RemoveHs(ref)


def ligmol_h_add(lig_ag):

    atoms = lig_ag.select_atoms("not element H")
    coords = atoms.positions.astype(float)

    # Reference molecule
    ref = Chem.MolFromSmiles(smiles)
    if ref is None:
        raise ValueError("Invalid SMILES")

    ref = Chem.RemoveHs(ref)

    # Build coordinate-derived adjacency graph
    distances = cdist(coords, coords)

    pt = Chem.GetPeriodicTable()
    radii = [pt.GetRcovalent(a.element.capitalize()) for a in atoms]
    tolerance = 0.45  # in angstroms

    adjacency = {
        i: [
            j for j in range(len(atoms))
            if i != j and distances[i, j] <= radii[i] + radii[j] + tolerance
        ]
        for i in range(len(atoms))
    }
    # Build reference adjacency graph
    ref_adj = {
        i: [n.GetIdx() for n in atom.GetNeighbors()]
        for i, atom in enumerate(ref.GetAtoms())
    }

    # Match using element and connectivity
    n = len(atoms)
    mapping = [-1] * n
    used = set()

    # Most connected atoms first
    order = sorted(
        range(n),
        key=lambda i: len(adjacency[i]),
        reverse=True
    )

    def search(k):

        if k == n:
            return True

        ci = order[k]
        element = atoms[ci].element.capitalize()

        for ri, ratom in enumerate(ref.GetAtoms()):

            if ri in used:
                continue

            if ratom.GetSymbol() != element:
                continue

            if len(ref_adj[ri]) != len(adjacency[ci]):
                continue

            valid = True

            for cj in adjacency[ci]:

                if mapping[cj] == -1:
                    continue

                if mapping[cj] not in ref_adj[ri]:
                    valid = False
                    break

            if not valid:
                continue

            mapping[ci] = ri
            used.add(ri)

            if search(k + 1):
                return True

            mapping[ci] = -1
            used.remove(ri)

        return False

    if not search(0):
        raise ValueError("No connectivity mapping found")

    # Transfer coordinates to reference topology
    final = Chem.Mol(ref)
    conf = Chem.Conformer(final.GetNumAtoms())

    for ci, ri in enumerate(mapping):
        conf.SetAtomPosition(ri, coords[ci])

    final.RemoveAllConformers()
    final.AddConformer(conf)

    # Verify formal charge
    print("Formula:", Chem.rdMolDescriptors.CalcMolFormula(final))
    print("Formal charge:", Chem.GetFormalCharge(final))
    print("Heavy atoms:", final.GetNumHeavyAtoms())
    print("SMILES:", Chem.MolToSmiles(final, isomericSmiles=True))
    print("Sanitized:", Chem.SanitizeMol(final, catchErrors=True))

    # Add hydrogens
    final_h = Chem.AddHs(final, addCoords=True)

    return plf.Molecule.from_rdkit(final_h)

def protein_h_add(protein_ag, ph=7.4):
    with tempfile.TemporaryDirectory() as tmp:
        raw = os.path.join(tmp, "raw.pdb")
        fixed = os.path.join(tmp, "protein_h.pdb")

        protein_ag.write(raw)
        fixer = PDBFixer(filename=raw)
        fixer.addMissingHydrogens(ph)

        with open(fixed, "w") as f:
            PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)

        prot_u = mda.Universe(fixed)

        # Residue-template bonds instead of distance guessing
        bonds = [(b[0].index, b[1].index) for b in fixer.topology.bonds()]
        prot_u.add_TopologyAttr("bonds", bonds)

        return plf.Molecule.from_mda(prot_u.atoms)

for seg, letter in zip(protein.segments, "ABCD"):
    seg.segid = letter
    seg.atoms.chainIDs = letter

protein=u.select_atoms("protein")

fp=plf.Fingerprint()
results={}
failed={}
for ts in u.trajectory:
    try:
        print(f"Processing frame {ts.frame}...")
        protmol=protein_h_add(protein, ph=7.4)
        ligmol=ligmol_h_add(ligand)
        results[ts.frame]=fp.generate(protmol, ligmol, metadata=True)
    except Exception as e:
        failed[ts.frame]=str(e)

for frame, error in failed.items():
    print(f"Frame {frame}: {error}")

df=plf.to_dataframe(results, fp.interactions, dtype=bool)
df.to_csv(f"{cif.stem}_interaction_profile.csv", index=False)

summary = (df.mean() * 100).unstack("interaction", fill_value=0).round(1)

# Flatten to normal columns: ligand, residue, then one column per interaction
summary = summary.reset_index()
summary.columns.name = None
summary = summary.rename(columns={"protein": "Residue", "ligand": "Ligand"})

summary.to_csv(f"{cif.stem}_interaction_summary.csv", index=False)

fp.ifp=results
ax=fp.plot_barcode(figsize=(10, 8))
ax.figure.savefig(f"{cif.stem}_interaction_barcode.png", dpi=300, bbox_inches="tight")
plt.show()
print(f"{len(results)} frames saved to {cif.stem}_interaction_profile.csv")
