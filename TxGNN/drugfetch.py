
import csv
from tkinter import Tk, filedialog
from pathlib import Path
import requests
import re
import time

last_request = 0

def fetch(url):
    # Use this to process any pubchem request, with retries and rate limiting
    global last_request

    for attempt in range(5):
        elapsed = time.monotonic() - last_request
        if elapsed < 0.21:
            time.sleep(0.21 - elapsed)

        try:
            response = requests.get(url, timeout=30)
            last_request = time.monotonic()

            if response.status_code == 200:
                return response.text.strip()

            if response.status_code == 404:
                print(f"Not found (404): {url}")
                return None

            print(f"HTTP {response.status_code}: {response.text}")

        except requests.exceptions.RequestException as e:
            last_request = time.monotonic()
            print(f"Request error ({attempt + 1}/5): {e}")

        if attempt < 4:
            time.sleep(2 ** attempt)

    return None


root=Tk()
root.withdraw()

inp=Path(filedialog.askopenfilename(title="Open the CSV,TSV file containing DrugBank IDs"))

names=[]
ids=[]
with open(inp, mode="r", newline="") as f:
    reader=csv.reader(f, delimiter="," if inp.suffix==".csv" else "\t")
    header=next(reader)
    print(*header, sep=", ")
    idx=int(input("Type the index of the DrugBank ID row: "))
    nidx=int(input("Type the index of the Drug Name row: "))
    count=0
    for row in reader:
        count+=1
        if count>=40:
            break
        ids.append(row[idx])
        names.append(row[nidx])


cids=[]
smiles=[]
good_cids=[]
tempnames=[]
good_names=[]
count=0
for idx,id in enumerate(ids):

    id=id.strip()
    print(f"Fetching for {id}")

    url=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/sourceid/DrugBank/{id}/cids/TXT"
    cid=fetch(url)

    if cid:
        count+=1
        cids.append(cid)
        tempnames.append(names[idx])
    else:
        print(f"No CID found for {id}")
    if count>=32:
        print("Reached limit of 32 CIDs, stopping further fetches.")
        break

passing_cids=["11001318", "71464713"]
passing_names=["Tafamidis", "Acoramidis"]

for idx,cid in enumerate(cids):
    mw=None
    rbc=None
    url=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/MolecularWeight/TXT"
    url2=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/RotatableBondCount/TXT"
    print(f"Fetching properties for {cid}")
    for _ in range(3):
        mw_text=fetch(url)
        if mw_text is not None:
            mw=mw_text
            break
        print(f"error with cid {cid}")

    for _ in range(3):
        rbc_text=fetch(url2)
        if rbc_text is not None:
            rbc=rbc_text
            break
        print(f"error with cid {cid}")

    if mw is not None and rbc is not None:
        try:
            if float(mw) <= 600 and int(rbc) <= 10:
                passing_cids.append(cid)
                passing_names.append(tempnames[idx])
            else:
                print(f"CID {cid} failed the criteria: MW={mw}, RBC={rbc}")
        except ValueError:
            print(f"Invalid properties for CID {cid}")



for idx,cid in enumerate(passing_cids):
    print(f"Fetching SMILES for {cid}")
    url=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES/TXT"
    for _ in range(3):
        smi=fetch(url)
        if smi:
            smiles.append(smi)
            good_cids.append(cid)
            good_names.append(passing_names[idx])
            break
        print(f"error with cid {cid}")

molcount=0

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize
from dimorphite_dl import protonate_smiles

protsmiles=[]
chooser=rdMolStandardize.LargestFragmentChooser()
generator=AllChem.ETKDGv3()
generator.randomSeed=320

outpath=Path(inp.parent / "sdfs")
outpath.mkdir(parents=True, exist_ok=True)
for idx,smiraw in enumerate(smiles):
    states= protonate_smiles(smiraw, ph_min=7.4, ph_max=7.4, precision=0)
    smi=states[0] if states else smiraw
    mol = Chem.MolFromSmiles(smi)
    protsmiles.append(smi)

    if mol is None:
        print(f"Invalid SMILES for {good_names[idx]}")
        continue

    mol=chooser.choose(mol)
    mol_3d=Chem.AddHs(mol)

    print(f"Generating 3d conformers for {good_names[idx][:30]}")

    confids=AllChem.EmbedMultipleConfs(mol_3d, numConfs=10, params=generator)

    if not confids:
        print(f"Conformer generation failed for {good_names[idx]}")
        continue

    confs=AllChem.MMFFOptimizeMoleculeConfs(mol_3d)
    min_energy_id = min(range(len(confs)), key=lambda i: confs[i][1])

    mol_3d.SetProp("_Name", good_names[idx][:30])
    mol_3d.SetProp("PUBCHEM_COMPOUND_CID", good_cids[idx])

    safe_name = re.sub(r"[\\/*?:\"<>|'\s]+", "-", good_names[idx])[:30].strip("_")

    if not safe_name:
        safe_name="UnknownName"



    print(f"Saving SDF for {good_names[idx][:30]}")
    molcount+=1

    with Chem.SDWriter(outpath / f"{idx}--{safe_name}_CID_{good_cids[idx]}.sdf") as writer:
        writer.write(mol_3d, confId=min_energy_id)

with open(outpath / "cids_smiles_names.csv", mode="w", newline="") as f:
    writer=csv.writer(f)
    writer.writerow(["CID", "IsomericSMILES", "Name"])
    for cid, smi, name in zip(good_cids, protsmiles, good_names):
        writer.writerow([cid, smi, name])

print(f"Total molecules processed: {molcount}")