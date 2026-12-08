import pandas as pd
import json
from pathlib import Path

jsondir=Path(__file__).parent / "boltzout"
jsons = list(jsondir.glob("*_results.json"))

results_list = []
for json_file in jsons:
    with open(json_file, 'r') as f:
        data = json.load(f)
    cid=json_file.stem.split("_results")[0]
    print(f"Processing {cid}")
    # Extract the relevant information
    confidence = f"{data['confidence_scores'][0]:.5f}"
    aff_e = data["affinities"]["E"]
    affpred = float(aff_e["affinity_pred_value"][0])
    affprob= f"{aff_e['affinity_probability_binary'][0]:.5f}"
    ligiptm=f"{data['ligand_iptm_scores'][0]:.5f}"
    cplxiplddt=f"{data['complex_iplddt_scores'][0]:.5f}"
    affic50_nM=10**(3+affpred)
    affpredtext=f"{affic50_nM:.5f}"
    delg=(-(6-affpred))*1.364
    delgtext=f"{delg:.5f}"
    cplxpldd=f"{data['complex_plddt_scores'][0]:.5f}"
    protiptm=f"{data['protein_iptm_scores'][0]:.5f}"
    name=data["Name"]

    # Create a DataFrame
    result = {
        "CID": int(cid),
        "Name": name,
        "confidence": float(confidence),
        "Affinity IC50 (nM)": float(affpredtext),
        "Affinity ΔG (kcal/mol)": float(delgtext),
        "Affinity probability": float(affprob),
        "Ligand iptm": float(ligiptm),
        "Complex iplddt": float(cplxiplddt),
        "Protein iptm": float(protiptm),
        "Complex plddt": float(cplxpldd)
    }

    results_list.append(result)

# Save the DataFrame to a CSV file
csv_file_path = jsondir / "affinities.csv"
df = pd.DataFrame(results_list)
df.to_csv(csv_file_path, index=False)

print(f"Processed and saved affinities to {csv_file_path}")