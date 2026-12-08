python

from pymol import cmd
import numpy as np
import csv

name = "13c5"

# ============================================================
# CONFIGURATION
# ============================================================

# Dimer composition
dimer1_chains = ["A", "A-2"]
dimer2_chains = ["B", "B-2"]

# Interface residues to monitor
# These are CA-based monitoring positions, not an exhaustive
# definition of the TTR dimer-dimer interface.
interface_residues = [20, 18, 19, 21, 22, 49, 50, 51]

# ============================================================
# SELECTIONS
# ============================================================

dimer1 = (
    f"{name} and chain A+A-2 and name CA"
)

dimer2 = (
    f"{name} and chain B+B-2 and name CA"
)

# Original residue-20 measurement
res20_A = f"{name} and chain A and resi 20 and name CA"
res20_B = f"{name} and chain B and resi 20 and name CA"

# Interface CA selections
interface_A = (
    f"{name} and chain A and resi "
    + "+".join(map(str, interface_residues))
    + " and name CA"
)

interface_B = (
    f"{name} and chain B and resi "
    + "+".join(map(str, interface_residues))
    + " and name CA"
)

# ============================================================
# DISTANCE FUNCTION
# ============================================================

def centroid_distance(selection1, selection2, state):

    coords1 = cmd.get_coords(selection1, state=state)
    coords2 = cmd.get_coords(selection2, state=state)

    if coords1 is None or coords2 is None:
        return float("nan")

    if len(coords1) == 0 or len(coords2) == 0:
        return float("nan")

    centroid1 = np.mean(coords1, axis=0)
    centroid2 = np.mean(coords2, axis=0)

    return float(np.linalg.norm(centroid1 - centroid2))


def mean_interface_distance(selection1, selection2, state):

    coords1 = cmd.get_coords(selection1, state=state)
    coords2 = cmd.get_coords(selection2, state=state)

    if coords1 is None or coords2 is None:
        return float("nan")

    if len(coords1) != len(coords2):
        return float("nan")

    distances = np.linalg.norm(coords1 - coords2, axis=1)

    return float(np.mean(distances))


# ============================================================
# PROCESS ALL FRAMES
# ============================================================

total_frames = cmd.count_states(name)

output_file = f"TTR_distances_{name}.csv"

with open(output_file, "w", newline="") as f:

    writer = csv.writer(f)

    writer.writerow([
        "Frame",
        "Dimer_Centroid_Distance_A",
        "Residue20_Distance_A",
        "Interface_Mean_CA_Distance_A"
    ])

    for frame in range(1, total_frames + 1):

        centroid_dist = centroid_distance(
            dimer1, dimer2, frame
        )

        res20_dist = cmd.get_distance(
            res20_A, res20_B, state=frame
        )

        interface_dist = mean_interface_distance(
            interface_A, interface_B, frame
        )

        writer.writerow([
            frame,
            round(centroid_dist, 3),
            round(res20_dist, 3),
            round(interface_dist, 3)
        ])

print("Analysis complete!")
print("Frames:", total_frames)
print("Saved:", output_file)
print("Centroid distance:", centroid_dist)
python end