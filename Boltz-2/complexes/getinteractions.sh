mkdir -p plip_out pdbout
for f in *.cif; do
  [ -e "$f" ] || continue
  base="${f%.cif}"
  pdb_file="pdbout/${base}.pdb"

  echo "Processing $f"
  gemmi convert "$f" "$pdb_file"
  plip -f "$pdb_file" -t -o "plip_out/"
done