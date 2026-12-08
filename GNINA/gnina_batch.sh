mkdir -p docked
mkdir -p logs
for f in sdfs/*.sdf; do
    gnina -r 4HIQ.pdb -l "$f" --autobox_ligand o--AG10.sdf --autobox_add 10 --cnn_scoring refinement --exhaustiveness 32 -o "docked/$(basename "$f" .sdf)_out.sdf" --seed 320 --log "logs/$(basename "$f" .sdf).log"
done