# unfold-protein
A script for generating diverse unfolded protein conformations for protein folding simulations. Only required input is the protein sequence.

# usage

`mamba env create --name unfold-protein -c conda-forge openmm pdbfixer biopython`  
`mamba activate unfold-protein`  
`pip install PeptideBuilder`  

```python
python run.py \
  --sequence "ACDEFGHIKLMNPQRSTVWY" \
  --num_structures 8 \
  --steps 80000 \
  --temp 600 \
  --out_dir output
```
