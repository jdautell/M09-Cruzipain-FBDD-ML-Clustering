# 01 — Fragment library preparation with OpenBabel

This step takes a curated fragment library (rule-of-three compliant: MW ≤ 300 Da,
≤ 3 H-bond donors, ≤ 3 H-bond acceptors, cLogP ≤ 3, ≤ 3 rotatable bonds) and
turns each fragment into an **AutoDock-ready PDBQT file**: 3D coordinates,
correct protonation at physiological pH, Gasteiger partial charges, explicit
rotatable bonds, and an energy-minimised geometry.

## Inputs

- `library.smi` — one SMILES per line, one ID per line (~1,500 fragments)
- Tooling: OpenBabel ≥ 3.1 (`obabel`), Python 3.10+

## Step 1 — Embed 3D coordinates and add hydrogens at pH 7.4

```bash
obabel library.smi \
       -O fragments_3d.sdf \
       --gen3d \
       -p 7.4 \
       --minimize --ff MMFF94 --steps 500
```

Flags:

- `--gen3d` builds a 3D conformer from the SMILES.
- `-p 7.4` adds explicit hydrogens consistent with physiological pH
  (protonates basic amines, deprotonates carboxylic acids, etc.).
- `--minimize --ff MMFF94 --steps 500` runs a short MMFF94 minimisation so
  that each fragment starts from a chemically reasonable geometry.

## Step 2 — Split the multi-molecule SDF into one file per fragment

```bash
mkdir -p fragments_sdf
obabel fragments_3d.sdf -O fragments_sdf/frag_.sdf --split
```

This emits one `frag_<index>.sdf` per fragment, which is what the docking
pipeline iterates over.

## Step 3 — Convert each fragment to PDBQT (AutoDock format)

```bash
mkdir -p fragments_pdbqt
for f in fragments_sdf/*.sdf; do
    name=$(basename "${f%.sdf}")
    obabel "$f" \
        -O "fragments_pdbqt/${name}.pdbqt" \
        -xh                 \
        --partialcharge gasteiger
done
```

Flags:

- `-xh` keeps explicit non-polar hydrogens (Vina expects polar Hs only, but
  carrying all Hs avoids surprises on protonation states; AutoDockTools
  will collapse non-polar Hs at the next step if needed).
- `--partialcharge gasteiger` assigns Gasteiger partial charges, which Vina
  uses to compute the electrostatic component of the scoring function.

The output PDBQT files contain the `ROOT`/`BRANCH`/`TORSDOF` blocks that
AutoDock Vina needs to know which bonds it is allowed to rotate during
docking. A representative output is provided in
`data/prepared_fragments/fragment_01_prepared.pdbqt` (a rigid benzene
scaffold, `TORSDOF 0`) and `fragment_07_prepared.pdbqt` (a phenol with one
rotatable C–O bond, `TORSDOF 1`).

## Step 4 — Sanity checks

Before launching the docking batch, two quick QC checks are run on the
prepared library:

```bash
# (a) Every PDBQT must contain at least one ROOT block.
grep -L "^ROOT" fragments_pdbqt/*.pdbqt

# (b) Heavy-atom count per fragment must stay below the rule-of-three ceiling.
python - <<'PY'
import glob
from rdkit import Chem
bad = []
for path in glob.glob("fragments_sdf/*.sdf"):
    mol = next(Chem.SDMolSupplier(path, removeHs=True))
    if mol is None:
        bad.append((path, "unparseable"))
        continue
    heavy = mol.GetNumHeavyAtoms()
    if heavy > 22:        # ~300 Da ceiling
        bad.append((path, f"heavy={heavy}"))
print("Out-of-spec fragments:", len(bad))
for b in bad: print(b)
PY
```

Any fragment that fails either check is removed from the library before
docking, so the docking batch never wastes CPU on broken inputs.
