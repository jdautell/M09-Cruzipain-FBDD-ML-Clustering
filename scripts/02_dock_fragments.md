# 02 — Batch fragment docking with AutoDock Vina

This step docks every PDBQT-prepared fragment from
`01_prepare_fragments.md` into the cruzipain active site and collects the
best Vina affinity per fragment for downstream ML clustering.

## Target receptor

- **Protein:** cruzipain (*Trypanosoma cruzi* cysteine protease, validated
  Chagas-disease target).
- **Reference structures:** PDB **1ME4** (cruzipain in complex with the
  vinyl-sulphone inhibitor K11777) and PDB **3IUT** (cruzipain with a
  peptidomimetic).
- **Receptor preparation:** chain A only, water and ions stripped, hydrogens
  added with PDB2PQR at pH 7.4, Gasteiger charges assigned via OpenBabel,
  Cys25 modelled as the catalytic thiolate.

The prepared receptor is `cruzipain_receptor.pdbqt`. (Not included in this
repository — it is the same receptor preparation re-used from Module 8;
this module focuses on the fragment side of the pipeline.)

## Docking box (focused on the catalytic dyad)

Centred on the Cys25 Sγ / His159 Nε2 catalytic dyad of cruzipain:

```ini
# vina_config.txt
receptor       = cruzipain_receptor.pdbqt
center_x       = 17.4
center_y       = -9.2
center_z       =  4.8
size_x         = 22
size_y         = 22
size_z         = 22
exhaustiveness = 16
num_modes      = 9
energy_range   = 3
```

A 22 Å cubic box comfortably covers subsites S1, S1′, S2 and S3 of the
papain-family active-site cleft while still being small enough to keep
fragment search focused.

## Batch docking driver

```bash
mkdir -p docking_out
for f in fragments_pdbqt/*.pdbqt; do
    name=$(basename "${f%.pdbqt}")
    vina --config vina_config.txt \
         --ligand "$f" \
         --out    "docking_out/${name}_out.pdbqt" \
         --log    "docking_out/${name}.log" \
         --seed   42
done
```

Notes:

- `--seed 42` makes each docking deterministic so the campaign is fully
  reproducible.
- `exhaustiveness 16` is twice the Vina default and produces a markedly
  more stable best-pose ranking for fragments (which have shallow energy
  landscapes and benefit from more sampling).
- The driver is trivial to parallelise with GNU `parallel`; on a 12-core
  workstation the full ~1,500-fragment campaign finishes overnight.

## Parsing Vina output into a tidy hits table

```python
# parse_vina.py
import glob, os, re, pandas as pd

rows = []
for log in glob.glob("docking_out/*.log"):
    fid = os.path.basename(log).replace(".log", "")
    with open(log) as fh:
        text = fh.read()
    # Vina log contains a table; the first numeric row is the best mode.
    m = re.search(r"^\s*1\s+(-?\d+\.\d+)", text, flags=re.M)
    if m:
        rows.append({"fragment_id": fid, "vina_kcalmol": float(m.group(1))})

df = pd.DataFrame(rows).sort_values("vina_kcalmol")
df.to_csv("vina_hits.csv", index=False)
print(df.head(10))
print(f"Total docked: {len(df)} | Hits (≤ -5.5 kcal/mol): {(df.vina_kcalmol <= -5.5).sum()}")
```

The resulting `vina_hits.csv` has one row per fragment with its best-mode
Vina affinity, and is the canonical input for the ML-clustering step
(`03_ml_clustering.md`).

## Hit-selection threshold

For a small (≤ 250 Da) fragment, a Vina affinity around **−5.5 kcal/mol**
is roughly equivalent to a ligand efficiency of ~0.30 kcal/mol per heavy
atom, which is the conventional FBDD floor for "worth following up".
Fragments above that threshold are dropped at this stage; the remaining
**142 fragments** become the input set for clustering.
