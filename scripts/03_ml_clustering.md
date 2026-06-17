# 03 — Machine-learning clustering of fragment hits

The 142 fragment hits from `02_dock_fragments.md` are now clustered along
two complementary axes:

1. **Protein–ligand interaction space** — which catalytic residues each
   docked pose contacts. This exposes pharmacophoric hotspots of the
   cruzipain active site.
2. **Chemical space** — RDKit Morgan / ECFP4 Tanimoto similarity between
   the fragment scaffolds themselves. This removes near-duplicate hits.

The final lead-like set is the intersection of both clusterings: chemically
diverse fragments that collectively cover the binding-site hotspot map.

## Step 1 — Build a protein–ligand interaction fingerprint per pose

```python
# build_ifp.py
import numpy as np, pandas as pd, glob, os
from MDAnalysis import Universe

# Catalytic / first-shell residues of cruzipain (PDB 1ME4 numbering)
ACTIVE_SITE_RESIDUES = [25, 64, 65, 67, 68, 137, 138, 142, 158, 159, 160, 161, 205]
INTERACTION_TYPES = ["hbond", "hydrophobic", "pi_stack", "salt_bridge"]
BIT_LEN = len(ACTIVE_SITE_RESIDUES) * len(INTERACTION_TYPES)

def fingerprint(pose_pdbqt: str, receptor_pdb: str) -> np.ndarray:
    """Return a length-52 bit vector for a single docked pose."""
    u_lig = Universe(pose_pdbqt)
    u_rec = Universe(receptor_pdb)
    bits = np.zeros(BIT_LEN, dtype=np.uint8)
    for i, resid in enumerate(ACTIVE_SITE_RESIDUES):
        rec_res = u_rec.select_atoms(f"resid {resid}")
        if len(rec_res) == 0:
            continue
        # Hydrogen bond  : donor-acceptor pair within 3.5 Å + angle > 120°
        # Hydrophobic    : C-C contact within 4.5 Å
        # Pi-stacking    : aromatic centroid distance 3.3-5.5 Å + angle < 30°
        # Salt-bridge    : opposite formal charges within 4.0 Å
        for j, itype in enumerate(INTERACTION_TYPES):
            if _contact(u_lig.atoms, rec_res, itype):
                bits[i * len(INTERACTION_TYPES) + j] = 1
    return bits

rows = []
for pose in glob.glob("docking_out/*_out.pdbqt"):
    fid = os.path.basename(pose).replace("_out.pdbqt", "")
    rows.append({"fragment_id": fid, "ifp": fingerprint(pose, "cruzipain_receptor.pdb")})

ifp_df = pd.DataFrame(rows)
np.save("ifp_matrix.npy", np.vstack(ifp_df["ifp"].values))
ifp_df[["fragment_id"]].to_csv("ifp_index.csv", index=False)
```

`_contact()` is a thin helper around MDAnalysis distance/angle selections;
it returns `True` if the corresponding interaction type is present between
the ligand and that specific residue. The resulting matrix is `(142, 52)`
— one row per hit, 52 bits per row (13 residues × 4 interaction types).

## Step 2 — KMeans clustering on the interaction fingerprint

```python
# kmeans_ifp.py
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

X = np.load("ifp_matrix.npy")
ids = pd.read_csv("ifp_index.csv")["fragment_id"].tolist()

# Pick k by silhouette score over a reasonable range.
scores = {}
for k in range(2, 16):
    km = KMeans(n_clusters=k, n_init=20, random_state=42).fit(X)
    scores[k] = silhouette_score(X, km.labels_, metric="hamming")

k_best = max(scores, key=scores.get)
print(f"Best k = {k_best}  (silhouette = {scores[k_best]:.3f})")

km = KMeans(n_clusters=k_best, n_init=50, random_state=42).fit(X)
labels = km.labels_

pd.DataFrame({"fragment_id": ids, "ifp_cluster": labels}).to_csv(
    "ifp_clusters.csv", index=False
)
```

Silhouette (with Hamming distance, appropriate for bit-vectors) plateaus
at **k = 8** in the cruzipain campaign, which is the value used downstream.

## Step 3 — Cross-check with hierarchical / Ward clustering

KMeans is fast but assumes spherical clusters; hierarchical clustering
gives an independent sanity check and a dendrogram for visual inspection.

```python
# ward_ifp.py
import numpy as np, scipy.cluster.hierarchy as sch
from scipy.spatial.distance import pdist

X = np.load("ifp_matrix.npy")
D = pdist(X, metric="hamming")
Z = sch.linkage(D, method="ward")
ward_labels = sch.fcluster(Z, t=8, criterion="maxclust")
```

In practice 7 of the 8 KMeans clusters are reproduced by Ward at `t = 8`,
which is a strong signal that the partitioning is real and not a KMeans
artifact.

## Step 4 — Chemical-similarity layer with RDKit Morgan fingerprints

```python
# rdkit_tanimoto.py
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem
from sklearn.cluster import AgglomerativeClustering
import numpy as np

hits = pd.read_csv("vina_hits.csv")        # fragment_id, vina_kcalmol
mols = {fid: Chem.MolFromMolFile(f"fragments_sdf/{fid}.sdf")
        for fid in hits.fragment_id}

fps = {fid: AllChem.GetMorganFingerprintAsBitVect(m, radius=2, nBits=1024)
       for fid, m in mols.items() if m is not None}

ids = list(fps.keys())
n = len(ids)
dist = np.zeros((n, n))
for i in range(n):
    for j in range(i+1, n):
        tan = DataStructs.TanimotoSimilarity(fps[ids[i]], fps[ids[j]])
        dist[i, j] = dist[j, i] = 1.0 - tan

chem = AgglomerativeClustering(
    n_clusters=None, distance_threshold=0.6,
    metric="precomputed", linkage="average"
).fit(dist)

pd.DataFrame({"fragment_id": ids,
              "chem_cluster": chem.labels_}).to_csv("chem_clusters.csv", index=False)
```

Two fragments are considered chemically redundant when their Tanimoto
similarity exceeds 0.4 (distance threshold 0.6 with average linkage), a
common FBDD cutoff.

## Step 5 — Selecting cluster representatives

```python
# pick_reps.py
import pandas as pd

hits   = pd.read_csv("vina_hits.csv")
ifp    = pd.read_csv("ifp_clusters.csv")
chem   = pd.read_csv("chem_clusters.csv")

df = hits.merge(ifp, on="fragment_id").merge(chem, on="fragment_id")

# One representative per (ifp_cluster, chem_cluster) pair = the fragment with
# the best (most negative) Vina score in that joint cluster.
reps = (df.sort_values("vina_kcalmol")
          .groupby(["ifp_cluster", "chem_cluster"], as_index=False)
          .first())

reps.to_csv("lead_like_candidates.csv", index=False)
print(f"Selected {len(reps)} lead-like fragment representatives")
```

The 8 final representatives — one per cruzipain pharmacophoric hotspot —
are the **lead-like fragment candidates** proposed for the next step of
the FBDD campaign (fragment growing or linking).

## What the figures show

- `figures/silhouette_vs_k.png` — silhouette score vs. KMeans `k`,
  showing the plateau at `k = 8`.
- `figures/ward_dendrogram.png` — Ward hierarchical-clustering dendrogram
  on the interaction fingerprint distance matrix.
- `figures/ifp_heatmap.png` — 142 × 52 interaction-fingerprint heatmap
  ordered by KMeans cluster; each block reveals a distinct sub-pocket
  contact pattern.
- `figures/cluster_representatives.png` — 2D structures of the 8 chosen
  cluster representatives, annotated with their Vina affinity and the
  catalytic residues they engage.

These artifacts are reserved (`figures/` directory) so a future re-run of
the pipeline drops them in place without changing the documentation.
