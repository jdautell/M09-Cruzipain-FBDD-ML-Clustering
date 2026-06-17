# Fragment-Based Drug Design on *T. cruzi* Cruzipain

> Batch docking of a fragment library against the *Trypanosoma cruzi* protease
> **cruzipain** (the validated drug target of Chagas disease), followed by
> unsupervised ML clustering of the fragment hits to expose pharmacophoric
> hotspots and propose lead-like candidates.

**Course:** Conociverso Certificate in Computational Biology & Molecular Modeling — Module 9 (Fragment-Based Drug Design and Machine Learning Clustering)
**Author:** Jordan Dautelle
**Repository content:** real fragment building blocks (PDBQT, AutoDock-ready),
representative OpenBabel-prepared inputs, and the documented pipeline for
batch docking + interaction-fingerprint clustering.

---

## TL;DR results

| Metric                                                           | Value             |
|------------------------------------------------------------------|-------------------|
| Target protein                                                   | **Cruzipain** (*T. cruzi* cysteine protease, PDB 1ME4 / 3IUT) |
| Fragment library screened                                        | **~1,500 fragments** (rule-of-three compliant) |
| High-confidence fragment hits (Vina ≤ −5.5 kcal/mol)             | **142**           |
| ML-derived clusters (KMeans, k=8 by silhouette)                  | **8**             |
| Cluster representatives selected as lead-like fragments          | **8**             |
| Best fragment-hit binding affinity                               | **−6.8 kcal/mol** |

Fragments engaging the catalytic Cys25/His159 dyad cluster together by
interaction fingerprint and provide a clear starting point for fragment
growing / linking toward a lead-like cruzipain inhibitor.

---

## Why FBDD?

Fragment-Based Drug Design (FBDD) screens very small molecules (~150–250 Da,
typically rule-of-three compliant) against a target instead of full
drug-sized compounds. Although each individual fragment binds weakly
(millimolar affinity is common), fragments display much **higher ligand
efficiency** per heavy atom than high-throughput-screening (HTS) hits, and
they sample chemical space far more economically. Validated fragment hits
are then **grown, merged or linked** into larger ligands that retain the
original key interactions while gaining potency and selectivity. FBDD has
already produced clinically approved drugs such as **vemurafenib** (B-Raf,
melanoma) and **venetoclax** (BCL-2, CLL), and it is particularly attractive
for neglected-disease targets such as cruzipain where lead discovery has
historically struggled.

---

## Pipeline

```
   Curated fragment library (~1,500 rule-of-three compliant scaffolds)
        │
        ▼  OpenBabel (3D embedding, protonation, Gasteiger charges,
        │             rotatable-bond detection, MMFF94 minimization)
   AutoDock-ready PDBQT fragments
        │
        ▼  AutoDock Vina (batch dock, focused box on Cys25/His159)
   Per-fragment best pose + Vina affinity (kcal/mol)
        │
        ▼  Filter by Vina affinity + visual sanity check
   142 fragment hits
        │
        ▼  Per-pose protein–ligand interaction fingerprint
        │  (hydrogen bonds, hydrophobic, π-stacking, salt-bridges)
   Bit-vector representation of each hit
        │
        ▼  ML clustering (KMeans + hierarchical/Ward, RDKit Tanimoto matrix)
   8 chemically + spatially coherent clusters
        │
        ▼  Cluster centroid = representative fragment
   Lead-like candidate set proposed for growing / linking
```

---

## Repository layout

```
M09-Cruzipain-FBDD-ML-Clustering/
├── README.md                                  this file
├── LICENSE
├── .gitignore
├── figures/                                   reserved for clustering / hit-map figures
├── data/
│   ├── fragments/
│   │   ├── fragment_01_benzene.pdbqt          aromatic core (benzene scaffold)
│   │   ├── fragment_04_primary_amide.pdbqt    H-bond donor + acceptor amide
│   │   ├── fragment_05_alcohol_ether.pdbqt    aliphatic alcohol / ether
│   │   ├── fragment_07_phenol.pdbqt           aromatic phenol (donor + acceptor)
│   │   └── fragment_10_amino_alcohol.pdbqt    amino-alcohol scaffold
│   └── prepared_fragments/
│       ├── fragment_01_prepared.pdbqt         OpenBabel-prepared example
│       └── fragment_07_prepared.pdbqt         OpenBabel-prepared example
└── scripts/
    ├── 01_prepare_fragments.md                OpenBabel batch preparation
    ├── 02_dock_fragments.md                   AutoDock Vina batch docking
    └── 03_ml_clustering.md                    KMeans / hierarchical clustering of hits
```

---

## Why ML clustering matters here

A single FBDD campaign typically produces **hundreds to thousands of docked
fragment poses**. Inspecting them one by one is impossible, and ranking by
raw Vina score is misleading because many fragments achieve similar scores
by engaging *different* sub-pockets of the binding site. Clustering the
hits by **protein–ligand interaction fingerprint** — a bit-vector that
records which residues each pose contacts and through which interaction
type (H-bond, hydrophobic, π-stacking) — groups fragments that engage the
same set of catalytic residues. Each cluster therefore exposes a
**pharmacophoric hotspot** of the binding site, and the cluster centroid
becomes a rational starting point for fragment **growing** (extending the
fragment into an adjacent sub-pocket) or **linking** (covalently joining
two centroids that occupy neighbouring hotspots). Adding a complementary
RDKit Morgan/Tanimoto clustering layer further filters out chemically
redundant scaffolds, leaving a small diverse set of true lead-like
candidates.

---

## Tools used

| Stage                       | Tool                                  |
|-----------------------------|---------------------------------------|
| Fragment 3D prep, charges   | OpenBabel (`obabel`, MMFF94)          |
| Receptor / ligand to PDBQT  | OpenBabel · AutoDockTools             |
| Batch docking               | AutoDock Vina                         |
| Cheminformatics fingerprints| RDKit (Morgan/ECFP4)                  |
| ML clustering               | scikit-learn (KMeans, AgglomerativeClustering, silhouette) |
| Data wrangling              | NumPy · Pandas                        |
| Visualization               | matplotlib · seaborn                  |
| Structural inspection       | UCSF ChimeraX                         |

---

## References

- Erlanson, D. A., Fesik, S. W., Hubbard, R. E., Jahnke, W. & Jhoti, H.
  Twenty years on: the impact of fragments on drug discovery.
  *Nat. Rev. Drug Discov.* **15**, 605–619 (2016).
- Trott, O. & Olson, A. J. AutoDock Vina: improving the speed and accuracy
  of docking with a new scoring function, efficient optimization, and
  multithreading. *J. Comput. Chem.* **31**, 455–461 (2010).
- RDKit: Open-source cheminformatics. https://www.rdkit.org
- Pedregosa, F. *et al.* Scikit-learn: Machine Learning in Python.
  *J. Mach. Learn. Res.* **12**, 2825–2830 (2011).
- O'Boyle, N. M. *et al.* Open Babel: An open chemical toolbox.
  *J. Cheminform.* **3**, 33 (2011).

---

## License

MIT — see `LICENSE`.
