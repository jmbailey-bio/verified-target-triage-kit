# verified-target-triage-kit

[![Toolkit CI](https://github.com/jmbailey-bio/verified-target-triage-kit/actions/workflows/ci.yml/badge.svg)](https://github.com/jmbailey-bio/verified-target-triage-kit/actions/workflows/ci.yml)
[![Research Portal](https://img.shields.io/badge/3D_Atlas_Portal-jmbailey-bio.github.io-2563EB)](https://jmbailey-bio.github.io)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0000--6433--5772-A6CE39)](https://orcid.org/0009-0000-6433-5772)

Open-source computational pharmacology toolkit and continuously updated **Unified Multi-Target Translational Atlases** powering the [jmbailey-bio](https://github.com/jmbailey-bio) open research enterprise.

## Install (Zero External Dependencies)
```bash
pip install git+https://github.com/jmbailey-bio/verified-target-triage-kit.git
```

## Included Python Modules (`verified_target_triage`)
- `fetch_openfda_json` & `haldane_or_ci95`: Strict OpenFDA FAERS client (`NOT_FOUND` -> `0`; `ENDPOINT_NOT_FOUND` -> `RuntimeError`) + Woolf/Haldane 95% CI odds ratios.
- `compute_atom_sasa` & `fibonacci_sphere`: Deterministic 160-point Fibonacci-sphere Shrake-Rupley SASA (`1.40 Å` water probe) for 3D PDB exit-vector & surface-lysine ranking.
- `ACADEMIC_PRINT_CSS`, `fmt_minus`, `nowrap_ci`, `nowrap_sci`: Publication-ready academic PDF formatting helpers.

## Unified Open Atlases (`datasets/` · Snapshot `2026.12.7`)
| Dataset | Rows | Provenance |
| :--- | ---: | :--- |
| [`datasets/MASTER_FAERS_ATLAS.csv`](datasets/MASTER_FAERS_ATLAS.csv) | `26,660` rows | Provenance-tagged (`source_topic`, `source_doi`) |
| [`datasets/MASTER_SASA_ATLAS.csv`](datasets/MASTER_SASA_ATLAS.csv) | `27,556` rows | Provenance-tagged (`source_topic`, `source_doi`) |
| [`datasets/MASTER_PROTAC_ATLAS.csv`](datasets/MASTER_PROTAC_ATLAS.csv) | `563` rows | Provenance-tagged (`source_topic`, `source_doi`) |
| [`datasets/MASTER_DEPMAP_ATLAS.csv`](datasets/MASTER_DEPMAP_ATLAS.csv) | `5,403` rows | Provenance-tagged (`source_topic`, `source_doi`) |

Every row preserves its exact `source_topic` and live Zenodo `source_doi` so external researchers can trace every value back to its primary study and raw analysis script.
