# Post-processing and rendering code

Code supporting the article

> **Rigid-Wall CFD and One-Way Pressure-Driven Structural Modeling of a Hybrid-Revascularized
> Thoracic Aorta: Peri-Repair Wall Shear and Post-Repair Wall Stress**

This repository contains the post-processing and rendering pipeline used to derive the wall
metrics, zonal statistics, axial profiles and figures reported in the article. It does not
contain patient data, imaging, meshes or raw solver output.

## What is here

| path | contents |
|---|---|
| `code/` | post-processing and rendering scripts |
| `code/figure_factory/` | figure assembly |
| `data/` | colour-scale ranges locked across the PRE/POST comparison |
| `docs/` | interactive OpenFOAM and ANSYS models and supplementary videos V1–V9 (GitHub Pages) |

Principal entry points:

- `wss_battery.py` — the sixteen-metric wall-shear battery (TAWSS, OSI, RRT, ECAP, transWSS,
  WSS angle, CFI, DCI, TSVI, HFR and the POD descriptors)
- `aorta_stats_EN.py` — zonal statistics, area-weighted, with the dividing plane as an argument
- `aorta_axial_profile.py`, `make_axial_comparative.py` — axial profiles through the transition
- `aorta_roi_transition_waveforms.py` — region-of-interest waveforms
- `render_wall_glossy.py`, `render_axial_local.py` — surface rendering with locked ranges
- `convert_wss_to_Pa.py` — kinematic to dynamic wall shear
- `helicity_balance.py` — helicity and LNH

`WSS_metrics_explained.md` defines each metric as implemented.

## What is deliberately not here

- **No patient data.** No imaging, no DICOM, no segmentations, no meshes, and no raw solver
  fields. The interactive models under `docs/` embed reduced, derived fields only.
- **No solver cases.** The OpenFOAM and ANSYS case setups are described in the article's
  Methods; this repository is the analysis layer above them.
- **No HPC orchestration.** Site-specific submission and monitoring scripts are not part of
  the scientific record and are omitted.

## Requirements

Python 3.10 or newer, with `numpy`, `scipy`, `pyvista`, `matplotlib` and `pandas`.
`paraview_wss_peak_extract.py` runs inside ParaView's Python. Output locations are taken from
the `TAA_OUT` environment variable where a script writes files.

## Reproducibility note

The scripts read solver output that is not distributed here, so they are published to make the
analysis auditable rather than to re-run end to end. Each script states the fields it expects.
Area-weighted medians are used throughout; RRT and ECAP are reported as medians rather than
means because they are reciprocal quantities whose area-weighted mean diverges where shear
approaches zero.

## Citation

See `CITATION.cff`. Please cite the article; this repository has its own archived release.

## Licence

Source code (`code/`, and the scripts of the interactive models in `docs/`) is released
under the MIT License; see `LICENSE`.

Derived data (`data/`), the fields and imagery embedded in the interactive models, and the
figures and animations distributed with the article are released under CC BY 4.0;
see `LICENSE-DATA.md`.

All material published here is anonymised and contains no patient identifiers. The
underlying CT studies are not included here and are not covered by either licence; they
are clinical records held in the hospital archive and are available, de-identified, from
the corresponding author on reasonable request.

## Funding

Ministry of Health of the Czech Republic (conceptual development of research organisation,
FNOs/2026); Ministry of Education, Youth and Sports of the Czech Republic, e-INFRA CZ
(ID:90254); computational resources provided by the IT4Innovations National Supercomputing
Centre (Karolina), project fta-26-16.

## Contact

Correspondence through the corresponding author of the article.
