# Can matter falling into black holes drive cosmic acceleration?

**Version 2 · 26 December 2026 · Exploratory research · Independent review pending**

[Rapport français, 17 pages](Audit-cosmologie-v2.pdf) · [Methods and sources](Research-v2.md) · [Reproduce the analysis](#reproduce-the-analysis) · [First papers](#first-papers)

Miguel Canada proposed that matter might store spacetime and release it during gravitational collapse. This project tests what two mathematical interpretations would require. The calculations establish neither the microscopic premise nor a causal route out of an event horizon.

**Main finding.** With a fixed volume released per kilogram and a falling processing rate, that process alone cannot accelerate expansion. A persistent vacuum component can give late acceleration, but the specified stellar channel falls short. Even converting every unit of stellar mass in the adopted history supplies only **25.62%** of the target at constant unit yield. The rest would need an independently quantified source.

## What changed in version 2

- Replaced a secondary transcription with all 13 DESI DR2 distance measurements in the Cobaya BAO release and their full covariance. The old calculation remains reproducible.
- Integrated expansion and conversion together. The required mass per unit stellar mass formed rises from 3.879 to 3.975 at fixed present matter fraction 0.315.
- Added 40 original Pantheon supernova bins, 40,000 conditional mock BAO catalogues, seven leave-one-sample-out fits and a second numerical method.
- Tested the timing, stellar mass calibration, gas supply and an early impulse. A positive energy transfer also predicts a checkable sign for successive radial-distance slopes.

![Required conversion under five histories and change in the fit after omitting each BAO sample](diagnostic-v2.png)

*Left: the dashed line is the entire mass of newly formed stars. Early multipliers are stress tests above redshift 4. Right: positive values favour the reference after refitting. No omitted sample reverses the ranking.*

## Distance fits

| Comparison | Flat reference | Unit stellar yield | All X from conversion |
|---|---:|---:|---:|
| DESI DR2, 13 distances, minimum χ² | 10.27 | 10.60 | 12.17 |
| Pantheon, 40 bins, minimum χ² | 39.30 | 39.28 | 39.22 |
| Joint minimum χ², 53 measurements | 49.57 | 49.88 | 51.67 |
| Joint present matter fraction | 0.2973 | 0.2937 | 0.2832 |

The full-conversion fit allows a yield greater than one to expose the size of the deficit. It is physically inadmissible if stellar mass is the only supply. The small differences in fit quality do not demonstrate a detection. The analysis uses a late-time flat background and a free acoustic scale, without a CMB likelihood.

## Reproduce the analysis

Tested on Python 3.12. Run from the repository root in an isolated environment. The first two scripts run offline. The optional supernova script reads two pinned public numerical files from the original Pantheon repository if local copies are absent. It never executes downloaded code.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python audit_v2.py
python independent_v2.py
python supernova_v2.py
```

The analysis creates or replaces tables and a figure under `generated-v2/`. Run with assertions enabled. [Research-v2.md](Research-v2.md) gives input revisions, equations, expected outputs, tests and limitations. The independent script uses the same assumptions and inputs with an integral solver and a different method of fitting the amplitude. It is a computational cross-check, not an external scientific review.

## First papers

- [Cosmology.pdf](Cosmology.pdf) develops the two interpretations on a fixed reference clock. Use version 2 for the updated conversion calculation and the distance comparison.
- [Elasticity.pdf](Elasticity.pdf) derives a finite-range force for prescribed isotropic sources. Its interaction law does not establish a microscopic theory of gravity.

To reproduce the first calculations, run `python cosmology.py`, then `python elasticity.py`, then `python check.py`. These generate separate files in the repository root.

## Questions for review

Which independently measured gas reservoir could close the budget without double counting remnants? How would a causal transfer operate before horizon crossing? Can a covariant model predict both its pressure and the surviving free-electron column? [Open a discussion in Issues](https://github.com/mglcan-hash/spacetime-notes/issues) with a reference, equation or reproducible counterexample.

**Contributions.** Miguel Canada supplied the research questions and physical analogies. ChatGPT formulated the models, developed the calculations and code, and drafted the documents. No endorsement or priority is claimed.
