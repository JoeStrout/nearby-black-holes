# Nearby black holes

Sub-projects about the nearest known black holes: **Gaia BH21** (650 ly, in Fornax), announced on 2 December 2026
with ESA's Gaia Data Release 4, and **Gaia BH27** (422 ly, in Hercules), announced a day later. Both are dormant
black holes of about 9–10 solar masses, each found from the wobble of a white-dwarf companion.

**Interactive 3D map:** the `docs/` folder, served by GitHub Pages. It shows the Sun's neighbourhood out to
500 light years, the two black holes, and suggested routes to each with five stops at stars along the way.

| Folder | What it is |
|---|---|
| [`docs/`](docs/) | The website: the 3D map (`index.html`, plain JavaScript, no libraries) and its data (`stars.js`, generated) |
| [`starmap/`](starmap/) | Python that chooses the map's stars and plans the routes |
| [`neighborhood/`](neighborhood/) | A catalogue of about 19,000 major stars within 210 pc (685 ly), from Gaia DR4 and Hipparcos, with names |
| [`data/`](data/) | Gaia DR4 archive rows for BH21 and BH27 |
| [`references.md`](references.md) | Papers, press releases, news coverage, and the catalogue values for both black holes |

Each folder's README explains how its files are made.

## Rebuilding

The Python environment is managed with [micromamba](https://mamba.readthedocs.io/):

    micromamba create -f environment.yml          # creates the gaia-bh21 environment
    micromamba run -n gaia-bh21 python starmap/make_subset.py

## Data credits

- ESA Gaia Data Release 4 (Gaia Collaboration 2026), via the Gaia Archive.
- Hipparcos, new reduction (van Leeuwen 2007).
- Star names: IAU Catalog of Star Names (IAU Working Group on Star Names), and the Yale Bright Star Catalogue,
  5th edition (Hoffleit & Warren 1991).
- Gaia BH21: Gaia Collaboration, Mazeh et al. 2026 (arXiv:2612.04279). Gaia BH27: El-Badry 2026 (arXiv:2612.05617).
