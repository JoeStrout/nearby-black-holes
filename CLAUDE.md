# Nearby black holes

This repo (`nearby-black-holes`; it started as `gaia_bh21`) holds several small sub-projects about the
nearest known black holes: **Gaia BH21**, the dormant black hole announced on 2026-12-02 with ESA's Gaia
Data Release 4 (DR4), and **Gaia BH27**, announced a day later.
(It is spelled "BH21", for Black Hole 21. "GH21" is a typo.)

## Quick facts (BH21)

- ~650 ly (~200 pc) away. It was announced as the closest known black hole (the previous record was Gaia BH1, at ~1,560 ly).
  One day later **Gaia BH27** (129 pc, in Hercules, also with a WD companion; El-Badry, arXiv:2612.05617)
  took that title. See references.md.
- Mass ~10 M☉; event horizon ~60 km across.
- Companion is a **white dwarf**. This is the first black hole + white dwarf binary to be confirmed beyond doubt.
- Dormant (not accreting). Gaia found it from the astrometric wobble of the companion.
- It is one of 23 new dormant BHs in DR4, which brings Gaia's total to 26.
- Main paper: Gaia Collaboration, Mazeh et al. 2026, "Gaia DR4: Dormant black holes discovered in binaries",
  arXiv:2612.04279 (local PDF in `papers/`, which is not in git).
- Gaia DR4 (= DR3) source_id **4967649197068254080**.
- Position: RA 02h08m35.559s, Dec -37°22′33.05″ (ICRS, epoch J2017.5), in **Fornax**.
  Proper motion (+49.3, -25.4) mas/yr. G = 18.3.
- Orbit: P = 172.78 d, nearly circular; white dwarf 0.37 M☉ + black hole 10.24 M☉.

All sources, and the full set of catalogue values with the source of each, are in
**[references.md](references.md)**. Add new sources there and note where each number came from. Treat facts from news stories as provisional until the paper or
the archive confirms them.

## Layout

Sub-projects:
- `neighborhood/`: catalogue of major stars within 210 pc (Gaia DR4 + Hipparcos), plus fainter stars in
  corridors toward BH21 and BH27, for a 3D map with routes. Output: `neighborhood/neighborhood_stars.csv`.
  The raw downloads were deleted to keep backups small, so a rebuild must re-download them (~25 min).
  Star names (IAU proper names, Bayer, Flamsteed) come from `neighborhood/star_names.py`.
- `starmap/`: Python that chooses the stars and the routes to the two black holes (`make_subset.py`, `routes.py`)
  for the interactive 3D map. It writes `docs/stars.js`.
- `docs/`: the public website, served by GitHub Pages (only this folder is served). `docs/index.html` is the
  3D map (plain canvas JS, no libraries); `docs/stars.js` is generated, so don't edit it by hand.

- Each sub-project goes in its own subdirectory with a short `README.md` saying what it is.
- Version control: git, default branch `main`. `papers/` (arXiv PDFs) is kept out of git (see `.gitignore`);
  `references.md` links to the papers.
- Data shared by several sub-projects (e.g. archive query results for BH21) goes in `data/` at the
  top level, with a note on the query or URL used to get it.

## Python environment

- Managed with **micromamba** (not venv/pip). The environment is `gaia-bh21`, defined in `environment.yml`.
- Run Python with `micromamba run -n gaia-bh21 python ...`.
- Claude's sandbox can't install packages (PyPI and conda downloads fail SSL checks), so the user
  creates or updates the environment.
- To add a package, add it to `environment.yml` and ask the user to run
  `micromamba update -n gaia-bh21 -f environment.yml`.

## Data sources

- Gaia Archive TAP (works from the sandbox): `https://gea.esac.esa.int/tap-server/tap/sync`.
  Useful tables: `gaiadr4.bh_two_body_orbit`, `gaiadr4.nss_two_body_orbit`, `gaiadr4.gaia_source`,
  `gaiadr4.dr3_neighbourhood`.
- Always keep Gaia `source_id`s as int64/`Int64`. In a float column (pandas does this after a merge or concat
  that leaves blanks, or when reading a CSV with blanks) the 19-digit IDs are silently rounded.
- Anonymous archive queries are cut off after **60 seconds** of run time. Split large queries
  by `source_id` range, which maps to HEALPix sky pixels (`source_id // 2**35` is the level-12 nested pixel), as `neighborhood/gaia_tap.py` does. Splitting by parallax does NOT help, because it still scans the whole table. The archive's ADQL does not support `CASE`.
  The proxy sometimes drops connections, so retry when polling async jobs.

- Gaia Archive (DR4, public): https://gea.esac.esa.int/archive/
- DR4 documentation: https://gea.esac.esa.int/archive/documentation/GDR4/
