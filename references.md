# Gaia BH21: References

Collected 2026-12-04, two days after Gaia DR4 came out (2026-12-02).
Each fact is tagged with where it came from. Press coverage disagrees in places,
so check primary sources (ESA, the DR4 papers, the Gaia Archive) before relying on a number.

## Key facts so far

| Property | Value | Source |
|---|---|---|
| Name | Gaia BH21 | ESA Cosmos DR4 black-holes page; Techlicious |
| Distance | ~650 ly (~200 pc) | ESA Cosmos; ESA press release |
| BH mass | ~10 M☉ (no uncertainty given) | ESA Cosmos |
| Event horizon | ~60 km | ESA Cosmos |
| Companion | White dwarf; "probably already lost its outer layers to the black hole" | ESA Cosmos |
| Significance | Closest known BH at announcement (previous record: Gaia BH1, ~1,560 ly). Gaia BH27 (129 pc) displaced it one day later; see below. First BH + white dwarf pair confirmed beyond doubt (47 Tuc X9 was proposed but never dynamically confirmed) | ESA Cosmos; ESA press release |
| Detection | Astrometric wobble of the companion in Gaia data; it is a dormant (non-accreting) BH | ESA; Techlicious |
| Orbital period | 172.78 ± 0.13 d | Gaia Archive; Mazeh et al. Table |

## Position and catalogue data (Gaia DR4)

Retrieved 2026-12-04 from the Gaia Archive. The raw rows are in `data/bh21_*.csv`.
`gaiadr4.bh_two_body_orbit` is the dedicated table of black holes in binaries; `nss_two_body_orbit` and `gaia_source` hold the same astrometry.

| Property | Value |
|---|---|
| Gaia DR4 source_id | 4967649197068254080 (the DR3 source_id is the same; see `gaiadr4.dr3_neighbourhood`) |
| Archive designation | `Gaia-BH21`; candidate ID `Gaia-BHOI-021`, confidence level 1 |
| RA, Dec (ICRS, epoch J2017.5) | 32.148160428°, -37.375846530° = **02h08m35.559s, -37°22′33.05″** |
| Position uncertainty | σ_RA* 0.215 mas, σ_Dec 0.224 mas |
| Constellation | **Fornax**, about 2.0° north of the Phoenix border (IAU boundaries, checked with astropy 8.0.3 `get_constellation`) |
| Galactic l, b | 249.992°, -70.795° |
| Ecliptic λ, β | 12.283°, -46.481° |
| Parallax | 4.961 ± 0.114 mas (archive); 5.019 ± 0.114 mas after zero-point correction (paper), so ~199 pc / ~650 ly |
| Proper motion | μ_α* = +49.315 ± 0.053, μ_δ = -25.380 ± 0.060 mas/yr |
| Photometry | G = 18.30, BP = 18.41, RP = 18.09, BP-RP = 0.32, M_G = 11.80 |
| Orbit (NSS `Orbital` solution) | P = 172.779 ± 0.129 d, e = 0.030 ± 0.024, a₀ = 6.461 ± 0.092 mas, i = 160.2 ± 4.2°, ω = 47 ± 44°, Ω = 58.9 ± 11.9°, T_peri = -49.6 ± 20.6 d (days relative to J2016.0) |
| Masses | WD M1 = 0.37 (0.34-0.40) M☉ (from an SED fit, then held fixed); BH M2 = 10.24 (9.51-11.03) M☉; astrometric mass function 9.54 M☉ |
| WD properties (paper, Sect. on BH6/10/17/21) | T_eff ≈ 8600 K, log g ≈ 7.43, H-atmosphere (Koester 2010 models). It sits on the upper edge of the WD cooling track, which points to low mass and past mass transfer |

The RA/Dec is the system's centre of mass at epoch J2017.5. Because the black hole is dark, a₀ is the
white dwarf's orbit around that centre. The black hole circles it at only about a₀·M1/M2 ≈ 0.23 mas, which is about the
size of the position error. To get the position at another epoch, apply the proper motion (about 55 mas/yr) and parallax.
Note that the `gaia_source` XP-based astrophysical parameters (teff 6598 K, logg 1.18, mh -3.4,
distance_gspphot 143 pc) assume a single normal star, so they don't apply to a white dwarf. Ignore them.

## Gaia BH27: the new nearest black hole (announced 2026-12-03)

The day after DR4 came out, **Gaia BH27** displaced BH21 as the nearest known BH. Its companion is also a white dwarf.

- **K. El-Badry 2026, "A magnetic white dwarf merger product orbiting the nearest known black hole"**,
  arXiv:2612.05617 (submitted 2026-12-03 to the Open Journal of Astrophysics). https://arxiv.org/abs/2612.05617
  Local PDF in `papers/arXiv-2612.05617.pdf` (not in git). Data (Caltech Box): https://caltech.box.com/s/xad0zfjy4k3f6dkombo0wknhjbwfko0z
- It isn't in the DR4 NSS or BH tables. The 16.3-yr orbit is too long for Gaia alone, so El-Badry found it
  in his own orbit fits to DR4 epoch astrometry. He then combined the Gaia data with 26 years of ground-based astrometry
  (SDSS, CFHT, Pan-STARRS1, DECam, ZTF) and timed the WD's 21.7-min spin period across the orbit.

| Property | Value | Source |
|---|---|---|
| Gaia DR4 source_id | 4557629495620225792 | paper; Gaia Archive |
| RA, Dec (ICRS, J2017.5) | 264.28527987°, +24.33983412° = **17h37m08.467s, +24°20′23.40″** | paper Table 2; matches `gaiadr4.gaia_source` |
| Constellation | **Hercules** (paper; confirmed with astropy `get_constellation`) | |
| Galactic l, b | 48.121°, +26.502° | Gaia Archive |
| Separation from BH21 | 134° (nearly the opposite side of the sky) | computed |
| Parallax / distance | 7.73 ± 0.07 mas (including a +0.053 mas zero-point correction) → **129.4 ± 1.3 pc** (~422 ly) | paper (joint fit) |
| Proper motion | μ_α* = -32.56 ± 0.15, μ_δ = -39.65 ± 0.15 mas/yr | paper (joint fit) |
| Photometry | G = 17.95, BP-RP = -0.27 | paper; archive |
| WD | DQH (carbon atmosphere with hydrogen), magnetic (dipole 3.4 MG), 1.10 ± 0.05 M☉, T_eff 16,260 K, rotation period 1301.576 s. Probably the product of a WD+WD merger, so the system was likely once a triple | paper |
| Orbit | P = 5945 ± 28 d (16.28 yr), e = 0.130 ± 0.005, i = 52.6 ± 0.3°, a = 13.83 au, a₀ = 95.1 mas | paper (Gaia + ground-based) |
| BH mass | 8.88 ± 0.26 M☉ (the companion could also be a BH plus another compact object) | paper |

**Caution:** the `gaiadr4.gaia_source` row (in `data/bh27_gaia_source.csv`) has only a single-star
solution with ruwe = 6.2, and its orbital motion biases it. It gives parallax 8.85 ± 0.42 mas and
proper motion (-52.0, -66.3) mas/yr. Use the paper's values instead. That row's position is the WD's photocentre
at J2017.5. The BH sits about 100 mas away from it on the sky, depending on orbital phase,
because the orbit is wide (13.8 au at 129 pc ≈ 107 mas).

## Primary sources (ESA / Gaia DPAC)

- **ESA press release** (2026-12-02): "Gaia unveils two-billion-star map of our galaxy and beyond".
  Says the closest BH is ~650 ly away with a white dwarf companion. Quotes from C. Mundell, J. Sahlmann (ESA Gaia Project Scientist), A. Vallenari, A. Brown.
  https://www.esa.int/articles/about-us/directorates/science/gaia/gaia-unveils-two-billion-star-map-of-our-galaxy-and-beyond
- **ESA media page** (2026-12-02): "Gaia's new data release reveals 23 dormant black holes". Composite image of all 26 Gaia BHs.
  Credit ESA/Gaia/DPAC; S. Faes & P. Panuzzo.
  https://www.esa.int/media/about-us/directorates/science/gaia/gaia-s-new-data-release-reveals-23-dormant-black-holes
- **ESA Cosmos "Gaia DR4: Black holes" story** (2026-12-02), by T. Roegiers with P. Panuzzo & Ł. Wyrzykowski.
  The best primary write-up of BH21. It also covers BH15 (37.4 M☉, Sagittarius, ~9,000 ly, red-giant companion, P = 7.2 yr),
  BH3 (revised to 31 M☉), BH4 (~9 M☉, P = 1.88 d, Centaurus, ~2,600 ly), and a count table
  (23 new BHs from binaries, 100 binary BH candidates, 11 microlensing BH candidates).
  https://www.cosmos.esa.int/web/gaia/dr4-black-holes
- Gaia DR4 overview: https://www.cosmos.esa.int/web/gaia/data-release-4
- DR4 content: https://www.cosmos.esa.int/web/gaia/dr4
- DR4 known issues: https://www.cosmos.esa.int/web/gaia/dr4-known-issues
- Related DR4 stories: [binary stars](https://www.cosmos.esa.int/web/gaia/dr4-binary-stars),
  [NSS tools](https://www.cosmos.esa.int/web/gaia/dr4-nss-tools),
  [lensing](https://www.cosmos.esa.int/web/gaia/dr4-lensing)

## Papers

Full list: https://www.cosmos.esa.int/web/gaia/dr4-papers. The papers go to an A&A Gaia DR4 special issue:
https://www.aanda.org/component/toc/?task=topic&id=2502

- **Gaia Collaboration, Mazeh et al. 2026, A&A, "Gaia Data Release 4: Dormant black holes discovered in binaries"**.
  arXiv:2612.04279. https://arxiv.org/abs/2612.04279. **This is the main BH21 paper.**
  The author attribution comes from the ESA Cosmos page; the papers table lists no authors.
- "Gaia Data Release 4: Astrometric binaries", arXiv:2612.04623. https://arxiv.org/abs/2612.04623
  (Processing paper for the orbital solutions BH21 relies on.)
- "Gaia Data Release 4: Content and properties", arXiv:2612.06191. https://arxiv.org/abs/2612.06191
- "Gaia Data Release 4: Astrometric processing of resolved pairs", arXiv:2612.05719
- "Gaia Data Release 4: Single-lined spectroscopic binaries and multiple systems" (available, no arXiv yet)
- "Gaia Data Release 4: Spectroscopic characterisation of astrometric binaries via a line integral analysis of Gaia RVS spectra" (available, no arXiv yet)
- Wyrzykowski et al., "Gaia Data Release 4: Microlensing Events from All Over the Sky with Photometry, Astrometry, and Lens Masses"
  (listed as expected 2027). Notebooks: https://github.com/wyrzykow/Gaia-DR4-microlensing-notebooks
- Background on the earlier Gaia BHs:
  - Gaia BH1: El-Badry et al. 2023, "A Sun-like star orbiting a black hole", arXiv:2209.06833
  - Gaia BH2: El-Badry et al. 2023, "A red giant orbiting a black hole", arXiv:2302.07880
  - Gaia BH3: Gaia Collaboration, Panuzzo et al. 2024, A&A 686, L2, arXiv:2404.10486
    (https://ui.adsabs.harvard.edu/abs/2024A%26A...686L...2G/abstract)
  - 47 Tuc X9 (proposed BH + WD system): Bahramian et al. 2017

## Data access

- Gaia Archive (ESAC): https://gea.esac.esa.int/archive/. DR4 has been public since 2026-12-02, 12:00 CET, with no embargo.
- DR4 documentation: https://gea.esac.esa.int/archive/documentation/GDR4/
- Gaia Sky (3D visualization; ESA used it for its BH flythroughs): https://gaiasky.space

## News coverage

- EarthSky, K. K. Whitt, 2026-12-03: "Landmark Gaia data release! New closest black hole to Earth, and much more".
  Doesn't name BH21; gives 650 ly vs BH1's 1,560 ly.
  https://earthsky.org/space/gaia-data-release-2-billion-stars-black-holes-planets/
- Techlicious, S. Kantra, 2026-12-03: "Astronomers find Earth's closest known black hole".
  Names BH21, ~10 M☉, white dwarf companion; BH15 at ~37 M☉.
  https://www.techlicious.com/blog/closest-known-black-hole-earth-gaia-bh21-white-dwarf/
  (Syndicated on Yahoo: https://tech.yahoo.com/science/articles/astronomers-earth-closest-known-black-190152069.html)
- Live Science: https://livescience.com/space/astronomy/gaia-spacecrafts-largest-ever-map-of-the-milky-way-reveals-billions-of-stars-planets-and-black-holes-never-seen-before
- Discover: https://www.discovermagazine.com/gaia-s-new-milky-way-map-charts-nearly-2-billion-stars-and-reveals-23-dormant-black-holes-50048
- Smithsonian: https://smithsonianmag.com/smart-news/european-space-agency-unveils-unprecedented-catalog-of-stars-black-holes-and-potential-exoplanets-spotted-by-its-gaia-spacecraft-180989978
- Nacionale: https://www.nacionale.com/en/articles/what-is-closest-black-hole-to-earth-gaia-bh21-650-light-years-gaia-dr4
- ESA video: https://www.youtube.com/watch?v=ke460IeOaFg

## Background (pre-DR4)

- Gaia BH1: https://en.wikipedia.org/wiki/Gaia_BH1 · ESA image of the week: https://www.cosmos.esa.int/web/gaia/iow_20221104
- Gaia BH2: https://en.wikipedia.org/wiki/Gaia_BH2 · https://www.esa.int/articles/about-us/directorates/science/gaia/gaia-discovers-a-new-family-of-black-holes
- Gaia BH3: https://en.wikipedia.org/wiki/Gaia_BH3 · https://www.cosmos.esa.int/web/gaia/iow_20240416
- Predictions for Gaia BH yields: arXiv:2502.03527
