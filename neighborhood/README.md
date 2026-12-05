# Neighborhood: major stars within ~210 pc, and the routes to BH21 and BH27

This folder holds the star catalogue for a 3D map of the solar neighbourhood. The map should be big enough to
contain both Gaia BH21 (199 pc, Fornax) and Gaia BH27 (129 pc, Hercules), so that we can plot routes from
the Sun to each that stop at star systems along the way.

## Main product: `neighborhood_stars.csv`

About 19,000 rows: the Sun, the two black holes, and stars selected by `build_catalog.py`:

| Set | Rule (defaults) | Rows |
|---|---|---|
| `in_sphere_set` | within 210 pc, and absolute mag < 1.8 **or** apparent mag < 6.5 (naked eye) | ~16,000 |
| `in_bh21_corridor` | within 15 pc of the Sun→BH21 line (to 15 pc past BH21), absolute mag < 8 | ~1,800 |
| `in_bh27_corridor` | the same for BH27 | ~1,600 |

The sets overlap. Filter on these flags (and on `abs_mag`) to choose what to plot. The Sun and the black holes have
their flags set too, so filtering keeps them.

Absolute mag < 1.8 means roughly A-type and hotter main-sequence stars, plus giants. The naked-eye rule adds
nearby landmark stars that are intrinsically fainter (α Cen, ε Eri, τ Cet, ...). Absolute mag < 8 in the corridors
reaches down to about K7/M0 dwarfs.

Key columns:
- IDs: `hip`, `hd`, `gaia_dr4_source_id`, `ccdm` (double-star catalogue ID), `sptype` (Hipparcos spectral type)
- Names: `proper_name` (IAU), `bayer` (e.g. "α CMa", "θ¹ Eri"), `flamsteed` (e.g. "61 Cyg"); `name` is the best of
  these (or Sun / Gaia BH21 / Gaia BH27). 314 proper names, 1,312 Bayer, 2,067 Flamsteed; 2,597 rows have a name
- Position: `ra`, `dec` (ICRS, at epoch J2017.5 for Gaia rows and J1991.25 for Hipparcos-only rows), `l`, `b`, `dist_pc`
- Cartesian, in pc, Sun at the origin: `x_gal, y_gal, z_gal` (+x toward the Galactic centre, +z toward the north
  Galactic pole) and `x_icrs, y_icrs, z_icrs`
- `mag` with its `mag_band` (G for Gaia rows, V or Hp for Hipparcos-only rows), `vmag` (Hipparcos V where matched),
  `abs_mag` (from `mag`, not corrected for extinction), `bp_rp`
- Route geometry: `t_bh21_pc` / `t_bh27_pc` = distance along the Sun→BH line; `r_perp_bh21_pc` / `r_perp_bh27_pc` =
  distance from that line
- `astrometry_source`: Gaia DR4, or Hipparcos (van Leeuwen 2007)

Read the ID columns as nullable integers, e.g.
`pd.read_csv(..., dtype={"gaia_dr4_source_id": "Int64", "hip": "Int64", "hd": "Int64"})`.
Read as floats, the 19-digit Gaia IDs get rounded. Also read the name columns as `str`, or pandas warns about mixed types.

## How it's built

1. `fetch_sphere.py` downloads every Gaia DR4 star with parallax > 4.76 mas (< 210 pc), `parallax_over_error` > 10,
   and M_G < 8 (~500k rows → `sphere_gaia_raw.csv`, ~15 min). The magnitude cut keeps every star brighter than G ≈ 14.6,
   which avoids the spurious parallaxes of faint sources that swamped the first cylinder query (see below).
2. `fetch_hipparcos.py` downloads Hipparcos stars that could be within 210 pc, with the DR3 cross-match and their
   DR4 rows (`hipparcos_raw.csv`, ~10 min). It uses only Gaia Archive tables.
3. `build_catalog.py` (takes seconds once the raw files exist; rerun it with `--sphere-mag`, `--naked-eye`, `--corridor-mag`,
   `--corridor-radius` to change the selection):
   - Gaia distances use 1000/(parallax - `tentative_parallax_bias`).
   - It drops Gaia rows flagged `unreliable_astrometry` (4,571; these include junk such as a 209 mas parallax for a 40 pc star).
     Orbital-solution (NSS) rows are real binaries and are kept.
   - It attaches HIP/HD/spectral type by source_id, then by position (2″) for stars still unmatched.
   - It adds Hipparcos-only stars that have no usable Gaia parallax (~1,600: the brightest stars such as Sirius and
     Canopus, and many bright binaries), skipping any that match a Gaia star by position.
   - It attaches names with `star_names.py` (see below).
   - Checked: Gaia and Hipparcos parallaxes agree for 14,198 shared stars (median 1σ; 6 differ by more than 10σ, all binaries),
     and there are no duplicate IDs.

Run any of them with `micromamba run -n gaia-bh21 python <script>`.

The raw downloads (`sphere_gaia_raw.csv`, ~175 MB; `hipparcos_raw.csv`, ~18 MB) were deleted on 2026-12-04 to keep
backups small. To change the selection, rerun steps 1 and 2 first (~25 min). The selection can't go fainter than
M_G = 8 or farther than 210 pc unless `fetch_sphere.py` is changed too.

## Names

`star_names.py` adds the name columns. `build_catalog.py` calls it; run it on its own to update
`neighborhood_stars.csv` in place (that's how the current file got its names, since the raw downloads are gone).
Sources, cached in `name_sources/` (~0.7 MB):
- IAU Catalog of Star Names (WGSN; Mamajek's list, updated 2022-04-04): proper names, matched by HIP, then HD.
  https://www.pas.rochester.edu/~emamajek/WGSN/IAU-CSN.txt
- Yale Bright Star Catalogue, 5th ed.: Bayer and Flamsteed designations, matched by HD. It covers stars to V = 6.5.
  http://tdc-www.harvard.edu/catalogs/bsc5.dat.gz

SIMBAD would cover fainter designated stars, but it was unavailable on 2026-12-04.

## Shared code

`gaia_tap.py` runs Gaia Archive queries within the 60 s anonymous limit by splitting them into HEALPix sky pixels
(`source_id` ranges), and retries around dropped connections. Note that the archive's ADQL has no `CASE`, and that
`LOG10` of a negative parallax errors out even when another condition already excludes that row.

## The first attempt: a cylinder toward BH21 (superseded)

`fetch_gaia.py` (`query.adql`; its outputs `gaia_raw.csv` and `stars_sun_to_bh21.csv` have been deleted): all Gaia stars in a 25 pc radius cylinder
toward BH21 with `parallax_over_error` > 5. That gave 227k rows, but 160k were fainter than G = 20 and almost all spurious.
Only 21k passed a quality cut, consistent with a local density of ~0.08 stars/pc³. It's kept for reference only.
