"""Build the neighborhood star catalogue: major stars within ~210 pc, plus fainter stars along
the routes to Gaia BH21 and Gaia BH27.

Inputs (from fetch_sphere.py and fetch_hipparcos.py):
    sphere_gaia_raw.csv   Gaia DR4 stars with M_G < 8 inside the sphere
    hipparcos_raw.csv     Hipparcos stars near the sphere, with their Gaia DR4 matches

Selection (all adjustable on the command line):
    - whole sphere: absolute magnitude < --sphere-mag, or apparent magnitude < --naked-eye
      (so that nearby landmark stars like alpha Cen and tau Cet are kept)
    - route corridors: stars within --corridor-radius pc of the line from the Sun to each BH
      (to a little past the BH), with absolute magnitude < --corridor-mag
    - the Sun, BH21 and BH27 are always included

Distances: for Gaia stars, 1000 / (parallax - tentative_parallax_bias), using DR4's suggested
zero-point correction. Gaia doesn't measure stars brighter than G ~ 3 well (or at all), so
Hipparcos stars with no usable Gaia parallax are added with their Hipparcos distance.

Writes neighborhood_stars.csv.

Usage:  micromamba run -n gaia-bh21 python build_catalog.py [--sphere-mag 3] [--corridor-mag 8]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from gaia_tap import unit_vector
from star_names import attach_names

HERE = Path(__file__).resolve().parent

# The two black holes (ICRS, epoch J2017.5). See references.md.
BLACK_HOLES = {
    "Gaia BH21": dict(source_id=4967649197068254080, ra=32.148160428093256,
                      dec=-37.37584652952993, dist_pc=1000.0 / 5.019,  # Mazeh et al. 2026
                      g=18.30, abs_mag=11.80, bp_rp=0.32,
                      pmra=49.315, pmdec=-25.380,
                      note="BH 10.2 Msun + WD 0.37 Msun, P = 172.8 d"),
    "Gaia BH27": dict(source_id=4557629495620225792, ra=264.28527987, dec=24.33983412,
                      dist_pc=129.4,  # El-Badry 2026 (joint orbit fit)
                      g=17.95, abs_mag=17.95 + 5 * np.log10(7.73 / 100), bp_rp=-0.27,
                      pmra=-32.56, pmdec=-39.65,
                      note="BH 8.9 Msun + magnetic DQ WD 1.1 Msun, P = 16.3 yr"),
}


def gaia_stars(path):
    g = pd.read_csv(path)
    # Drop astrometry that DR4 itself flags as unreliable (these include junk parallaxes such as
    # a 209 mas parallax for HD 31925, which Hipparcos puts at 40 pc). The flag is empty for
    # orbital (NSS) solutions; those are real binaries and are kept.
    bad = g["unreliable_astrometry"].fillna(False).astype(bool)
    print(f"  dropping {int(bad.sum())} Gaia rows flagged unreliable_astrometry")
    g = g[~bad]
    plx = g["parallax"] - g["tentative_parallax_bias"].fillna(0.0)
    out = pd.DataFrame({
        # Nullable integers throughout: in a float column (e.g. after concat with rows that
        # lack an ID) 19-digit source IDs get rounded
        "gaia_dr4_source_id": g["source_id"].astype("Int64"),
        "ra": g["ra"], "dec": g["dec"],
        "parallax": plx, "parallax_error": g["parallax_error"],
        "dist_pc": 1000.0 / plx,
        "pmra": g["pmra"], "pmdec": g["pmdec"],
        "radial_velocity": g["radial_velocity"],
        "mag": g["phot_g_mean_mag"], "mag_band": "G",
        "bp_rp": g["bp_rp"], "ruwe": g["ruwe"],
        "teff_gspphot": g["teff"],
        "astrometry_source": "Gaia DR4",
    })
    out["abs_mag"] = out["mag"] + 5 * np.log10(out["parallax"] / 100.0)
    return out


# Read source IDs as nullable integers; as floats they would be rounded
ID_DTYPES = {"dr3_source_id": "Int64", "dr4_source_id": "Int64"}


def hip_coords_2017(h):
    """Hipparcos positions (epoch J1991.25) moved to Gaia's epoch J2017.5 with their proper motions."""
    dt = 2017.5 - 1991.25
    dec = h["hip_dec"] + h["hip_pmdec"] * dt / 3.6e6
    ra = h["hip_ra"] + h["hip_pmra"] * dt / 3.6e6 / np.cos(np.radians(h["hip_dec"]))
    return SkyCoord(ra=ra.to_numpy() * u.deg, dec=dec.to_numpy() * u.deg)


def sky_coords(df):
    return SkyCoord(ra=df["ra"].to_numpy() * u.deg, dec=df["dec"].to_numpy() * u.deg)


def hipparcos_only(path, gaia, rmax, match_arcsec=2.0):
    """Hipparcos stars that have no usable Gaia DR4 parallax.

    A few hundred Hipparcos stars have a DR4 entry under a new source_id that the DR3
    cross-match doesn't know about. To avoid duplicating them, we move each candidate's
    Hipparcos position (epoch J1991.25) forward to J2017.5 with its proper motion, and
    drop it if a Gaia star in our set lies within match_arcsec.
    """
    h = pd.read_csv(path, dtype=ID_DTYPES)
    usable_gaia = h["dr4_poe"].fillna(0) > 10
    in_gaia_set = h["dr4_source_id"].isin(set(gaia["gaia_dr4_source_id"]))
    h = h[~usable_gaia & ~in_gaia_set]
    h = h[(h["hip_plx"] > 1000.0 / rmax) & (h["hip_plx"] / h["hip_e_plx"] > 5)].copy()

    if len(h):
        _, sep, _ = hip_coords_2017(h).match_to_catalog_sky(sky_coords(gaia))
        dup = sep.arcsec < match_arcsec
        if dup.any():
            print(f"  {int(dup.sum())} Hipparcos-only candidates matched a Gaia star by position; dropped")
        h = h[~dup]

    mag = h["vmag"].fillna(h["hp_mag"])
    out = pd.DataFrame({
        "hip": h["hip"].astype("Int64"), "hd": h["hd"].astype("Int64"), "sptype": h["sptype"],
        "vmag": h["vmag"], "ccdm": h["ccdm"],
        "ra": h["hip_ra"], "dec": h["hip_dec"],
        "parallax": h["hip_plx"], "parallax_error": h["hip_e_plx"],
        "dist_pc": 1000.0 / h["hip_plx"],
        "pmra": h["hip_pmra"], "pmdec": h["hip_pmdec"],
        "mag": mag, "mag_band": np.where(h["vmag"].notna(), "V", "Hp"),
        "astrometry_source": "Hipparcos (van Leeuwen 2007; position at J1991.25)",
    })
    out["abs_mag"] = out["mag"] + 5 * np.log10(out["parallax"] / 100.0)
    return out


def attach_hipparcos_ids(stars, path, match_arcsec=2.0):
    """Add HIP, HD, Hipparcos V and spectral type to Gaia stars that have a Hipparcos match.

    First by source_id (the DR3 cross-match, whose IDs DR4 mostly kept). Then, for Gaia stars
    still unmatched, by position: the nearest unused Hipparcos star within match_arcsec.
    """
    cols = ["hip", "hd", "vmag", "sptype", "ccdm"]
    h = pd.read_csv(path, dtype=ID_DTYPES)
    by_id = h[h["dr4_source_id"].notna()].copy()
    by_id["gaia_dr4_source_id"] = by_id["dr4_source_id"].astype("Int64")
    by_id["hip"] = by_id["hip"].astype("Int64")
    by_id["hd"] = by_id["hd"].astype("Int64")
    # If several HIP entries point at one Gaia source, keep the closest match
    by_id = by_id.sort_values("xm_dist_arcsec").drop_duplicates("gaia_dr4_source_id")
    by_id = by_id[by_id["gaia_dr4_source_id"].isin(stars["gaia_dr4_source_id"])]
    stars = stars.merge(by_id[["gaia_dr4_source_id"] + cols], on="gaia_dr4_source_id", how="left")

    unmatched = stars["hip"].isna().to_numpy()
    rest = h[~h["hip"].isin(by_id["hip"])]
    if unmatched.any() and len(rest):
        idx, sep, _ = sky_coords(stars[unmatched]).match_to_catalog_sky(hip_coords_2017(rest))
        ok = sep.arcsec < match_arcsec
        cand = pd.DataFrame({"row": np.flatnonzero(unmatched)[ok],
                             "hip_idx": idx[ok], "sep": sep.arcsec[ok]})
        # One Hipparcos star per Gaia star and vice versa: keep the closest pairs
        cand = cand.sort_values("sep").drop_duplicates("hip_idx").drop_duplicates("row")
        for c in cols:
            stars.loc[cand["row"].to_numpy(), c] = rest[c].to_numpy()[cand["hip_idx"].to_numpy()]
        print(f"  {len(cand)} Gaia stars matched to Hipparcos by position (no source_id match)")
    return stars


def add_geometry(df):
    xyz = unit_vector(df["ra"].to_numpy(), df["dec"].to_numpy()) * df["dist_pc"].to_numpy()
    df["x_icrs"], df["y_icrs"], df["z_icrs"] = xyz
    c = SkyCoord(ra=df["ra"].to_numpy() * u.deg, dec=df["dec"].to_numpy() * u.deg,
                 distance=df["dist_pc"].to_numpy() * u.pc, frame="icrs").galactic
    df["l"], df["b"] = c.l.deg, c.b.deg
    cart = c.cartesian
    # Heliocentric Galactic Cartesian: +x toward the Galactic centre, +z toward the north Galactic pole
    df["x_gal"], df["y_gal"], df["z_gal"] = cart.x.value, cart.y.value, cart.z.value
    for name, bh in BLACK_HOLES.items():
        key = name.split()[-1].lower()  # bh21 / bh27
        ub = unit_vector(bh["ra"], bh["dec"])
        t = ub @ xyz
        df[f"t_{key}_pc"] = t  # distance along the Sun->BH line
        df[f"r_perp_{key}_pc"] = np.sqrt(np.maximum(df["dist_pc"] ** 2 - t ** 2, 0.0))
    return df


def special_rows():
    """The Sun and the two black holes (IDs as nullable integers, like the star rows)."""
    rows = _special_rows()
    # Set the IDs after building the frame: built from dicts with the Sun's ID missing, the
    # column would be float and the 19-digit IDs rounded before any cast to Int64.
    ids = [None] + [bh["source_id"] for bh in BLACK_HOLES.values()]
    rows["gaia_dr4_source_id"] = pd.array(ids, dtype="Int64")
    return rows


def _special_rows():
    rows = [dict(name="Sun", object_type="star", ra=0.0, dec=0.0, dist_pc=0.0,
                 mag=-26.74, mag_band="V", abs_mag=4.83, sptype="G2V",
                 astrometry_source="by definition")]
    for name, bh in BLACK_HOLES.items():
        rows.append(dict(name=name, object_type="black hole + white dwarf",
                         ra=bh["ra"], dec=bh["dec"],
                         dist_pc=bh["dist_pc"], parallax=1000.0 / bh["dist_pc"],
                         pmra=bh["pmra"], pmdec=bh["pmdec"], mag=bh["g"], mag_band="G",
                         abs_mag=bh["abs_mag"], bp_rp=bh["bp_rp"], note=bh["note"],
                         astrometry_source="see references.md"))
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--rmax", type=float, default=210.0, help="sphere radius, pc")
    p.add_argument("--sphere-mag", type=float, default=1.8,
                   help="faintest absolute magnitude kept anywhere in the sphere")
    p.add_argument("--naked-eye", type=float, default=6.5,
                   help="also keep every star with apparent magnitude brighter than this")
    p.add_argument("--corridor-mag", type=float, default=8.0,
                   help="faintest absolute magnitude kept in the route corridors")
    p.add_argument("--corridor-radius", type=float, default=15.0, help="corridor radius, pc")
    p.add_argument("--corridor-overshoot", type=float, default=15.0,
                   help="how far past each BH the corridor extends, pc")
    args = p.parse_args()

    gaia = gaia_stars(HERE / "sphere_gaia_raw.csv")
    gaia = gaia[gaia["dist_pc"] < args.rmax]
    gaia = attach_hipparcos_ids(gaia, HERE / "hipparcos_raw.csv")
    hip = hipparcos_only(HERE / "hipparcos_raw.csv", gaia, args.rmax)
    stars = pd.concat([gaia, hip], ignore_index=True)
    stars["object_type"] = "star"
    stars = add_geometry(stars)

    stars["in_sphere_set"] = (stars["abs_mag"] < args.sphere_mag) | (stars["mag"] < args.naked_eye)
    for name, bh in BLACK_HOLES.items():
        key = name.split()[-1].lower()
        stars[f"in_{key}_corridor"] = (
            (stars[f"t_{key}_pc"] > 0)
            & (stars[f"t_{key}_pc"] < bh["dist_pc"] + args.corridor_overshoot)
            & (stars[f"r_perp_{key}_pc"] < args.corridor_radius)
            & (stars["abs_mag"] < args.corridor_mag))
    keep = stars["in_sphere_set"] | stars["in_bh21_corridor"] | stars["in_bh27_corridor"]
    stars = stars[keep]

    special = add_geometry(special_rows())
    special.loc[special["name"] == "Sun", ["x_icrs", "y_icrs", "z_icrs", "x_gal", "y_gal",
                                           "z_gal", "t_bh21_pc", "t_bh27_pc",
                                           "r_perp_bh21_pc", "r_perp_bh27_pc"]] = 0.0
    # The Sun and black holes are part of every set they belong to, so filtering on these flags keeps them
    special["in_sphere_set"] = True
    special["in_bh21_corridor"] = special["name"].isin(["Sun", "Gaia BH21"])
    special["in_bh27_corridor"] = special["name"].isin(["Sun", "Gaia BH27"])
    out = pd.concat([special, stars], ignore_index=True)
    out = out.sort_values("dist_pc", kind="stable").reset_index(drop=True)
    for col in ["in_sphere_set", "in_bh21_corridor", "in_bh27_corridor"]:
        out[col] = out[col].fillna(False).astype(bool)
    for col in ["gaia_dr4_source_id", "hip", "hd"]:
        out[col] = out[col].astype("Int64")

    out = attach_names(out)
    cols = ["name", "proper_name", "bayer", "flamsteed", "object_type", "hip", "hd", "gaia_dr4_source_id", "sptype",
            "ra", "dec", "l", "b", "dist_pc", "parallax", "parallax_error",
            "x_gal", "y_gal", "z_gal", "x_icrs", "y_icrs", "z_icrs",
            "mag", "mag_band", "vmag", "abs_mag", "bp_rp", "teff_gspphot",
            "pmra", "pmdec", "radial_velocity", "ruwe", "ccdm",
            "in_sphere_set", "in_bh21_corridor", "in_bh27_corridor",
            "t_bh21_pc", "r_perp_bh21_pc", "t_bh27_pc", "r_perp_bh27_pc",
            "astrometry_source", "note"]
    out = out[cols]
    path = HERE / "neighborhood_stars.csv"
    out.to_csv(path, index=False, float_format="%.7g")

    print(f"Wrote {len(out)} rows to {path.name}")
    print(f"  whole sphere, abs mag < {args.sphere_mag:g} or mag < {args.naked_eye:g}: "
          f"{int(out['in_sphere_set'].sum())}")
    for key in ("bh21", "bh27"):
        c = out[f"in_{key}_corridor"]
        print(f"  {key.upper()} corridor (r < {args.corridor_radius:g} pc, abs mag < "
              f"{args.corridor_mag:g}): {int(c.sum())}, of which {int((c & ~out['in_sphere_set']).sum())} "
              f"are only there because of the corridor")
    print(f"  Hipparcos-only stars: {int((out['astrometry_source'].str.startswith('Hipparcos')).sum())}")


if __name__ == "__main__":
    main()
