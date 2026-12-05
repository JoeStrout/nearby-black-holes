# Starmap: an interactive 3D map of the neighbourhood

The map page, `docs/index.html`, draws the Sun, Gaia BH21, Gaia BH27 and a set of context stars on a rotatable 3D map. A translucent
disc lies in the Galactic plane, with rings every 100 light years. Each object stands on a thin line from its
projection on the disc. It needs no server and no libraries: open `docs/index.html` directly in a browser.
GitHub Pages serves the `docs/` folder (and only that folder) as the project site.

This folder holds the Python that chooses the stars and routes; the page itself and its data live in `docs/`.

- Drag to rotate, scroll to zoom, double-click to reset. Hover over a star for its names, IDs, spectral type,
  distance, magnitudes, and why it was included.
- Names are placed in priority order (the black holes, the Sun, then stars by apparent brightness), and a name is
  skipped if it would overlap one already drawn, so zooming in shows more of them. "Show names" toggles them.
- Orientation: +x points toward the Galactic centre (labelled at the rim), +z toward the north Galactic pole.
  The rim also marks l = 90°, the anticentre and l = 270°.
- Star colour comes from the spectral type (or Gaia BP-RP when there is none). Dot size comes from absolute magnitude.

## Choosing the stars

`make_subset.py` reads `../neighborhood/neighborhood_stars.csv` and keeps stars within `--max-ly` (default 500)
that are any of:

| Reason | Option (default) | Stars |
|---|---|---|
| among the N most luminous (lowest absolute magnitude) | `-n` (100) | 100 |
| brighter than this apparent magnitude in our sky: the stars of the constellation figures | `--landmark-mag` (2.5) | 72 |
| closer than this, and having a name or Bayer/Flamsteed designation (α Cen, Sirius, 61 Cyg, ...) | `--near-ly` (20) | 16 |

The sets overlap: with the defaults the map has 163 stars, plus the Sun and the two black holes. The black holes
are always kept; BH21 is 650 ly away, beyond the 500 ly disc, but it lies 614 ly *below* the plane, so it appears
under the disc.

    micromamba run -n gaia-bh21 python make_subset.py -n 100 --max-ly 500 --landmark-mag 2.5 --near-ly 20 \
        --stops 5 --corridor-ly 30

It writes `stars.csv` here (the subset, with a `reasons` column) and `docs/stars.js` (the same rows as a JavaScript
array, which `docs/index.html` loads, because browsers won't let a `file://` page read a local CSV). Gaia IDs are stored in
`stars.js` as strings, because JavaScript numbers can't hold 19 digits.

## Routes

"Show routes" draws a route from the Sun to each black hole (BH21 in blue, BH27 in purple), with numbered rings on
the stops. It also shows the stops that aren't otherwise on the map. `routes.py` plans them, and `make_subset.py`
runs it:

- Candidates: catalogue stars within `--corridor-ly` (default 30) of the straight Sun→BH line, between the two ends.
- No backtracking: each stop is further along the line than the last. With the candidates sorted that way, the best
  route through exactly `--stops` (default 5) of them is found exactly by dynamic programming.
- Objective (`--route-objective`):
  - `notable` (default): first find the smallest possible longest leg. Then, among routes whose legs are all within
    `--leg-slack` (default 10%) of it, pick the most notable stops: the lowest total of absolute magnitudes, counting a
    star with a name or Bayer/Flamsteed designation as `--name-bonus` (default 3) magnitudes brighter. A small
    penalty per unit length breaks ties toward shorter routes.
  - `minimax`: the same leg limit, then the shortest total. Evenly spaced, but the stops are mostly anonymous K/M dwarfs.
  - `shortest`: the shortest total only. In a corridor with hundreds of stars almost any stops near the line give
    the straight-line distance, so the legs come out very uneven (e.g. 2 ly and 267 ly).

With the defaults:

| Route | Candidates | Total (direct) | Legs | Stops |
|---|---|---|---|---|
| Sun to BH27 | 544 | 431 ly (422) | 65–77 ly | Sarin (δ Her, A3IV), ξ Her (K0III), 87 Her (K2III), HIP 87486 (Am), HIP 86627 (A3) |
| Sun to BH21 | 689 | 667 ly (650) | 99–120 ly | ι² For (F5V), HIP 10096 (F3V), HIP 10440 (G9III), HIP 8697 (F3/F5IV), HIP 9112 (A8V) |

With `minimax` and no slack, the routes are only 3–4 ly shorter (426 and 656 ly), with legs of 70–72 and 108–110 ly.
BH21's last stop is at 539 ly, beyond the 500 ly disc; route stops are always included, whatever `--max-ly` is.

Route columns in `stars.csv`: `route_bh21_stop` and `route_bh27_stop` (1..N), and `in_base_map` (False for stars
that are there only as route stops). `docs/stars.js` also has `ROUTES`, with the leg lengths.

## Notes

- Names come from `neighborhood/star_names.py`: IAU proper names, else Bayer, else Flamsteed designations.
  Stars without any are labelled by HIP number (or HD, or Gaia ID) in the tooltip only.
- Magnitudes are in Gaia G for Gaia rows and in V (or Hp) for Hipparcos-only rows, and are not corrected for extinction.
