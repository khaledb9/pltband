# plt_band.py

A single-file, dependency-light band structure plotter for **VASP** (via
[vaspkit](https://vaspkit.com)) and **Wannier90** output. Produces clean,
publication-ready figures directly from `BAND.dat`, `PBAND_*.dat`, and
Wannier90 band files — no manual data wrangling required.

Three modes cover the common workflows:

| Mode | What it plots |
|---|---|
| `default` | Standard DFT bands from `BAND.dat`. Auto-detects spin-polarized, non-spin-polarized, and SOC calculations. |
| `wannier` | DFT bands with a Wannier90-interpolated band structure overlaid, for checking Wannierization quality. |
| `projected`| Orbital/element-projected "fatband" bubbles from `PBAND_*.dat`, with flexible per-orbital or per-element grouping. |

---

## Features

- **One script, three plot types** — switch modes with a single positional
  argument: `plt_band.py {default,wannier,projected} [options]`.
- **Automatic spin detection** — non-spin-polarized, spin-polarized
  (up/down), and SOC calculations are all parsed transparently from the
  column count in `BAND.dat`; select which channel(s) to draw with `--spin`.
- **Wannier90 overlay** — plot interpolated Wannier bands on top of the DFT
  bands as scatter points, with an independent Fermi-level shift
  (`--fermi-wannier`) since Wannier90 and VASP often reference different
  zero points.
- **Projected ("fatband") plots** — bubble size encodes orbital/element
  weight. Supports:
  - Per-orbital-group shorthand (`s`, `p`, `d`, `f`) or explicit orbitals
    (`px`, `dxy`, `dx2-y2`, ...).
  - Per-element filtering (`Fe.d`, `O.p`) or element-agnostic orbital sums
    (`d` = all `d`-orbitals across all elements).
  - Combined/summed projections with `+` (e.g. `Fe.d+O.p` sums both onto
    one series).
  - Multiple projections in one plot, each with its own color and legend
    entry, via a comma-separated list.
  - Automatic merging across `PBAND_UP`/`PBAND_DW`/`PBAND_SOC`/unsuffixed
    files matching your `--pband-pattern`.
- **High-symmetry k-path handling** — parses vaspkit-style `KLABELS` files
  (Γ automatically rendered as `$\Gamma$`), draws vertical guide lines at
  each high-symmetry point, and labels the x-axis accordingly. Repeated
  labels (e.g. a path that revisits K) are disambiguated with `K1`, `K2`, ...
- **Crop to a single segment** — `--kpath G-M` restricts the x-axis to one
  high-symmetry segment (supports repeated-label indices, e.g. `K1-K2`).
- **Zoom around one k-point** — `--around G:0.3` zooms symmetrically around
  Γ, keeping 30% of the distance to each neighboring high-symmetry point.
  Asymmetric zoom is supported too: `--around K2:0.2,0.5` keeps 20% back and
  50% forward around the second occurrence of K. Useful for zooming in on
  band crossings, avoided crossings, or Dirac/Weyl points that sit at or
  near a high-symmetry point without needing to know its absolute k-value.
- **Band highlighting** — recolor specific bands by 1-based index
  (`--highlight-bands 3,5,7`) independent of spin/projection coloring, e.g.
  to trace a topological band through the whole path.
- **Full color and style control** — custom color lists for spin channels,
  projections, and highlighted bands; adjustable figure size; optional
  title; toggleable legend.
- **Automatic, sensible axis limits** — y-axis auto-scales to the plotted
  data with a small margin (override with `--emin`/`--emax`); x-axis
  auto-scales to the full k-path (override with `--kpath`/`--around`).
- **Fermi level always at E = 0** — a dotted horizontal guide line marks it;
  shift your raw data to it with `--fermi` (and `--fermi-wannier` for the
  Wannier overlay).
- **SciencePlots styling** — uses the `science`/`nature` Matplotlib style
  for consistent, journal-ready typography out of the box (falls back
  gracefully to editing constants at the top of the file if you prefer a
  different look).
- **No LaTeX installation required** — orbital labels and Γ are rendered
  with Matplotlib's built-in `mathtext`, not an external LaTeX engine.

---

## Requirements

```
numpy
matplotlib
SciencePlots
```

Install with:

```bash
pip install numpy matplotlib SciencePlots
```

## Installation

```bash
git clone https://github.com/<your-username>/plt_band.git
cd plt_band
python3 plt_band.py -h
```

No build step — it's a standalone script.

---

## Input file formats

| File | Produced by | Notes |
|---|---|---|
| `BAND.dat` | `vaspkit` (option 211/2) | 2 columns (k, E) for non-spin/SOC, 3 columns (k, E_up, E_dw) for spin-polarized. `# Band-Index N` headers separate bands. |
| `KLABELS` | `vaspkit` | High-symmetry k-point positions and labels. |
| `PBAND_*.dat` | `vaspkit` (option 212/213) | One file per element/spin, e.g. `PBAND_Fe.dat`, `PBAND_Fe_UP.dat`. Header row lists orbital columns. |
| Wannier90 band file | `wannier90` (`*_band.dat` or similar) | First column k-distance, remaining columns one per band. |

The script auto-detects the correct parsing path from the column count and
header content of each file — no format flags needed.

---

## Usage

```
plt_band.py {default,wannier,projected} [options]
```

### Quick examples

```bash
# Plain DFT bands, both spin channels, default styling
plt_band.py default

# Spin-up only, custom Fermi level
plt_band.py default --spin up --fermi 5.9812

# Overlay Wannier90 bands on the DFT bands
plt_band.py wannier --wannier-file wannier_band.dat --fermi-wannier 5.9812

# Orbital-projected fatbands: Pr d-orbitals and Zn/Pb p-orbitals
plt_band.py projected --projections "Pr.d, Zn.p+Pb.p" --labels "Pr-d, (Zn+Pb)-p"

# Crop to the full Gamma -> M segment
plt_band.py default --kpath G-M

# Zoom to 30% of the way from Gamma towards its neighbors, symmetric
plt_band.py default --around G:0.3

# Zoom around the 2nd occurrence of K: 20% back, 50% forward
plt_band.py default --around K2:0.2,0.5

# Highlight two specific bands in custom colors
plt_band.py default --highlight-bands 45,46 --highlight-colors "#d62728,#1f77b4"
```

### Option reference

Run `plt_band.py -h` for the full, always-up-to-date list. Summary:

**Input files**
| Flag | Default | Description |
|---|---|---|
| `--band-file` | `BAND.dat` | DFT band data. |
| `--klabels` | `KLABELS` | High-symmetry k-point labels file. |
| `--wannier-file` | — | Wannier90 band data (`wannier` mode). |
| `--pband-pattern` | `PBAND_*.dat` | Glob pattern for projected-band files. |

**Data selection**
| Flag | Default | Description |
|---|---|---|
| `--spin` | `both` | `up`, `down`/`dw`, `both`, `nospin`, or `soc`. |
| `--fermi` | `0.0` | Fermi energy (eV) shift for DFT/projected bands. |
| `--fermi-wannier` | `0.0` | Fermi energy (eV) shift for the Wannier overlay. |

**K-path window**
| Flag | Default | Description |
|---|---|---|
| `--kpath` | — | Crop to one segment, e.g. `G-M` or `K1-K2`. |
| `--around` | — | Zoom around one point: `POINT:FRAC` or `POINT:LEFT,RIGHT`. Overrides `--kpath` if both given. |
| `--emin` / `--emax` | auto | Y-axis limits (eV). |

**Projected mode**
| Flag | Default | Description |
|---|---|---|
| `--projections` | `ALL` | Comma-separated projections, e.g. `s,p,d` or `Fe.d, O.p`. |
| `--labels` | projection expressions | Custom legend labels, same order as `--projections`. |

**Wannier mode**
| Flag | Default | Description |
|---|---|---|
| `--wannier-label` | `Wannier90` | Legend label for the overlay. |

**Appearance**
| Flag | Default | Description |
|---|---|---|
| `--figsize` | `3,2` | Figure size in inches. |
| `--colors` | mode-dependent defaults | Comma-separated color list. |
| `--highlight-bands` | — | 1-based band indices to recolor, e.g. `3,5,7`. |
| `--highlight-colors` | — | Colors for `--highlight-bands`, cycles if fewer than bands. |
| `--title` | — | Plot title. |
| `--no-legend` | off | Disable the legend. |

**Output**
| Flag | Default | Description |
|---|---|---|
| `--output` | `band_plot.pdf` | Output filename; format inferred from extension (`.pdf`, `.png`, `.svg`, ...). |

---

## Customizing the look

Style constants (font, line widths, colors, bubble sizing, legend position,
etc.) live in a single block near the top of `plt_band.py` and can be edited
directly if you want a house style beyond what the CLI exposes:

```python
DEFAULT_FIGSIZE = (3, 2)
FONT_FAMILY = "serif"
BAND_LINEWIDTH = 0.5
BUBBLE_MARKER_MAX_SIZE = 10.0
...
```

## License

MIT (or your preferred license — update this section before publishing).
