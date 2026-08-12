#!/usr/bin/env python3
"""
plt_band.py - Unified band structure plotter for VASP (vaspkit) and Wannier90.

Usage: plt_band.py {default,wannier,projected} [options]

Modes
  default    Plot standard DFT bands from BAND.dat (auto-detects spin-polarized,
             non-spin-polarized, and SOC calculations).
  wannier    Overlay Wannier90-interpolated bands on top of the DFT bands.
  projected  Plot bubble-style orbital/element-projected ("fatband") bands
             from PBAND_*.dat files.

Run `plt_band.py -h` for the full list of options and examples, including
`--kpath` to crop to a single high-symmetry segment and `--around` to zoom
around one k-point by a fraction of the distance to its neighbors.
"""

import os
import glob
import re
import argparse
from dataclasses import dataclass
from typing import List, Dict, Tuple

import numpy as np
import matplotlib.pyplot as plt
import scienceplots
import matplotlib.ticker as ticker
from matplotlib.lines import Line2D

###############################################################################
# 1. GLOBAL FORMATTING & SETTINGS
###############################################################################

DEFAULT_FIGSIZE = (3, 2)
FONT_FAMILY = "serif"
FONT_SIZE = 10
AXES_LINEWIDTH = 1.0

BAND_LINEWIDTH = 0.5
BAND_COLOR_SINGLE = "grey"
BAND_COLOR_UP = "blue"
BAND_COLOR_DOWN = "red"
GRID_COLOR = "0.8"

WANNIER_COLOR = "green"
WANNIER_MARKER = "o"
WANNIER_MARKER_SIZE = 0.25
WANNIER_ALPHA = 1

BUBBLE_MARKER_MAX_SIZE = 10.0
BUBBLE_MARKER_ALPHA = 0.75
BUBBLE_WEIGHT_CUTOFF = 0.01
BUBBLE_EXPONENT = 0.7
DEFAULT_PROJ_COLORS = ["red", "blue", "green", "purple", "orange", "cyan", "magenta", "yellow", "black", "gray"]

LEGEND_FONTSIZE = 6.0
LEGEND_LOC = "lower right"  # Changed from "best"
LEGEND_FRAMEON = True

plt.style.use(["science", "nature", "no-latex"])

plt.rcParams.update({
    "text.usetex": False,
    "mathtext.fontset": "cm",
})

plt.rcParams.update({
    "font.family": FONT_FAMILY,
    "font.size": FONT_SIZE,
    "axes.linewidth": AXES_LINEWIDTH,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

###############################################################################
# 2. ORBITAL DEFINITIONS
###############################################################################

ORBITAL_GROUPS = {
    "s": ["s"],
    "p": ["px", "py", "pz"],
    "d": ["dxy", "dyz", "dz2", "dxz", "dx2-y2"],
    "f": ["fy3x2", "fxyz", "fyz2", "fz3", "fxz2", "fzx2", "fx3"]
}
ORBITAL_ALIASES = {"x2-y2": "dx2-y2", "dx2-y2": "dx2-y2"}
KNOWN_ORBITALS = {"s", "p", "px", "py", "pz", "d", "dxy", "dyz", "dz2", "dxz", "dx2-y2", "x2-y2", "f", "fy3x2", "fxyz", "fyz2", "fz3", "fxz2", "fzx2", "fx3"}

@dataclass
class Term:
    element: str
    orb_spec: str

@dataclass
class Projection:
    expr: str
    terms: List[Term]

###############################################################################
# 3. PARSERS
###############################################################################

def parse_klables(path: str) -> Tuple[List[float], List[str]]:
    kpos, labels = [], []
    if not os.path.exists(path): return kpos, labels
    with open(path) as f:
        for line in f:
            raw = line.strip()
            if not raw or raw.startswith("K-Label") or raw.startswith("#"): continue
            for sep in ["!", ";", "//"]:
                if sep in raw: raw = raw.split(sep, 1)[0].strip()
            tokens = raw.split()
            if len(tokens) >= 2:
                try:
                    val, raw_label = float(tokens[1]), tokens[0]
                except ValueError:
                    try: val, raw_label = float(tokens[0]), tokens[1]
                    except ValueError: continue
                
                label_parts = raw_label.split("|")
                clean_parts = [r"$\Gamma$" if p.upper() in ("GAMMA", "G", "Γ") else p for p in label_parts]
                kpos.append(val)
                labels.append("|".join(clean_parts))
    return kpos, labels

def parse_band_dat(path: str) -> Tuple[Dict[int, Dict[str, np.ndarray]], str]:
    bands = {}
    spin_mode = None
    curr_band = None
    accum_k, accum_e, accum_up, accum_dw = [], [], [], []

    def flush():
        if curr_band is None or not accum_k: return
        bd = {"k": np.array(accum_k, float)}
        if spin_mode == "nospin" or spin_mode == "soc":
            bd["E"] = np.array(accum_e, float)
        elif spin_mode == "spins":
            bd["E_up"] = np.array(accum_up, float)
            bd["E_dw"] = np.array(accum_dw, float)
        bands[curr_band] = bd
        accum_k.clear(); accum_e.clear(); accum_up.clear(); accum_dw.clear()

    if not os.path.exists(path): return bands, "nospin"
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s: continue
            if s.startswith("#"):
                if "band-index" in s.lower():
                    flush()
                    try: curr_band = int(s.split()[-1])
                    except ValueError: pass
                continue

            parts = s.split()
            if len(parts) < 2: continue
            
            if spin_mode is None:
                spin_mode = "nospin" if len(parts) == 2 else "spins"
            
            accum_k.append(float(parts[0]))
            if spin_mode == "nospin":
                accum_e.append(float(parts[1]))
            else:
                accum_up.append(float(parts[1]))
                accum_dw.append(float(parts[2]))
        flush()
    return bands, spin_mode

def load_wannier_dat(path: str) -> Tuple[np.ndarray, np.ndarray]:
    if not path or not os.path.exists(path): return np.array([]), np.array([])
    xs, rows = [], []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s[0] in ("#", "!", ";"): continue
            vals = [float(p) for p in s.split()]
            if len(vals) >= 2:
                xs.append(vals[0])
                rows.append(vals[1:])
    return np.array(xs, float), np.array(rows, float)

def parse_pband_file(path: str, element: str, spin: str, bands_dict: Dict):
    orbitals, current_band = None, None
    accum_k, accum_e, accum_w = [], [], {}

    def flush():
        if current_band is None or not accum_k: return
        k_arr, e_arr = np.array(accum_k, float), np.array(accum_e, float)
        bdict = bands_dict.setdefault(spin, {}).setdefault(current_band, {})
        if "k" not in bdict: bdict["k"], bdict["E"], bdict["weights"] = k_arr, e_arr, {}
        edict = bdict["weights"].setdefault(element, {})
        for orb, vals in accum_w.items(): edict[orb] = np.array(vals, float)
        accum_k.clear(); accum_e.clear()
        for v in accum_w.values(): v.clear()

    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s: continue
            if s.startswith("#"):
                lower = s.lower()
                if "k-path" in lower and "energy" in lower:
                    toks = s.lstrip("#").split()
                    try:
                        idx_e = next(i for i, t in enumerate(toks) if t.lower() == "energy")
                        orbitals = [o for o in toks[idx_e+1:] if o.lower() != "tot"]
                        accum_w = {o: [] for o in orbitals}
                    except StopIteration: pass
                elif "band" in lower and "index" in lower:
                    flush()
                    try: current_band = int(s.split()[-1])
                    except ValueError: pass
                continue
            
            if not orbitals or current_band is None: continue
            parts = s.split()
            if len(parts) < 2 + len(orbitals): continue
            
            accum_k.append(float(parts[0]))
            accum_e.append(float(parts[1]))
            for orb, w in zip(orbitals, parts[2:]):
                accum_w[orb].append(float(w))
        flush()

def load_all_pband(pattern: str) -> Dict:
    bands = {}
    files = sorted(glob.glob(pattern))
    if not files and pattern.endswith(".dat"): files = sorted(glob.glob(pattern[:-4] + ".DAT"))
    
    for fname in files:
        base = os.path.basename(fname)
        name = os.path.splitext(base)[0]
        tag = name[6:] if name.upper().startswith("PBAND_") else name
        tokens = re.split(r"[_\-]", tag)
        spin = "NOSPIN"
        if tokens:
            last = tokens[-1].upper()
            if last in ("UP", "DW", "SOC"):
                spin = last
                element = "_".join(tokens[:-1]) if len(tokens) > 1 else tag
            else: element = tag
        parse_pband_file(fname, element, spin, bands)
    return bands

def parse_projection_spec(spec: str) -> List[Projection]:
    projections = []
    if not spec or spec.upper() == "ALL":
        return [Projection("ALL", [Term("ALL", "ALL")])]
    for p_str in spec.split(","):
        if not p_str.strip(): continue
        terms = []
        for t in p_str.split("+"):
            t = t.strip()
            if "." in t:
                elem, orb = t.split(".", 1)
                terms.append(Term(elem.strip(), orb.strip()))
            else:
                if t.lower() in KNOWN_ORBITALS or t.upper() == "ALL": terms.append(Term("ALL", t))
                else: terms.append(Term(t, "ALL"))
        def to_latex_orb(s):
            s = re.sub(r'\.', '-', s)
            s = re.sub(r'\b(s|p|d|f)(x2-y2|xy|yz|xz|z2|x|y|z|3)?\b',
                        lambda m: f"${m.group(1)}_{{{m.group(2)}}}$" if m.group(2) else f"${m.group(1)}$",
                        s)
            return s

        projections.append(Projection(to_latex_orb(p_str.strip()), terms))
    return projections

###############################################################################
# 4. DATA PROCESSING
###############################################################################

def _base_and_occurrence(token: str) -> Tuple[str, int]:
    """Split a k-point token into its base label and occurrence number.
    E.g. "G2" -> ("G", 2), "M" -> ("M", None). Normalizes Gamma spellings."""
    token = token.strip().upper().replace("GAMMA", "G").replace("Γ", "G")
    m = re.match(r"^([A-Z]+)(\d+)$", token)
    if m:
        return m.group(1), int(m.group(2))
    return token, None

def _index_labels_by_occurrence(labels: List[str]) -> List[Dict[str, int]]:
    """For each position in the k-path, map each base label present there to
    its running occurrence count (1-indexed), so repeated points (e.g. two
    visits to Gamma) can be disambiguated with e.g. "G1"/"G2"."""
    counts: Dict[str, int] = {}
    indexed = []
    for lab in labels:
        cl = lab.replace("$", "").replace("\\", "").upper()
        cl = cl.replace("Γ", "G").replace("GAMMA", "G")
        pt_dict = {}
        for p in [p.strip() for p in cl.split("|")]:
            counts[p] = counts.get(p, 0) + 1
            pt_dict[p] = counts[p]
        indexed.append(pt_dict)
    return indexed

def _find_kpoint_index(indexed_labels: List[Dict[str, int]], base: str, occ: int, start: int = 0) -> int:
    """Return the k-path index of (base, occurrence), searching from `start`. -1 if not found."""
    for i in range(start, len(indexed_labels)):
        pt_dict = indexed_labels[i]
        if base in pt_dict and (occ is None or pt_dict[base] == occ):
            return i
    return -1

def crop_kpath(kpos: List[float], labels: List[str], target_path: str) -> Tuple[float, float]:
    """Resolve a "START-END" spec (e.g. "G-M", "K1-K2") to (xmin, xmax)."""
    targets = [t.strip().upper() for t in target_path.split("-")]
    if len(targets) != 2:
        print("Warning: --kpath format should be START-END (e.g. G-M or K1-K2). Ignoring.")
        return None, None

    t0_base, t0_occ = _base_and_occurrence(targets[0])
    t1_base, t1_occ = _base_and_occurrence(targets[1])
    indexed_labels = _index_labels_by_occurrence(labels)

    start_idx = _find_kpoint_index(indexed_labels, t0_base, t0_occ)
    end_idx = _find_kpoint_index(indexed_labels, t1_base, t1_occ, start=start_idx + 1) if start_idx != -1 else -1

    if start_idx == -1 or end_idx == -1:
        print(f"Warning: could not resolve k-path '{target_path}'. Check your KLABELS. Plotting full path instead.")
        return None, None

    start_k, end_k = kpos[start_idx], kpos[end_idx]
    if start_k == end_k:
        print(f"Warning: start and end of '{target_path}' evaluate to the same k-value ({start_k}). Ignoring.")
        return None, None
    return min(start_k, end_k), max(start_k, end_k)

def crop_around_kpoint(kpos: List[float], labels: List[str], spec: str) -> Tuple[float, float]:
    """Resolve a "POINT:FRAC" or "POINT:LEFT_FRAC,RIGHT_FRAC" spec to (xmin, xmax).

    FRAC is the fraction of the distance to the neighboring k-point (0-1) to
    include on that side, e.g. "G:0.3" zooms to 30% of the way from Gamma
    towards its neighbors on both sides. "K2:0.2,0.5" zooms around the second
    occurrence of K, 20% towards the previous point and 50% towards the next.
    """
    if ":" not in spec:
        print(f"Warning: --around format should be POINT:FRAC or POINT:LEFT,RIGHT (e.g. G:0.3). Ignoring.")
        return None, None

    point_str, frac_str = spec.split(":", 1)
    fracs = [f.strip() for f in frac_str.split(",") if f.strip()]
    try:
        if len(fracs) == 1:
            frac_left = frac_right = float(fracs[0])
        elif len(fracs) == 2:
            frac_left, frac_right = float(fracs[0]), float(fracs[1])
        else:
            raise ValueError
    except ValueError:
        print(f"Warning: could not parse fraction(s) in --around '{spec}'. Ignoring.")
        return None, None

    frac_left = min(max(frac_left, 0.0), 1.0)
    frac_right = min(max(frac_right, 0.0), 1.0)

    base, occ = _base_and_occurrence(point_str)
    indexed_labels = _index_labels_by_occurrence(labels)
    idx = _find_kpoint_index(indexed_labels, base, occ)
    if idx == -1:
        print(f"Warning: k-point '{point_str}' not found in KLABELS. Ignoring --around.")
        return None, None

    if idx > 0:
        xmin = kpos[idx] - frac_left * (kpos[idx] - kpos[idx - 1])
    else:
        if frac_left > 0:
            print(f"Warning: '{point_str}' has no preceding k-point; left bound clipped to itself.")
        xmin = kpos[idx]

    if idx < len(kpos) - 1:
        xmax = kpos[idx] + frac_right * (kpos[idx + 1] - kpos[idx])
    else:
        if frac_right > 0:
            print(f"Warning: '{point_str}' has no following k-point; right bound clipped to itself.")
        xmax = kpos[idx]

    return xmin, xmax

###############################################################################
# 5. UNIFIED PLOTTING ENGINE
###############################################################################

def plot_bands(args):
    figsize = DEFAULT_FIGSIZE
    if args.figsize:
        try: figsize = tuple(map(float, args.figsize.split(",")))
        except: pass
    
    fig, ax = plt.subplots(figsize=figsize)
    kl_kpos, kl_labels = parse_klables(args.klabels)
    all_E_for_limits = []

    # Parse common colors
    parsed_colors = [c.strip() for c in args.colors.split(",")] if args.colors else []

    # Parse highlight-band overrides (band index -> color)
    highlight_map = {}
    if getattr(args, "highlight_bands", None):
        h_bands = [int(b.strip()) for b in args.highlight_bands.split(",") if b.strip()]
        h_colors = [c.strip() for c in args.highlight_colors.split(",")] if getattr(args, "highlight_colors", None) else [WANNIER_COLOR]
        if not h_colors: h_colors = [WANNIER_COLOR]
        for i, b_idx in enumerate(h_bands):
            highlight_map[b_idx] = h_colors[i % len(h_colors)]

    # --- MODE: PROJECTED ---
    if args.mode == "projected":
        p_bands = load_all_pband(args.pband_pattern)
        if not p_bands: raise SystemExit(f"No PBAND files found for '{args.pband_pattern}'.")
        
        merged = {}
        target_spins = ["NOSPIN", "SOC", "UP", "DW"] if args.spin in ("both", "soc") else [args.spin.upper()]
        for s in target_spins:
            if s in p_bands:
                m_spin = {}
                for b_idx, bdata in p_bands[s].items():
                    m_b = m_spin.setdefault(b_idx, {"k": bdata["k"], "E": bdata["E"] - args.fermi, "weights": {}})
                    for elem, o_dict in bdata["weights"].items():
                        e_m = m_b["weights"].setdefault(elem, {})
                        for orb, arr in o_dict.items(): e_m[orb] = e_m.get(orb, 0) + arr
                merged[s] = m_spin

        projs = parse_projection_spec(args.projections)
        colors = parsed_colors if parsed_colors else DEFAULT_PROJ_COLORS
        
        for spin, m_bands in merged.items():
            for b_idx, b in m_bands.items():
                line_color = highlight_map.get(b_idx, BAND_COLOR_SINGLE)
                ax.plot(b["k"], b["E"], color=line_color, lw=BAND_LINEWIDTH, ls="-", zorder=1)
                all_E_for_limits.append(b["E"])
            
            for iproj, proj in enumerate(projs):
                c = colors[iproj % len(colors)]
                for b in m_bands.values():
                    w = np.zeros(len(b["k"]))
                    for term in proj.terms:
                        for elem, o_dict in b["weights"].items():
                            if term.element not in ("ALL", elem): continue
                            for orb, arr in o_dict.items():
                                match_orb = term.orb_spec.upper() == "ALL" or orb.lower() in ORBITAL_GROUPS.get(term.orb_spec.lower(), [term.orb_spec.lower()])
                                if match_orb: w += arr
                    
                    mask = w > BUBBLE_WEIGHT_CUTOFF
                    if np.any(mask):
                        sizes = BUBBLE_MARKER_MAX_SIZE * (w[mask] ** BUBBLE_EXPONENT)
                        ax.scatter(b["k"][mask], b["E"][mask], s=sizes, c=c, edgecolors="none", alpha=BUBBLE_MARKER_ALPHA, zorder=2+iproj)
        
        if not args.no_legend:
            labels = [l.strip() for l in args.labels.split(",")] if args.labels else [p.expr for p in projs]
            handles = [Line2D([0], [0], marker="o", ls="None", markersize=6, color=colors[i%len(colors)]) for i in range(len(projs))]
            ax.legend(handles, labels, fontsize=LEGEND_FONTSIZE, loc=LEGEND_LOC, frameon=LEGEND_FRAMEON)

    # --- MODE: DEFAULT or WANNIER ---
    else:
        dft_bands, dft_spin_mode = parse_band_dat(args.band_file)
        if not dft_bands: raise SystemExit(f"No DFT band data in {args.band_file}")
        
        # Color mapping for Default mode
        c_single = parsed_colors[0] if parsed_colors else BAND_COLOR_SINGLE
        c_up = parsed_colors[0] if parsed_colors else BAND_COLOR_UP
        c_dw = parsed_colors[1] if (len(parsed_colors) > 1) else (parsed_colors[0] if parsed_colors else BAND_COLOR_DOWN)

        plot_up = args.spin in ("up", "both") and dft_spin_mode == "spins"
        plot_dw = args.spin in ("down", "dw", "both") and dft_spin_mode == "spins"
        plot_soc_nospin = (args.spin in ("nospin", "soc") or dft_spin_mode == "nospin")
        
        # Get the first band index safely to prevent array ambiguity in labels
        first_band_idx = list(dft_bands.keys())[0] if dft_bands else None

        for b_idx, b in dft_bands.items():
            k = b["k"]
            is_first = (b_idx == first_band_idx)
            hl_color = highlight_map.get(b_idx)
            zorder_hl = 3 if hl_color is not None else 2

            if plot_soc_nospin:
                E = b["E"] - args.fermi
                ax.plot(k, E, color=(hl_color if hl_color is not None else c_single), lw=BAND_LINEWIDTH, ls="-", zorder=zorder_hl, label="DFT" if is_first else "")
                all_E_for_limits.append(E)
            if plot_up:
                E = b["E_up"] - args.fermi
                ax.plot(k, E, color=(hl_color if hl_color is not None else c_up), lw=BAND_LINEWIDTH, ls="-", zorder=zorder_hl, label=r"Spin $\uparrow$" if is_first else "")
                all_E_for_limits.append(E)
            if plot_dw:
                E = b["E_dw"] - args.fermi
                ax.plot(k, E, color=(hl_color if hl_color is not None else c_dw), lw=BAND_LINEWIDTH, ls="-", zorder=zorder_hl, label=r"Spin $\downarrow$" if is_first else "")
                all_E_for_limits.append(E)

        if args.mode == "wannier" and args.wannier_file:
            wk, wE = load_wannier_dat(args.wannier_file)
            if wk.size > 0:
                E_w_shift = wE - args.fermi_wannier
                for ib in range(E_w_shift.shape[1]):
                    ax.plot(wk, E_w_shift[:, ib], marker=WANNIER_MARKER, ls="none", markersize=WANNIER_MARKER_SIZE, 
                            color=WANNIER_COLOR, alpha=WANNIER_ALPHA, zorder=1, label=args.wannier_label if ib==0 else "")
                    all_E_for_limits.append(E_w_shift[:, ib])

        if not args.no_legend:
            handles, labels = ax.get_legend_handles_labels()
            if handles: ax.legend(fontsize=LEGEND_FONTSIZE, loc=LEGEND_LOC, frameon=LEGEND_FRAMEON)

    # --- COMMON AESTHETICS ---
    if all_E_for_limits:
        all_concat = np.concatenate(all_E_for_limits)
        emin = args.emin if args.emin is not None else float(all_concat.min() - 0.2)
        emax = args.emax if args.emax is not None else float(all_concat.max() + 0.2)
    else: emin, emax = -5.0, 5.0
    
    ax.axhline(0.0, color="black", lw=0.8, ls="dotted", zorder=0)
    
    xlim_min, xlim_max = None, None
    if kl_kpos:
        for kx in kl_kpos: ax.axvline(kx, color=GRID_COLOR, lw=0.8, zorder=0)
        ax.set_xticks(kl_kpos)
        ax.set_xticklabels(kl_labels)
        xlim_min, xlim_max = min(kl_kpos), max(kl_kpos)

        if args.around:
            p_min, p_max = crop_around_kpoint(kl_kpos, kl_labels, args.around)
            if p_min is not None: xlim_min, xlim_max = p_min, p_max
        elif args.kpath:
            p_min, p_max = crop_kpath(kl_kpos, kl_labels, args.kpath)
            if p_min is not None: xlim_min, xlim_max = p_min, p_max

    ax.set_xlim(xlim_min, xlim_max)
    ax.set_ylim(emin, emax)
    ax.set_ylabel("Energy (eV)")
    ax.xaxis.set_minor_locator(ticker.NullLocator())
    
    # Restrict Y-ticks to specific intervals (prevents 0.25 steps) and format to 1 decimal place
    ax.yaxis.set_major_locator(ticker.MultipleLocator(0.2))
    #ax.yaxis.set_major_locator(ticker.MaxNLocator(steps=[1, 2, 5, 10]))
    ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%.1f'))
    
    if args.title: ax.set_title(args.title)

    fig.tight_layout()
    if args.output: fig.savefig(args.output, dpi=300)
    else: plt.show()

###############################################################################
# 6. COMMAND LINE INTERFACE
###############################################################################

def build_parser() -> argparse.ArgumentParser:
    description = (
        "Publication-ready band structure plotter for VASP (vaspkit BAND.dat / "
        "PBAND_*.dat) and Wannier90 output.\n\n"
        "MODES\n"
        "  default    Plot DFT bands from BAND.dat (auto-detects spin-polarized,\n"
        "             non-spin-polarized, and SOC calculations).\n"
        "  wannier    Overlay Wannier90-interpolated bands on top of the DFT bands.\n"
        "  projected  Plot orbital/element-projected 'fatband' bubbles from\n"
        "             PBAND_*.dat files."
    )
    epilog = (
        "EXAMPLES\n"
        "  plt_band.py default\n"
        "  plt_band.py default --spin up --fermi 5.9812\n"
        "  plt_band.py wannier --wannier-file wannier_band.dat --fermi-wannier 5.9812\n"
        "  plt_band.py projected --projections \"Pr.d, Zn.p, Pb.p\" --labels \"Pr-d, Zn-p, Pb-p\"\n"
        "  plt_band.py default --kpath G-M                 # crop to the full Gamma->M segment\n"
        "  plt_band.py default --around G:0.3               # zoom to 30% of the way from Gamma\n"
        "                                                     towards its neighbors on both sides\n"
        "  plt_band.py default --around K2:0.2,0.5           # zoom around the 2nd occurrence of K,\n"
        "                                                     20% back / 50% forward\n"
    )
    parser = argparse.ArgumentParser(
        prog="plt_band.py",
        description=description,
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument("mode", choices=["default", "wannier", "projected"], help="Plotting mode (see above).")

    files = parser.add_argument_group("input files")
    files.add_argument("--band-file", default="BAND.dat", help="DFT band data (vaspkit BAND.dat format). Default: BAND.dat")
    files.add_argument("--klabels", default="KLABELS", help="High-symmetry k-point labels file (vaspkit KLABELS format). Default: KLABELS")
    files.add_argument("--wannier-file", default=None, help="Wannier90 band data file. Required for --mode wannier.")
    files.add_argument("--pband-pattern", default="PBAND_*.dat", help="Glob pattern for projected-band files. Default: PBAND_*.dat")

    data = parser.add_argument_group("data selection")
    data.add_argument("--spin", choices=["up", "down", "dw", "both", "nospin", "soc"], default="both", help="Which spin channel(s) to plot. Default: both")
    data.add_argument("--fermi", type=float, default=0.0, help="Fermi energy (eV) to shift DFT/projected bands to E=0. Default: 0.0")
    data.add_argument("--fermi-wannier", type=float, default=0.0, help="Fermi energy (eV) to shift the Wannier overlay (mode=wannier only). Default: 0.0")

    kpath = parser.add_argument_group("k-path window")
    kpath.add_argument("--kpath", metavar="START-END", default=None, help="Crop the x-axis to one segment, e.g. G-M or K1-K2 for repeated labels.")
    kpath.add_argument("--around", metavar="POINT:FRAC[,FRAC]", default=None,
                        help="Zoom around one k-point. FRAC is the fraction (0-1) of the distance "
                             "to the neighboring point to keep on each side, e.g. G:0.3 or K2:0.2,0.5 "
                             "(left,right). Takes priority over --kpath if both are given.")
    kpath.add_argument("--emin", type=float, default=None, help="Y-axis minimum energy (eV). Default: auto.")
    kpath.add_argument("--emax", type=float, default=None, help="Y-axis maximum energy (eV). Default: auto.")

    proj = parser.add_argument_group("projected mode (--mode projected)")
    proj.add_argument("--projections", default="ALL", help="Comma-separated orbital projections, e.g. 's,p,d' or 'Fe.d, O.p'. Default: ALL")
    proj.add_argument("--labels", default=None, help="Custom legend labels for --projections, comma-separated, in the same order.")

    wan = parser.add_argument_group("wannier mode (--mode wannier)")
    wan.add_argument("--wannier-label", default="Wannier90", help="Legend label for the Wannier overlay. Default: Wannier90")

    style = parser.add_argument_group("appearance")
    style.add_argument("--figsize", metavar="W,H", default=None, help="Figure size in inches, e.g. '3,2'. Default: 3,2")
    style.add_argument("--colors", metavar="C1,C2,...", default=None, help="Comma-separated colors (default mode: spin/single bands; projected mode: projections).")
    style.add_argument("--highlight-bands", metavar="I1,I2,...", default=None, help="Comma-separated band indices (1-based) to color individually, e.g. '3,5,7'.")
    style.add_argument("--highlight-colors", metavar="C1,C2,...", default=None, help="Colors for --highlight-bands, in order. Cycles if fewer colors than bands.")
    style.add_argument("--title", default=None, help="Plot title.")
    style.add_argument("--no-legend", action="store_true", help="Disable the legend.")

    out = parser.add_argument_group("output")
    out.add_argument("--output", default="band_plot.pdf", help="Output filename (extension sets format). Default: band_plot.pdf")

    return parser

def main():
    parser = build_parser()
    args = parser.parse_args()
    plot_bands(args)

if __name__ == "__main__":
    main()