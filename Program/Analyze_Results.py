#!/usr/bin/env python3
"""Turn the result files of Mutation_Screening.py into ddG tables and figures.

For every energy file given with --EnergyInput the zip contains (TAG is
``stability`` or ``binding_<group1>_<group2>``):

(1) ddG_<TAG>.txt              ddG = E(mutant) - E(wild-type), one line per mutation
(3) ddG_matrix_<TAG>.csv       residue x amino-acid matrix of ddG (alphabetical columns)
(4) ddG_heatmap_<TAG>.png      mutational-landscape heatmap
(2) ddG_<TAG>_bfactor.pdb      structure with a per-residue ddG summary in the B-factor
    view_<TAG>.pml             PyMOL script that colours it (blue = stabilising,
                               red = destabilising, grey = not screened)
    residue_summary_<TAG>.csv  the per-residue summary behind the 3D colouring

and, for all files together,

(2)+(4) interactive_viewer.html   heatmap and 3D structure side by side; clicking a
                                  heatmap row highlights that residue in 3D.

The script delivers ONE file: ``<output>.zip`` (default ``analysis.zip``).  Every
file above is created in a temporary folder and only the verified archive is
written to disk, so nothing else is left behind.  Inside the zip all files sit in
one top-level folder named after the archive; unzip it before opening the viewer.
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import math
import os
import re
import sys
import tempfile
import zipfile
from collections import OrderedDict
from typing import Dict, List, Optional, Tuple

import numpy as np

from function import AMINO_ACIDS, group_identical_chains, read_chains

log = logging.getLogger("evoef_analysis")

AA_TABLE = AMINO_ACIDS                      # alphabetical: A C D E F G H I K L ...
AA_PLOT = list("AVLIMCFWYGPSTNQHKRDE")      # grouped by chemistry, for the figures
METRICS = ("mean", "median", "min", "max")
NODATA_B = -99.0                            # B-factor marking residues without data
CDN_3DMOL = "https://cdn.jsdelivr.net/npm/3dmol@3.0.0/build/3Dmol-min.js"
TOKEN = re.compile(r"^([A-Z])([A-Za-z0-9])(-?\d+)([A-Z])$")


# --------------------------------------------------------------------------
# Reading the screening results
# --------------------------------------------------------------------------
def read_energy_file(path: str) -> Tuple[float, "OrderedDict[str, float]"]:
    """Return (wild-type energy, {mutation label: energy}); the last duplicate wins."""
    wild_type = None
    energies: "OrderedDict[str, float]" = OrderedDict()
    duplicates = 0
    with open(path) as handle:
        for number, line in enumerate(handle, 1):
            parts = line.split()
            if not parts:
                continue
            try:
                if len(parts) != 2:
                    raise ValueError
                label, value = parts[0], float(parts[1])
            except ValueError:
                raise ValueError(f"{path}, line {number}: expected "
                                 f"'<mutation> <energy>', got {line.strip()!r}") from None
            if label == "Wild-type":
                wild_type = value
            else:
                duplicates += label in energies
                energies[label] = value
    if wild_type is None:
        raise ValueError(f"{path}: no 'Wild-type' line found")
    if duplicates:
        log.warning("%s: %d repeated mutation(s); the last value is used",
                    path, duplicates)
    return wild_type, energies


def tag_for(path: str) -> str:
    stem = os.path.splitext(os.path.basename(path))[0]
    if stem.startswith("wt_mutant_stability_file"):
        return "stability"
    if stem.startswith("wt_mutant_binding_result_"):
        return "binding_" + stem[len("wt_mutant_binding_result_"):]
    return re.sub(r"\W+", "_", stem)


# --------------------------------------------------------------------------
# Molecules (groups of identical chains) and mapping of mutation labels
# --------------------------------------------------------------------------
class Molecule:
    """One group of identical chains; rows of every table/figure."""

    def __init__(self, index: int, chain_ids: List[str], chains) -> None:
        self.index = index
        self.chain_ids = chain_ids
        ref = chains[chain_ids[0]]
        self.wt = [aa for aa, _ in ref.residues]
        # sites[p] = [(chain, residue number), ...] -> the copies of position p
        self.sites = [[(c, chains[c].residues[p][1]) for c in chain_ids]
                      for p in range(len(ref.residues))]

    def row_label(self, p: int) -> str:
        return f"{self.wt[p]}{self.sites[p][0][1]}"

    def copies(self, p: int) -> str:
        return ";".join(f"{c}{n}" for c, n in self.sites[p])

    @property
    def title(self) -> str:
        copies = "copy" if len(self.chain_ids) == 1 else "identical copies"
        return (f"Molecule {self.index + 1}: chain{'s' if len(self.chain_ids) > 1 else ''} "
                f"{','.join(self.chain_ids)} ({len(self.chain_ids)} {copies})")


def build_molecules(pdb_file: str) -> Tuple[List[Molecule], Dict[Tuple[str, int], Tuple[int, int]]]:
    chains, _ = read_chains(pdb_file)
    molecules = [Molecule(i, group, chains)
                 for i, group in enumerate(group_identical_chains(chains))]
    site_of = {}
    for mol in molecules:
        for p, copies in enumerate(mol.sites):
            for chain, number in copies:
                site_of[(chain, number)] = (mol.index, p)
    return molecules, site_of


def map_labels(energies, wild_type, molecules, site_of):
    """Return {(molecule, position, aa): (ddG, E_mutant, label)}."""
    mapped: Dict[Tuple[int, int, str], Tuple[float, float, str]] = {}
    bad_label = unknown_site = wrong_wt = conflicts = partial = 0
    for label, energy in energies.items():
        tokens = []
        for token in label.split(","):
            match = TOKEN.match(token)
            if match is None:
                break
            tokens.append(match.groups())
        else:
            sites = {site_of.get((chain, int(num))) for _, chain, num, _ in tokens}
            mutants = {mut for *_, mut in tokens}
            if None in sites or len(sites) != 1 or len(mutants) != 1:
                unknown_site += 1
                continue
            mol_i, pos = sites.pop()
            mol = molecules[mol_i]
            if any(wt != mol.wt[pos] for wt, *_ in tokens):
                wrong_wt += 1
                continue
            key = (mol_i, pos, mutants.pop())
            if key in mapped:
                conflicts += 1
                continue
            partial += len(tokens) != len(mol.chain_ids)
            mapped[key] = (energy - wild_type, energy, label)
            continue
        bad_label += 1
    for count, message in (
            (bad_label, "mutation label(s) could not be parsed"),
            (unknown_site, "mutation(s) refer to residues/chains not found (or inconsistent) in the structure"),
            (wrong_wt, "mutation(s) whose wild-type residue differs from the structure"),
            (conflicts, "mutation(s) hit a position/substitution that was already filled; first kept")):
        if count:
            log.warning("%d %s", count, message)
    if partial:
        log.warning("%d mutation(s) were applied to only some of the identical copies "
                    "(--MutChain); they share the row of the all-copies mutation", partial)
    return mapped


def build_matrices(mapped, molecules) -> List[np.ndarray]:
    """One (positions x 20) array per molecule, columns in AA_TABLE order, NaN = no data."""
    matrices = [np.full((len(m.wt), len(AA_TABLE)), np.nan) for m in molecules]
    for (mol_i, pos, aa), (ddg, _, _) in mapped.items():
        matrices[mol_i][pos, AA_TABLE.index(aa)] = ddg
    return matrices


def residue_metrics(matrix: np.ndarray, clip: float):
    """Per-position summaries of the (clipped) ddG values."""
    out = {name: np.full(matrix.shape[0], np.nan) for name in METRICS}
    for i, row in enumerate(matrix):
        values = np.clip(row[~np.isnan(row)], -clip, clip)
        if values.size:
            out["mean"][i], out["median"][i] = values.mean(), np.median(values)
            out["min"][i], out["max"][i] = values.min(), values.max()
    return out, (~np.isnan(matrix)).sum(axis=1)


def sign_words(tag: str):
    """(blue-end, red-end) wording: a negative ddG is the favourable direction."""
    if tag.startswith("binding"):
        return "Tighter binding", "Weaker binding"
    return "Stabilizing", "Destabilizing"


# --------------------------------------------------------------------------
# Writers: (1) text, (3) matrix, per-residue summary
# --------------------------------------------------------------------------
def write_ddg_text(path, tag, wild_type, mapped, molecules):
    with open(path, "w") as handle:
        handle.write(f"# {tag}: ddG = E(mutant) - E(wild-type); wild-type energy = {wild_type:.2f}\n")
        handle.write("# positive = destabilising / weaker binding, negative = stabilising / tighter binding\n")
        handle.write("mutation\tE_mutant\tE_wild-type\tddG\n")
        for key in sorted(mapped, key=lambda k: (k[0], k[1], AA_TABLE.index(k[2]))):
            ddg, energy, label = mapped[key]
            handle.write(f"{label}\t{energy:.2f}\t{wild_type:.2f}\t{ddg:.2f}\n")


def write_matrix_csv(path, matrices, molecules):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["molecule", "residue", "copies"] + AA_TABLE)
        for mol, matrix in zip(molecules, matrices):
            for p in range(len(mol.wt)):
                writer.writerow([mol.index + 1, mol.row_label(p), mol.copies(p)] +
                                ["" if math.isnan(v) else f"{v:.2f}" for v in matrix[p]])


def write_summary_csv(path, metrics, counts, molecules):
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["molecule", "residue", "copies", "n_substitutions"] + list(METRICS))
        for mol, met, n in zip(molecules, metrics, counts):
            for p in range(len(mol.wt)):
                writer.writerow([mol.index + 1, mol.row_label(p), mol.copies(p), int(n[p])] +
                                ["" if math.isnan(met[m][p]) else f"{met[m][p]:.2f}"
                                 for m in METRICS])


# --------------------------------------------------------------------------
# (2) Structure colouring
# --------------------------------------------------------------------------
def first_model_lines(pdb_file: str) -> List[str]:
    lines = []
    with open(pdb_file) as handle:
        for line in handle:
            if line.startswith("ENDMDL"):
                break
            lines.append(line.rstrip("\n"))
    return lines


def write_bfactor_pdb(path, pdb_lines, molecules, metrics, metric):
    """Copy the structure with the per-residue ddG summary in the B-factor column.

    The value of a position is written to every identical copy; residues without
    a value (not screened, hetero atoms, insertion codes) get NODATA_B.
    """
    value_of = {}
    for mol, met in zip(molecules, metrics):
        for p, copies in enumerate(mol.sites):
            value = met[metric][p]
            if not math.isnan(value):
                for site in copies:
                    value_of[site] = float(value)
    with open(path, "w") as handle:
        for line in pdb_lines:
            if line.startswith(("ATOM", "HETATM")):
                line = line.ljust(80)
                value = NODATA_B
                if line[26] == " ":
                    value = value_of.get((line[21], int(line[22:26])), NODATA_B)
                line = (line[:60] + f"{value:6.2f}" + line[66:]).rstrip()
            handle.write(line + "\n")


def write_pml(path, pdb_name, tag, metric, clip, hotspot, unit):
    negative, positive = sign_words(tag)
    negative_l, positive_l = negative.lower(), positive.lower()
    script = f"""# PyMOL script written by Analyze_Results.py  ({tag}, per-residue {metric} ddG)
# Blue = stabilising / tighter binding, red = destabilising / weaker binding,
# grey = no data.  Every identical copy of an oligomer carries the same value.
load {pdb_name}, ddG
bg_color white
hide everything, ddG
show cartoon, ddG
set cartoon_fancy_helices, 1
spectrum b, blue_white_red, (ddG and b > -90), minimum=-{clip}, maximum={clip}
color grey70, (ddG and b < -90)
select hotspots, byres (ddG and name CA and b > {hotspot})
show sticks, hotspots
util.cnc hotspots
ramp_new ddG_scale, none, [-{clip}, 0, {clip}], [blue, white, red]
orient ddG

# Legend. PyMOL cannot attach text to its colour bar, so the key is printed to the
# console and also shown as one label under the molecule. The label is anchored in 3D,
# so it can be clipped or hidden after rotating or zooming. Re-run the script to restore it.
python
from pymol import cmd
print("ddG colour key: blue = {negative_l} (ddG < 0), red = {positive_l} (ddG > 0), "
      "units {unit}, scale clipped at +/-{clip:g}")
(x0, y0, z0), (x1, y1, z1) = cmd.get_extent("ddG")
r = max(x1 - x0, y1 - y0, z1 - z0) / 2.0
cmd.pseudoatom("ddG_legend", pos=list(cmd.get_view()[12:15]))
cmd.hide("everything", "ddG_legend")
cmd.set("label_color", "black", "ddG_legend")
cmd.set("label_size", 14, "ddG_legend")
cmd.set("label_position", [0.0, -1.08 * r, 0.0], "ddG_legend")
cmd.label("ddG_legend", repr("blue: {negative_l} | red: {positive_l} | ddG in {unit}"))
cmd.set("float_labels", 1)
python end
"""
    with open(path, "w") as handle:
        handle.write(script)


# --------------------------------------------------------------------------
# (4) Heatmap figure
# --------------------------------------------------------------------------
def draw_heatmap(path, tag, molecules, matrices, clip, per_row, unit):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    columns = [AA_TABLE.index(a) for a in AA_PLOT]
    panels = [(m.index, s, min(len(m.wt), s + per_row))
              for m in molecules for s in range(0, len(m.wt), per_row)]
    width = max(8.0, per_row * 0.2 + 2.5)
    height = len(panels) * (len(AA_PLOT) * 0.17 + 1.0) + 0.8
    fig, axes = plt.subplots(len(panels), 1, figsize=(width, height),
                             squeeze=False, layout="constrained")
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#e4e4e4")
    image = None
    for ax, (mi, start, end) in zip(axes[:, 0], panels):
        mol = molecules[mi]
        data = np.ma.masked_invalid(matrices[mi][start:end][:, columns].T)
        image = ax.imshow(data, cmap=cmap, vmin=-clip, vmax=clip,
                          aspect="auto", interpolation="nearest")
        for i in range(end - start):                       # dot on the wild-type cell
            ax.plot(i, AA_PLOT.index(mol.wt[start + i]), ".", color="black", ms=2.5)
        ax.set_yticks(range(len(AA_PLOT)))
        ax.set_yticklabels(AA_PLOT, fontsize=6)
        ax.set_xticks(range(end - start))
        ax.set_xticklabels([mol.row_label(p) for p in range(start, end)],
                           rotation=90, fontsize=5)
        ax.tick_params(length=2, pad=1)
        if start == 0:
            ax.set_title(mol.title, loc="left", fontsize=9)
    cbar = fig.colorbar(image, ax=axes[:, 0].tolist(), shrink=0.6, pad=0.01)
    cbar.set_label(f"\u0394\u0394G ({unit})", fontsize=10)
    cbar.set_ticks([-clip, 0, clip])
    cbar.set_ticklabels([f"\u2264 \u2212{clip:g}", "0", f"\u2265 +{clip:g}"])
    negative, positive = sign_words(tag)
    cbar.ax.text(0.5, 1.025, f"{positive}\n(\u0394\u0394G > 0)", transform=cbar.ax.transAxes,
                 ha="center", va="bottom", color="#b2182b", fontsize=9, fontweight="bold")
    cbar.ax.text(0.5, -0.025, f"{negative}\n(\u0394\u0394G < 0)", transform=cbar.ax.transAxes,
                 ha="center", va="top", color="#2166ac", fontsize=9, fontweight="bold")
    fig.suptitle(f"Mutational landscape - {tag}  (rows: mutant amino acid; "
                 f"dot = wild type; grey = not screened)", fontsize=10)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# (2)+(4) Interactive viewer
# --------------------------------------------------------------------------
HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Mutation screening viewer</title>
<style>
 body{margin:0;font-family:Arial,Helvetica,sans-serif;font-size:13px;color:#222}
 #bar{padding:6px 10px;background:#f1f1f1;border-bottom:1px solid #ccc;display:flex;gap:14px;align-items:center;flex-wrap:wrap}
 #status{margin-left:auto;font-family:monospace;min-width:320px}
 #main{display:flex;height:calc(100vh - 42px)}
 #left{flex:0 0 auto;max-width:55%;overflow:auto;border-right:1px solid #ccc}
 #right{flex:1;position:relative;min-width:0}
 #viewer{position:absolute;inset:0}
 table{border-collapse:separate;border-spacing:1px}
 th,td{padding:0;text-align:center}
 thead th{position:sticky;top:0;background:#fff;z-index:2;font-size:11px;width:19px}
 thead th:first-child{width:auto;text-align:left;padding-left:6px}
 th.res{text-align:left;padding:0 6px;font-weight:bold;white-space:nowrap;background:#fff;position:sticky;left:0;z-index:1}
 th.res small{font-weight:normal;color:#666;margin-left:4px}
 td{width:19px;height:16px;cursor:pointer;font-size:9px;color:#222}
 td.nodata{background:#e4e4e4}
 td.wt{background:#fff;color:#000}
 tr.mol td{background:#dde6f3;font-weight:bold;text-align:left;padding:3px 6px;cursor:default}
 tr.sel th.res{background:#ffe9a8}
 td.cell{outline:2px solid #000;outline-offset:-2px}
 #key{display:inline-flex;align-items:center;gap:8px;line-height:1.15}
 #key .end{display:flex;flex-direction:column}
 #key .end small{font-size:11px;color:#555}
 #key .neg{text-align:right;color:#2166ac}
 #key .pos{text-align:left;color:#b2182b}
 #key .scale{display:flex;flex-direction:column;width:170px}
 #legend{display:block;width:100%;height:12px;border:1px solid #bbb;background:linear-gradient(to right,rgb(33,102,172),#fff,rgb(178,24,43))}
 #key .ticks{display:flex;justify-content:space-between;font-size:11px;font-style:normal;color:#444}
 #key .ticks i{font-style:normal}
 #nogl{padding:20px;color:#900}
</style>
__SCRIPT_TAG__
</head><body>
<div id="bar">
 <label>Energy <select id="tag"></select></label>
 <label>3D colour: per-residue <select id="metric"></select> ddG</label>
 <span id="key">
  <span class="end neg"><b id="negword"></b><small>&Delta;&Delta;G &lt; 0</small></span>
  <span class="scale"><span id="legend"></span>
    <span class="ticks"><i id="tmin"></i><i>0</i><i id="tmax"></i></span></span>
  <span class="end pos"><b id="posword"></b><small>&Delta;&Delta;G &gt; 0</small></span>
 </span>
 <span id="status">Click a row or cell to show it in 3D.</span>
</div>
<div id="main"><div id="left"><table id="grid"></table></div>
<div id="right"><div id="viewer"></div></div></div>
<script>
const DATA = __PAYLOAD__;
const AA = DATA.aa, CLIP = DATA.clip;
const $ = id => document.getElementById(id);
const tagSel = $("tag"), metricSel = $("metric"), status = $("status");

function rgb(v){                       // diverging blue - white - red
  const t = Math.max(-1, Math.min(1, v / CLIP)), w = [255,255,255];
  const end = t < 0 ? [33,102,172] : [178,24,43], a = Math.abs(t);
  return w.map((c,i) => Math.round(c + (end[i]-c)*a));
}
const css = v => "rgb(" + rgb(v).join(",") + ")";
const hex = v => "#" + rgb(v).map(c => c.toString(16).padStart(2,"0")).join("");

/* ---- lookups ---- */
const SITE = {};                       // "chain:resi" -> [molecule, row]
DATA.molecules.forEach((m, mi) => m.rows.forEach((r, ri) =>
  r.sites.forEach(s => { SITE[s[0] + ":" + s[1]] = [mi, ri]; })));

/* ---- table ---- */
const grid = $("grid");
const head = grid.createTHead().insertRow();
head.appendChild(document.createElement("th")).textContent = "residue (copies)";
AA.forEach(a => { head.appendChild(document.createElement("th")).textContent = a; });
const body = grid.createTBody();
const rowEls = [];
DATA.molecules.forEach((m, mi) => {
  const mr = body.insertRow(); mr.className = "mol";
  const c = mr.insertCell(); c.colSpan = AA.length + 1; c.textContent = m.name;
  rowEls[mi] = [];
  m.rows.forEach((r, ri) => {
    const tr = body.insertRow(); tr.dataset.m = mi; tr.dataset.r = ri;
    const th = document.createElement("th"); th.className = "res";
    th.textContent = r.label;
    const small = document.createElement("small"); small.textContent = "(" + r.copies + ")";
    th.appendChild(small); tr.appendChild(th);
    AA.forEach((a, ai) => { const td = tr.insertCell(); td.dataset.a = ai; });
    rowEls[mi][ri] = tr;
  });
});

function paint(){
  const ds = DATA.datasets[tagSel.value];
  DATA.molecules.forEach((m, mi) => m.rows.forEach((r, ri) => {
    const cells = rowEls[mi][ri].cells;
    AA.forEach((a, ai) => {
      const td = cells[ai + 1], v = ds.values[mi][ri][ai];
      td.className = ""; td.textContent = "";
      if (a === r.wt) { td.className = "wt"; td.textContent = "\u2022"; td.style.background = ""; }
      else if (v === null) { td.className = "nodata"; td.style.background = ""; }
      else { td.style.background = css(v); }
    });
  }));
}

/* ---- 3D viewer ---- */
let viewer = null, selected = null;
function atomColor(atom){
  const s = SITE[atom.chain + ":" + atom.resi];
  if (!s) return "#bbbbbb";
  const v = DATA.datasets[tagSel.value].summary[metricSel.value][s[0]][s[1]];
  return v === null ? "#bbbbbb" : hex(v);
}
function baseStyle(){
  viewer.setStyle({}, {cartoon: {colorfunc: atomColor}});
}
function show(mi, ri, ai){
  if (!viewer) return;
  const r = DATA.molecules[mi].rows[ri];
  viewer.removeAllLabels();
  baseStyle();
  r.sites.forEach(s => {
    viewer.addStyle({chain: s[0], resi: s[1]}, {stick: {colorscheme: "yellowCarbon", radius: 0.2}});
    viewer.addLabel(r.label + (ai === null ? "" : "\u2192" + AA[ai]),
      {fontSize: 12, backgroundOpacity: 0.6, backgroundColor: "white", fontColor: "black"},
      {chain: s[0], resi: s[1], atom: "CA"});
  });
  const sel = {or: r.sites.map(s => ({chain: s[0], resi: s[1]}))};
  viewer.zoomTo({within: {distance: 12, sel: sel}}, 600);      // residue plus its surroundings, so the context stays visible
  viewer.render();
}
function recolour(){
  if (!viewer) return;
  baseStyle();
  if (selected) show(selected[0], selected[1], selected[2]); else viewer.render();
}

/* ---- interaction ---- */
function describe(mi, ri, ai){
  const r = DATA.molecules[mi].rows[ri], ds = DATA.datasets[tagSel.value];
  if (ai === null) {
    const v = ds.summary[metricSel.value][mi][ri];
    return r.label + " (" + r.copies + ") " + metricSel.value + " ddG: " + (v === null ? "n/a" : v.toFixed(2));
  }
  const v = ds.values[mi][ri][ai];
  if (AA[ai] === r.wt) return r.label + " (" + r.copies + "): wild type";
  return r.label + "\u2192" + AA[ai] + " in " + r.copies + ": ddG " + (v === null ? "n/a" : v.toFixed(2)) + " " + DATA.unit;
}
grid.addEventListener("mouseover", e => {
  const td = e.target.closest("td"), tr = e.target.closest("tr");
  if (!tr || !tr.dataset.m) return;
  status.textContent = describe(+tr.dataset.m, +tr.dataset.r, td && td.dataset.a !== undefined ? +td.dataset.a : null);
});
grid.addEventListener("click", e => {
  const tr = e.target.closest("tr");
  if (!tr || tr.dataset.m === undefined) return;
  const td = e.target.closest("td");
  const ai = td && td.dataset.a !== undefined ? +td.dataset.a : null;
  document.querySelectorAll("tr.sel").forEach(x => x.classList.remove("sel"));
  document.querySelectorAll("td.cell").forEach(x => x.classList.remove("cell"));
  tr.classList.add("sel"); if (td && ai !== null) td.classList.add("cell");
  selected = [+tr.dataset.m, +tr.dataset.r, ai];
  status.textContent = describe(selected[0], selected[1], ai);
  show(selected[0], selected[1], ai);
});

Object.keys(DATA.datasets).forEach(t => { const o = document.createElement("option"); o.value = o.textContent = t; tagSel.appendChild(o); });
DATA.metrics.forEach(m => { const o = document.createElement("option"); o.value = o.textContent = m; metricSel.appendChild(o); });
$("tmin").textContent = "\u2264 \u2212" + CLIP + " " + DATA.unit;
$("tmax").textContent = "\u2265 +" + CLIP + " " + DATA.unit;
function words(){ const w = DATA.datasets[tagSel.value].words; $("negword").textContent = w[0]; $("posword").textContent = w[1]; }
tagSel.addEventListener("change", () => { words(); paint(); recolour(); });
metricSel.addEventListener("change", recolour);
words(); paint();

if (typeof $3Dmol === "undefined") {
  $("viewer").innerHTML = "<div id='nogl'>3Dmol.js could not be loaded (offline?). The heatmap works; for 3D open the .pml file in PyMOL, or re-create this page with --embed-3dmol.</div>";
} else {
  viewer = $3Dmol.createViewer("viewer", {backgroundColor: "white"});
  viewer.addModel(DATA.pdb, "pdb");
  baseStyle(); viewer.zoomTo(); viewer.render();
}
</script></body></html>
"""


def js_values(array) -> list:
    return [None if math.isnan(v) else round(float(v), 2) for v in array]


def write_html(path, pdb_lines, molecules, datasets, clip, js_source: Optional[str], unit: str):
    payload = {
        "clip": clip,
        "unit": unit,
        "aa": AA_PLOT,
        "metrics": list(METRICS),
        "molecules": [{
            "name": m.title,
            "rows": [{"label": m.row_label(p), "wt": m.wt[p], "copies": m.copies(p),
                      "sites": [[c, n] for c, n in m.sites[p]]}
                     for p in range(len(m.wt))],
        } for m in molecules],
        "datasets": {},
        "pdb": "\n".join(line for line in pdb_lines
                         if line.startswith(("ATOM", "HETATM", "TER"))) + "\nEND\n",
    }
    columns = [AA_TABLE.index(a) for a in AA_PLOT]
    for tag, (matrices, metrics) in datasets.items():
        payload["datasets"][tag] = {
            "words": list(sign_words(tag)),
            "values": [[js_values(row[columns]) for row in matrix] for matrix in matrices],
            "summary": {name: [js_values(met[name]) for met in metrics]
                        for name in METRICS},
        }
    data_json = json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")
    if js_source is None:
        script_tag = f'<script src="{CDN_3DMOL}"></script>'
    else:
        script_tag = "<script>" + js_source.replace("</script>", "<\\/script>") + "</script>"
    with open(path, "w") as handle:
        handle.write(HTML_TEMPLATE.replace("__SCRIPT_TAG__", script_tag)
                     .replace("__PAYLOAD__", data_json))


# --------------------------------------------------------------------------
# Packaging
# --------------------------------------------------------------------------
def resolve_zip_path(output: Optional[str], outdir: Optional[str]) -> str:
    """Absolute path of the archive: --output, else <outdir>.zip, else analysis.zip."""
    path = output or ((outdir.rstrip("/\\") + ".zip") if outdir else "analysis.zip")
    if not path.lower().endswith(".zip"):
        path += ".zip"
    return os.path.abspath(path)


def make_zip(zip_path: str, root: str, base_dir: str, files: List[str]) -> int:
    """Pack ``files`` (all below ``base_dir``) into ``zip_path``; return its size.

    Everything sits in the single top-level folder ``root``.  The archive is
    written under a temporary name, verified, and only then moved into place, so
    a failed run never leaves a broken zip and never damages an existing one.
    """
    partial = zip_path + ".part"
    try:
        with zipfile.ZipFile(partial, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
            for path in files:
                archive.write(path, arcname=f"{root}/{os.path.relpath(path, base_dir)}")
        with zipfile.ZipFile(partial) as archive:
            if archive.testzip() is not None or len(archive.namelist()) != len(files):
                raise OSError("the zip archive failed verification")
        os.replace(partial, zip_path)
    finally:
        if os.path.exists(partial):
            os.remove(partial)
    return os.path.getsize(zip_path)


def positive_float(text: str) -> float:
    value = float(text)
    if value <= 0:
        raise argparse.ArgumentTypeError("must be > 0")
    return value


def existing_file(path: str) -> str:
    if not os.path.isfile(path):
        raise argparse.ArgumentTypeError(f"{path} does not exist or is not a file")
    return path


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="ddG tables, mutational-landscape heatmaps and 3D maps from the "
                    "output of Mutation_Screening.py")
    parser.add_argument("--PDBFile", required=True, type=existing_file,
                        help="Structure the screening was run on (best: the "
                             "<name>_Repair.pdb written by the screening)")
    parser.add_argument("--EnergyInput", nargs="+", required=True, type=existing_file,
                        help="One or more result files (wt_mutant_stability_file.txt, "
                             "wt_mutant_binding_result_*.txt)")
    parser.add_argument("--output", metavar="FILE.zip",
                        help="The single zip archive that receives all results "
                             "(default: analysis.zip)")
    parser.add_argument("--outdir", help=argparse.SUPPRESS)      # old name: NAME -> NAME.zip
    parser.add_argument("--metric", choices=METRICS, default="mean",
                        help="Per-residue summary written to the B-factor column / .pml "
                             "(default: mean over the screened substitutions)")
    parser.add_argument("--clip", type=positive_float, default=5.0,
                        help="Colour range and summary clipping, in kcal/mol (default: 5)")
    parser.add_argument("--unit", default="kcal/mol",
                        help="Energy-unit label shown in figures and the viewer "
                             "(default: kcal/mol)")
    parser.add_argument("--hotspot", type=float, default=1.5,
                        help="Residues above this per-residue value are shown as sticks "
                             "in the .pml (default: 1.5)")
    parser.add_argument("--per-row", type=int, default=100,
                        help="Residues per heatmap panel in the PNG (default: 100)")
    parser.add_argument("--embed-3dmol", metavar="3Dmol-min.js", type=existing_file,
                        help="Inline this local copy of 3Dmol.js in the HTML so it works "
                             "offline (default: load it from a CDN)")
    parser.add_argument("--no-png", action="store_true", help="Skip the matplotlib heatmaps")
    args = parser.parse_args(argv)
    if args.output and args.outdir:
        parser.error("use either --output or the old --outdir, not both")
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    tags = [tag_for(p) for p in args.EnergyInput]
    if len(set(tags)) != len(tags):
        log.error("Two input files map to the same name (%s)", ", ".join(tags))
        return 1
    zip_path = resolve_zip_path(args.output, args.outdir)
    if zip_path in {os.path.abspath(p) for p in [args.PDBFile] + args.EnergyInput}:
        log.error("The archive %s would overwrite an input file", zip_path)
        return 1
    root = os.path.splitext(os.path.basename(zip_path))[0]
    try:
        molecules, site_of = build_molecules(args.PDBFile)
        pdb_lines = first_model_lines(args.PDBFile)
        for mol in molecules:
            log.info("%s, %d positions", mol.title, len(mol.wt))
        try:
            os.makedirs(os.path.dirname(zip_path), exist_ok=True)
        except OSError as exc:
            raise OSError(f"cannot create the folder for the archive {zip_path}: {exc}") from exc

        # Everything is created in a temporary folder that disappears at the end;
        # only the finished archive is written to the requested location.
        with tempfile.TemporaryDirectory(prefix="evoef_analysis_") as stage:
            written: List[str] = []

            def out(name: str) -> str:
                path = os.path.join(stage, name)
                if path not in written:
                    written.append(path)
                return path

            datasets = OrderedDict()
            for path, tag in zip(args.EnergyInput, tags):
                wild_type, energies = read_energy_file(path)
                mapped = map_labels(energies, wild_type, molecules, site_of)
                if not mapped:
                    log.error("%s: no mutation could be matched to the structure", path)
                    return 1
                matrices = build_matrices(mapped, molecules)
                summary = [residue_metrics(m, args.clip) for m in matrices]
                metrics, counts = [s[0] for s in summary], [s[1] for s in summary]
                datasets[tag] = (matrices, metrics)

                write_ddg_text(out(f"ddG_{tag}.txt"), tag, wild_type, mapped, molecules)
                write_matrix_csv(out(f"ddG_matrix_{tag}.csv"), matrices, molecules)
                write_summary_csv(out(f"residue_summary_{tag}.csv"), metrics, counts, molecules)
                bpdb = f"ddG_{tag}_bfactor.pdb"
                write_bfactor_pdb(out(bpdb), pdb_lines, molecules, metrics, args.metric)
                write_pml(out(f"view_{tag}.pml"), bpdb, tag, args.metric, args.clip, args.hotspot, args.unit)
                if not args.no_png:
                    draw_heatmap(out(f"ddG_heatmap_{tag}.png"), tag, molecules, matrices,
                                 args.clip, args.per_row, args.unit)
                screened = sum(int(c.sum()) for c in counts)
                log.info("%s: %d mutations mapped (%d of %d possible)", tag, len(mapped),
                         screened, 19 * sum(len(m.wt) for m in molecules))

            js_source = None
            if args.embed_3dmol:
                with open(args.embed_3dmol) as handle:
                    js_source = handle.read()
            write_html(out("interactive_viewer.html"), pdb_lines, molecules, datasets,
                       args.clip, js_source, args.unit)

            if os.path.exists(zip_path):
                log.warning("Overwriting existing %s", zip_path)
            size = make_zip(zip_path, root, stage, written)
        log.info("Wrote %s: %d files, %.1f MB. Unzip it (it unpacks into a folder named "
                 "'%s') and open interactive_viewer.html", zip_path, len(written),
                 size / 1e6, root)
    except (ValueError, OSError) as exc:
        log.error("%s", exc)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
