# PyMOL script written by Analyze_Results.py  (stability, per-residue mean ddG)
# Blue = stabilising / tighter binding, red = destabilising / weaker binding,
# grey = no data.  Every identical copy of an oligomer carries the same value.
load ddG_stability_bfactor.pdb, ddG
bg_color white
hide everything, ddG
show cartoon, ddG
set cartoon_fancy_helices, 1
spectrum b, blue_white_red, (ddG and b > -90), minimum=-5.0, maximum=5.0
color grey70, (ddG and b < -90)
select hotspots, byres (ddG and name CA and b > 1.5)
show sticks, hotspots
util.cnc hotspots
ramp_new ddG_scale, none, [-5.0, 0, 5.0], [blue, white, red]
orient ddG

# Legend. PyMOL cannot attach text to its colour bar, so the key is printed to the
# console and also shown as one label under the molecule. The label is anchored in 3D,
# so it can be clipped or hidden after rotating or zooming. Re-run the script to restore it.
python
from pymol import cmd
print("ddG colour key: blue = stabilizing (ddG < 0), red = destabilizing (ddG > 0), "
      "units kcal/mol, scale clipped at +/-5")
(x0, y0, z0), (x1, y1, z1) = cmd.get_extent("ddG")
r = max(x1 - x0, y1 - y0, z1 - z0) / 2.0
cmd.pseudoatom("ddG_legend", pos=list(cmd.get_view()[12:15]))
cmd.hide("everything", "ddG_legend")
cmd.set("label_color", "black", "ddG_legend")
cmd.set("label_size", 14, "ddG_legend")
cmd.set("label_position", [0.0, -1.08 * r, 0.0], "ddG_legend")
cmd.label("ddG_legend", repr("blue: stabilizing | red: destabilizing | ddG in kcal/mol"))
cmd.set("float_labels", 1)
python end
