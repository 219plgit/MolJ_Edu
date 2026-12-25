"""Plates of pieces for a 3D printer.

The solids of :mod:`molecular_jigsaw.accessible` are one file per piece, which is what a slicer wants when a single
piece is reprinted.  A class needs the whole set at once, so this module arranges every piece of a model on
a bed and writes the arrangement as 3MF, the format that carries its own unit and that current slicers open
without being told anything.  It also writes the few numbers that decide whether printed pieces fit together.

No printer profile is shipped.  Profiles belong to a machine and to a filament, and one that has not been
run on that machine is worth less than the printer's own default; what is shipped instead is the geometry,
already in millimetres, and the settings that the geometry requires.
"""
import os
import xml.etree.ElementTree as ET
import zipfile

from .accessible import CLEARANCE, THICK, connectors, letter_of, solid

BED = (220.0, 220.0)   # a common bed; the 3MF carries no bed, so this only decides how many plates there are
GAP = 4.0              # between pieces, so that a brim or an elephant foot does not join two of them


def _box(tris):
    xs = [v[0] for t in tris for v in t]; ys = [v[1] for t in tris for v in t]
    return min(xs), min(ys), max(xs) - min(xs), max(ys) - min(ys)


def arrange(sizes, bed=BED, gap=GAP):
    """Lay pieces out in rows, in the order given.  sizes is [(name, width, height)]; the result is a list of
    plates, each [(name, x, y)], with every piece inside the bed and no two pieces closer than gap."""
    plates, cur, x, y, shelf = [], [], gap, gap, 0.0
    for name, w, h in sizes:
        if w + 2 * gap > bed[0] or h + 2 * gap > bed[1]:
            raise ValueError("%s is %.0f x %.0f mm and does not fit a %.0f x %.0f bed" % (name, w, h, bed[0], bed[1]))
        if x + w + gap > bed[0]:                       # the row is full
            x, y, shelf = gap, y + shelf + gap, 0.0
        if y + h + gap > bed[1]:                       # the bed is full
            plates.append(cur); cur, x, y, shelf = [], gap, gap, 0.0
        cur.append((name, x, y)); x += w + gap; shelf = max(shelf, h)
    if cur: plates.append(cur)
    return plates


def plates_of(model, bed=BED, gap=GAP):
    """The pieces of a model, their triangles, and the plate each one is placed on."""
    cons = connectors(model); tris = {n: solid(model, n, cons) for n in model.names}
    boxes = {n: _box(tris[n]) for n in model.names}
    order = sorted(model.names, key=lambda n: -boxes[n][3])          # tallest first packs the rows tighter
    laid = arrange([(n, boxes[n][2], boxes[n][3]) for n in order], bed, gap)
    return tris, boxes, laid


def write_3mf(model, path, pieces, tris, boxes):
    """One plate as 3MF: each piece its own object, translated to its place on the bed."""
    ns = "http://schemas.microsoft.com/3dmanufacturing/core/2015/02"
    root = ET.Element("model", {"unit": "millimeter", "xmlns": ns}); res = ET.SubElement(root, "resources")
    build = ET.SubElement(root, "build")
    for i, (name, px, py) in enumerate(pieces, start=1):
        obj = ET.SubElement(res, "object", {"id": str(i), "type": "model", "name": name})
        mesh = ET.SubElement(obj, "mesh"); vs = ET.SubElement(mesh, "vertices"); ts = ET.SubElement(mesh, "triangles")
        index, mn_x, mn_y = {}, boxes[name][0], boxes[name][1]
        for tri in tris[name]:
            ids = []
            for v in tri:
                key = (round(v[0], 4), round(v[1], 4), round(v[2], 4))
                if key not in index:
                    index[key] = str(len(index))
                    ET.SubElement(vs, "vertex", {"x": "%.4f" % (v[0] - mn_x), "y": "%.4f" % (v[1] - mn_y), "z": "%.4f" % v[2]})
                ids.append(index[key])
            if len(set(ids)) == 3: ET.SubElement(ts, "triangle", dict(zip(("v1", "v2", "v3"), ids)))
        ET.SubElement(build, "item", {"objectid": str(i),
                                      "transform": "1 0 0 0 1 0 0 0 1 %.4f %.4f 0" % (px, py)})
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml",
                   '<?xml version="1.0" encoding="UTF-8"?>\n<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                   '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                   '<Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>')
        z.writestr("_rels/.rels",
                   '<?xml version="1.0" encoding="UTF-8"?>\n<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   '<Relationship Id="rel0" Target="/3D/3dmodel.model" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>')
        z.writestr("3D/3dmodel.model", '<?xml version="1.0" encoding="UTF-8"?>\n' + ET.tostring(root, encoding="unicode"))
    return path


def write_notes(model, path, laid, bed, gap=GAP):
    """The settings the geometry requires, and what is on each plate."""
    n = sum(len(p) for p in laid)
    lines = ["# Printing the pieces of %s" % model.title,
             "",
             "%d pieces, %d plate%s of %.0f x %.0f mm." % (n, len(laid), "" if len(laid) == 1 else "s", bed[0], bed[1]),
             "",
             "Open a plate file in any slicer. 3MF carries the unit, so nothing has to be scaled: if a piece",
             "comes in at a few millimetres across, the file was read as inches and should be opened again.",
             "",
             "## What the geometry requires",
             "",
             "| Setting | Value | Why |",
             "| --- | --- | --- |",
             "| Layer height | 0.2 mm or less | the Braille dots stand %.1f mm above the face |" % 0.6,
             "| Orientation | flat on the bed, as placed | the tabs are in the plane of the piece |",
             "| Supports | none | nothing overhangs |",
             "| Infill | 15 per cent or more | the tabs are thin and are pushed sideways |",
             "| First layer | brim if the bed is cold | the pieces are wide and flat |",
             "",
             "Each piece is %.1f mm thick and every socket is %.2f mm wider than its tab on every side. A printer" % (THICK, CLEARANCE),
             "that prints holes small will make the fit tight: print one piece and its partner first and check that",
             "they join before printing the rest. Pieces are %.0f mm apart on the plate." % gap,
             ""]
    for i, p in enumerate(laid, start=1):
        lines.append("## Plate %d" % i)
        lines.append("")
        for name, _, _ in p: lines.append("- %s  (piece %s)" % (name, letter_of(model, name)))
        lines.append("")
    lines += ["## Slicing without opening a window",
              "",
              "Both commands are from the slicers' own manual pages; they have not been run by this package.",
              "",
              "    prusa-slicer --export-gcode --load PROFILE.ini --output plate_1.gcode plate_1.3mf",
              "    CuraEngine slice -j PRINTER.def.json -l plate_1.3mf -o plate_1.gcode",
              "",
              "PROFILE.ini is the profile exported from the slicer for the printer in use. No profile is shipped",
              "with the package: a profile belongs to a machine and a filament, and an untested one is worth less",
              "than the printer's own default.",
              ""]
    open(path, "w").write("\n".join(lines))
    return path


def write_plates(model, out, bed=None, gap=GAP):
    """Every plate of a model, as 3MF, with the printing notes beside them."""
    bed = bed or BED
    os.makedirs(out, exist_ok=True)
    tris, boxes, laid = plates_of(model, bed, gap)
    paths = [write_3mf(model, os.path.join(out, "plate_%d.3mf" % i), p, tris, boxes) for i, p in enumerate(laid, start=1)]
    write_notes(model, os.path.join(out, "PRINTING.md"), laid, bed, gap)
    return paths
