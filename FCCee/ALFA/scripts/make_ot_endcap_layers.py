#!/usr/bin/env python3
"""Generate the disk layout of the ALFA Outer Tracker endcap (OuterTrackerEndcap_o1_v02.xml).

Endcap design of 20 November 2026 (L. Bistoni's slides of 30 October and the note "Definition of
endcaps positions, envelopes and integration constraints"), with the corrections of 26 November 2026
(new disk positions, horizontal cut between the Ds) and 27 November 2026 (full-length strings):

  * Each disk is two half-disks ("Ds", a top one and a bottom one) on a carbon fibre / Airex sandwich
    support, with strings on both faces. The back face carries the same layout as the front face.
  * The cut between the Ds is horizontal and runs between two lines of strings: along y = 0 when the
    flavour is even, and with a step at x = 0 (y = +half a 5 cm pitch for x < 0, y = -half a pitch for
    x > 0) when the flavour is odd, because a line of strings then sits on y = 0.
  * Strings are horizontal and stacked in y. The lines around the hole are 5 cm strings (two
    sensors); all other lines are 10 cm strings (four sensors, as in the barrel).
  * The flavour Ln is the number n of 5 cm lines cut by the hole. It sets the hole: the 5 cm band
    is n lines high, and R_inner is half of it, R_inner = n * NARROW_PITCH / 2.
  * A line that misses the hole (every 10 cm line) is one string over its full chord, centred on
    x = 0, as long as fits inside R_outer. Strings may be longer than a barrel string.
  * A line that crosses the hole (every 5 cm line) is two strings, one on each side, pushed against
    the hole. The step of the cut sits inside the hole, so no string crosses the cut.

The script writes two blocks into the compact file, between marker comments, and leaves everything
else in the file untouched:

  * GENERATED CONSTANTS: the disk positions and radii, as <constant> lines;
  * GENERATED LAYERS: one <support> per disk, then one <layer> per disk face (front and back),
    with one <stave> per string.

Usage:
    python3 make_ot_endcap_layers.py <path/to/OuterTrackerEndcap_o1_v02.xml> [--plot layout.png]
"""
import argparse
import math
import re
import sys

# ---------------------------------------------------------------------------------------------
# 1. Design table (corrected positions of 26/11/2026, "140 mrad at 80 % acceptance"), in mm.
#    z is the FRONT surface of the disk (the face towards the interaction point).
# ---------------------------------------------------------------------------------------------
DISKS = [
    # name,  z_front,  flavour (number of 5 cm lines cut by the hole)
    ("EC1", 1476.54, 7),
    ("EC2", 1662.68, 8),
    ("EC3", 1847.51, 9),
    ("EC4", 2031.38, 10),
]
R_OUTER = 1738.5
ENVELOPE_ANGLE = 0.140   # rad: the envelope line is parallel to the 140 mrad line...
ENVELOPE_SHIFT = 43.01   # ...and this much lower in r (note, section II)

# ---------------------------------------------------------------------------------------------
# 2. String and disk geometry, in mm. These mirror constants of OuterTrackerBarrel_o1_v00.xml and
#    OuterTrackerEndcap_o1_v02.xml. If you change one there, change it here too.
# ---------------------------------------------------------------------------------------------
WIDE_WIDTH = 100.9            # OTBar_Cooling_Plate_width: a 10 cm string
NARROW_WIDTH = 50.5           # OTEnd_narrow_plate_width: a 5 cm string
LINE_GAP = 0.1                # free space between the cold plates of two neighbouring lines
WIDE_PITCH = WIDE_WIDTH + LINE_GAP        # 101.0
NARROW_PITCH = NARROW_WIDTH + LINE_GAP    # 50.6, the pitch that reproduces the R_i1 of the note
D_GAP = 1.0                   # OTEnd_D_gap, only for the plot: it is read from the compact file when there.
                              # The layout is computed with the Ds together; the gap is applied in the
                              # compact file (stave r = y +- OTEnd_D_gap / 2, Ds moved by the builder).
MODULE_LENGTH = 128.0         # OTBar_mod_z
MODULE_STEP = 0.1             # OTBar_mod_z_spacing: gap between module rows along a string
FACE_THICKNESS = 2.1904       # OTEnd_face_thickness: one face of strings (flex to far side of the round pipes)
SUPPORT_THICKNESS = 48.5      # OTEnd_support_thickness: 7.5 + 30 + 7.5
DISK_THICKNESS = 2 * FACE_THICKNESS + SUPPORT_THICKNESS


def string_length(n):
    """Length of a string of n module rows: n rows and n - 1 gaps (same formula as the DD4hep builder)."""
    return n * MODULE_LENGTH + (n - 1) * MODULE_STEP


def max_rows(available):
    """Largest n with string_length(n) <= available."""
    return max(0, int(math.floor((available + MODULE_STEP) / (MODULE_LENGTH + MODULE_STEP) + 1e-9)))


def inner_radius(flavour):
    """R_i1 of the note: half the height of the band of 5 cm lines."""
    return flavour * NARROW_PITCH / 2.0

def cut_step(flavour):
    """Step of the cut between the Ds: the cut line is y = +step for x < 0 and y = -step for x > 0.

    Even flavour: y = 0 is the boundary between two 5 cm lines, so the cut is straight (step 0).
    Odd flavour: a 5 cm line is centred on y = 0. The cut runs along its upper boundary on the left
    and along its lower boundary on the right, at |y| = NARROW_PITCH / 2, and jumps inside the hole.
    """
    return 0.0 if flavour % 2 == 0 else NARROW_PITCH / 2.0


def cut_y(x, flavour):
    """y of the cut line at x (for x != 0)."""
    return cut_step(flavour) if x < 0 else -cut_step(flavour)

def d_sign(x_c, y, n, flavour):
    """+1 if the string is on the top D, -1 if on the bottom D (it must lie on one side of the cut on
    every side of x = 0 it reaches)."""
    x0, x1 = x_c - string_length(n) / 2.0, x_c + string_length(n) / 2.0
    cuts = ([cut_y(-1.0, flavour)] if x0 < 0 else []) + ([cut_y(+1.0, flavour)] if x1 > 0 else [])
    signs = {+1 if y > y_cut else -1 for y_cut in cuts}
    if len(signs) != 1:
        sys.exit(f"L{flavour}: the string at x = {x_c:.1f}, y = {y:.1f} is on both Ds")
    return signs.pop()


def lines(flavour):
    """All lines of one face: a list of (y_centre, width, kind), kind "narrow" or "wide".

    The n narrow lines are centred on y = 0 (a line on y = 0 if n is odd, a gap if n is even). The wide
    lines start at the edge of that band, |y| = R_inner, and go up to R_outer.
    """
    band = flavour * NARROW_PITCH / 2.0
    result = [((i - (flavour - 1) / 2.0) * NARROW_PITCH, NARROW_WIDTH, "narrow") for i in range(flavour)]
    k = 0
    while band + k * WIDE_PITCH + LINE_GAP / 2.0 < R_OUTER:
        y = band + (k + 0.5) * WIDE_PITCH
        result += [(+y, WIDE_WIDTH, "wide"), (-y, WIDE_WIDTH, "wide")]
        k += 1
    return result


def layout_face(flavour):
    """Strings of one face: a list of (x_centre, y_centre, n_rows, kind)."""
    r_in = inner_radius(flavour)
    strings = []
    for y, width, kind in lines(flavour):
        y_lo, y_hi = y - width / 2.0, y + width / 2.0
        y_far = max(abs(y_lo), abs(y_hi))                    # the edge farthest from the beam
        y_near = 0.0 if y_lo < 0.0 < y_hi else min(abs(y_lo), abs(y_hi))
        if y_far >= R_OUTER:
            continue
        x_out = math.sqrt(R_OUTER ** 2 - y_far ** 2)        # outer corners stay inside R_outer
        if y_near < r_in:
            # The line crosses the hole: one string on each side, pushed against the hole.
            x_start = math.sqrt(r_in ** 2 - y_near ** 2)
            n = max_rows(x_out - x_start)
            if n == 0:
                continue
            x_c = x_start + string_length(n) / 2.0
            strings += [(-x_c, y, n, kind), (+x_c, y, n, kind)]
        else:
            # The line misses the hole: one string over the full chord, centred on x = 0.
            n = max_rows(2.0 * x_out)
            if n == 0:
                continue
            strings.append((0.0, y, n, kind))
    for x_c, y, n, kind in strings:                          # no string may sit across the cut
        width = NARROW_WIDTH if kind == "narrow" else WIDE_WIDTH
        x0, x1 = x_c - string_length(n) / 2.0, x_c + string_length(n) / 2.0
        cuts = ([cut_y(-1.0, flavour)] if x0 < 0 else []) + ([cut_y(+1.0, flavour)] if x1 > 0 else [])
        if any(abs(y - y_cut) < width / 2.0 for y_cut in cuts):
            sys.exit(f"L{flavour}: the string at x = {x_c:.1f}, y = {y:.1f} sits across the cut between the Ds")
    return strings


def full_acceptance_radius(strings, flavour):
    """Radius beyond which the hole is fully covered (the note's "acceptance = 1" radius, R_i2).

    The hole's edge is a staircase of string ends. Its farthest corner is the inner end of a string
    of a 5 cm line, on the edge of that line farthest from y = 0.
    """
    corners = [math.hypot(abs(x_c) - string_length(n) / 2.0, abs(y_c) + NARROW_WIDTH / 2.0)
               for x_c, y_c, n, kind in strings if kind == "narrow"]
    return max(corners)


def support_block(name):
    return "\n".join([
        f'            <comment> {name} support: two half-disks of carbon fibre / Airex / carbon fibre </comment>',
        f'            <support name="OTEnd_{name}_support" z="OTEnd_{name}_z - OTEnd_zref_shift + OTEnd_face_thickness" '
        f'rmin="OTEnd_{name}_rmin" rmax="OTEnd_{name}_rmax" gap="OTEnd_D_gap" step="OTEnd_{name}_cut_step">',
        '                <slice thickness="OTEnd_support_CF_thickness"   material="CarbonFiber" vis="OTEndSupportCFVis"/>',
        '                <slice thickness="OTEnd_support_foam_thickness" material="AirexR82"    vis="OTEndSupportFoamVis"/>',
        '                <slice thickness="OTEnd_support_CF_thickness"   material="CarbonFiber" vis="OTEndSupportCFVis"/>',
        '            </support>',
    ])


def layer_block(layer_id, name, face, strings, flavour):
    if face == "front":
        z = f"OTEnd_{name}_z - OTEnd_zref_shift"
        modules = {"wide": "OTEndModuleFront", "narrow": "OTEndNarrowModuleFront"}
    else:
        z = f"OTEnd_{name}_z - OTEnd_zref_shift + OTEnd_face_thickness + OTEnd_support_thickness"
        modules = {"wide": "OTEndModuleBack", "narrow": "OTEndNarrowModuleBack"}
    n_rows = sum(s[2] for s in strings)
    n_narrow = sum(1 for s in strings if s[3] == "narrow")
    lines_out = [
        f'            <comment> {name} {face} face, flavour L{flavour}: {len(strings)} strings '
        f'({n_narrow} of 5 cm, {len(strings) - n_narrow} of 10 cm), {n_rows} module rows </comment>',
        f'            <layer id="{layer_id}" z="{z}" nphi="1" phi0="90*deg">',
    ]
    for x_c, y_c, n, kind in sorted(strings, key=lambda s: (-s[1], s[0])):   # top line first, left to right
        shift = "+" if d_sign(x_c, y_c, n, flavour) > 0 else "-"           # the string moves with its D
        lines_out.append(
            f'                <stave module="{modules[kind]}" nmodules="{n}" step="OTEnd_mod_step" dz="0*mm" '
            f'r="{y_c + 0.0:.3f}*mm {shift} OTEnd_D_gap / 2." offset="{-x_c + 0.0:.3f}*mm"/>'   # + 0.0 turns -0.0 into 0.0
        )
    lines_out.append("            </layer>")
    return "\n".join(lines_out)


def constants_block():
    out = []
    for name, z, flavour in DISKS:
        out.append(f'            <constant name="OTEnd_{name}_z"    value="{z}*mm"/>')
        out.append(f'            <constant name="OTEnd_{name}_rmin" value="{inner_radius(flavour):.2f}*mm"/>')
        out.append(f'            <constant name="OTEnd_{name}_rmax" value="{R_OUTER}*mm"/>')
        out.append(f'            <constant name="OTEnd_{name}_cut_step" value="{cut_step(flavour):.2f}*mm"/>')
    return "\n".join(out)


def replace_between(text, tag, new_block):
    pattern = re.compile(rf"(<!-- BEGIN {tag} -->)(.*?)(\n[ \t]*<!-- END {tag} -->)", re.S)
    if not pattern.search(text):
        sys.exit(f"Markers '<!-- BEGIN {tag} -->' / '<!-- END {tag} -->' not found in the file.")
    return pattern.sub(lambda m: m.group(1) + "\n" + new_block + m.group(3), text, count=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("xml", help="OuterTrackerEndcap_o1_v02.xml to update in place")
    parser.add_argument("--plot", help="also draw the layout of every disk into this PNG file")
    args = parser.parse_args()

    faces = []  # (layer_id, name, face, strings, flavour)
    for i, (name, z, flavour) in enumerate(DISKS):
        strings = layout_face(flavour)
        faces.append((2 * i, name, "front", strings, flavour))
        faces.append((2 * i + 1, name, "back", strings, flavour))   # same layout on both faces

    blocks = [support_block(name) for name, _, _ in DISKS] + [layer_block(*f) for f in faces]
    with open(args.xml) as fh:
        text = fh.read()
    text = replace_between(text, "GENERATED CONSTANTS", constants_block())
    text = replace_between(text, "GENERATED LAYERS", "\n\n".join(blocks))
    with open(args.xml, "w") as fh:
        fh.write(text)
    global D_GAP
    m = re.search(r'<constant name="OTEnd_D_gap" value="([\d.]+)\*mm"', text)
    if m:
        D_GAP = float(m.group(1))

    print(f"{'disk':>4} {'z_front':>8} {'flav':>4} {'R_i1':>6} {'acc=0':>6} {'R_i2':>6} {'acc=1':>6} {'acc80':>6} "
          f"{'env':>5} {'step':>5} {'strings':>7} {'5cm':>4} {'rows':>5} {'sensors':>7} {'longest':>7}")
    for name, z, flavour in DISKS:
        strings = [f for f in faces if f[1] == name][0][3]
        r1, r2 = inner_radius(flavour), full_acceptance_radius(strings, flavour)
        r80 = r1 + 0.8 * (r2 - r1)
        z_back = z + DISK_THICKNESS
        env = r1 - (z_back * math.tan(ENVELOPE_ANGLE) - ENVELOPE_SHIFT)   # clearance at the back surface
        rows = sum(s[2] for s in strings)
        narrow = [s for s in strings if s[3] == "narrow"]
        sensors = 4 * rows - 2 * sum(s[2] for s in narrow)                # 4 per 10 cm row, 2 per 5 cm row
        print(f"{name:>4} {z:>8.1f} {'L' + str(flavour):>4} {r1:>6.1f} {1000 * math.atan(r1 / z):>6.2f} "
              f"{r2:>6.1f} {1000 * math.atan(r2 / z):>6.2f} {1000 * math.atan(r80 / z):>6.2f} {env:>5.2f} {cut_step(flavour):>5.2f} "
              f"{len(strings):>7} {len(narrow):>4} {rows:>5} {sensors:>7} {max(s[2] for s in strings):>7} ")
    print("(per face; back = front. acc = angle at z_front in mrad; acc80 at R_i1 + 0.8 (R_i2 - R_i1);")
    print(" env = distance from R_i1 down to the envelope line at the back surface of the disk, in mm)")
    print(f"Wrote {len(DISKS)} supports and {len(faces)} layers into {args.xml}")
    

    if args.plot:
        plot(faces, args.plot)


def plot(faces, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, Rectangle

    fronts = [f for f in faces if f[2] == "front"]
    fig, axes = plt.subplots(1, len(fronts), figsize=(4.2 * len(fronts), 4.6))
    for ax, (layer_id, name, _, strings, flavour) in zip(axes, fronts):
        z = dict((d[0], d[1]) for d in DISKS)[name]
        for x_c, y_c, n, kind in strings:
            length = string_length(n)
            width = NARROW_WIDTH if kind == "narrow" else WIDE_WIDTH
            y_c += d_sign(x_c, y_c, n, flavour) * D_GAP / 2.0   # the string moves with its D
            ax.add_patch(Rectangle((x_c - length / 2, y_c - width / 2), length, width,
                                   fc="#f6d5d0" if kind == "narrow" else "#d5ece6",
                                   ec="#c0392b" if kind == "narrow" else "#0f6e56", lw=0.4))
        for sign in (+1, -1):                                # each D: its hole, outer edge and cut edge
            dy = sign * D_GAP / 2.0
            ax.add_patch(Circle((0, dy), inner_radius(flavour), fill=False, ls="--", lw=0.8, ec="0.2"))
            ax.add_patch(Circle((0, dy), R_OUTER, fill=False, ls="--", lw=0.8, ec="0.4"))
            s = cut_step(flavour)
            ax.plot([-R_OUTER, 0, 0, R_OUTER], [s + dy, s + dy, -s + dy, -s + dy], color="0.1", lw=0.8)
        ax.set_xlim(-R_OUTER * 1.04, R_OUTER * 1.04)
        ax.set_ylim(-R_OUTER * 1.04, R_OUTER * 1.04)
        ax.set_aspect("equal")
        ax.set_title(f"{name}, z = {z:.0f} mm, L{flavour}: {len(strings)} strings, "
                     f"{sum(s[2] for s in strings)} rows", fontsize=9)
        ax.tick_params(labelsize=7)
    fig.text(0.5, 0.01, "green: 10 cm strings    red: 5 cm strings    dashed: R_i1 and R_outer    "
             f"black: edges of the two Ds (gap {D_GAP} mm)", ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out, dpi=130)
    print(f"Drew the layout into {out}")


if __name__ == "__main__":
    main()