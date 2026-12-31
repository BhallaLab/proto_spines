# Copyright (C) Vinu Varghese and Upinder S. Bhalla at NCBS-TIFR, with AI code assist.
# SPDX-License-Identifier: GPL-3.0-or-later
# This program is made freely available under the terms of the GNU GPL 3.0 or
# later, see the LICENSE file for the full notice.
"""Add the schematic panels of the first-submission figures to the new ones.

The schematics (Fig 1 A, B; Fig 2 C; Fig 4 A) were drawn in Inkscape on top
of the old figures, old_model/Figures/Figure_N.svg. This script renders each
old SVG with Inkscape, cuts out the schematic, removes its old panel letter,
and draws it into the empty panel of the new figure, FigN/FigN.png, placed by
its panel letter. The result is FigN/FigN_merge.png; FigN.png is unchanged.

Each piece is drawn with a 'darken' blend, so its white background never
covers the new figure.

Coordinates of the old figures are pixels of the SVG rendered at 300 dpi;
those of the new figures are pixels of FigN.png (200 dpi), so a scale of 2/3
keeps the schematic at its original size.

Fig 4 is laid out afresh, as in the old figure, since its A schematic is
wider than the new figure's A panel: the whole old A across the top, the new
B plot in its lower right (where the old B was), then the new C-F.

Usage:  python3 merge_schematics.py [Fig1 Fig2 Fig4]     (needs inkscape)
"""
import argparse
import os
import subprocess
import tempfile

import matplotlib
from PIL import Image, ImageChops, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, "..", "old_model", "Figures")
DPI = 300

# For each figure: the old SVG, the scale, and the pieces. A piece is
#   box:   (x0, y0, x1, y1) to cut from the old render
#   erase: boxes (old coordinates) to blank first, i.e. the old panel letters
#   old, new: a point in the old render and where it goes in the new figure
#             (the top-left corner of the panel letter in both)
FIGS = {
    # A, B: the dome-and-saddle geometry. The dendrite drawing beneath them
    # goes with A. The empty space above C is shorter than in the old
    # figure, so the schematics are drawn at 0.57/0.67 = 85% of their size.
    "Fig1": dict(svg="Figure_1.svg", scale=0.57, pieces=[
        dict(box=(300, 75, 2000, 960), erase=[(450, 70, 570, 180)],
             old=(467, 88), new=(110, 8)),
        dict(box=(2600, 86, 4100, 1080), erase=[(2380, 90, 2470, 185)],
             old=(2392, 100), new=(1426, 8)),
        dict(box=(300, 1080, 3700, 1890), erase=[],
             old=(467, 88), new=(110, 8)),
    ]),
    # C: wave-pinning and membrane-molecule cartoons
    "Fig2": dict(svg="Figure_2.svg", scale=2 / 3, pieces=[
        dict(box=(160, 1600, 1680, 2940), erase=[(310, 1600, 395, 1695)],
             old=(322, 1609), new=(216, 1245)),
    ]),
}


def render(svg, out, dpi=DPI):
    subprocess.run(["inkscape", svg, "--export-type=png",
                    f"--export-dpi={dpi}", "--export-background=white",
                    "--export-background-opacity=1",
                    f"--export-filename={out}"],
                   check=True, capture_output=True)
    return Image.open(out).convert("RGB")


def merge(name, spec, tmp):
    old = render(os.path.join(OLD, spec["svg"]), os.path.join(tmp, name + ".png"))
    new = Image.open(os.path.join(HERE, name, name + ".png")).convert("RGB")
    s = spec["scale"]
    for p in spec["pieces"]:
        im = old.copy()
        for e in p["erase"]:
            im.paste((255, 255, 255), e)
        x0, y0, x1, y1 = p["box"]
        piece = im.crop(p["box"])
        piece = piece.resize((round((x1 - x0) * s), round((y1 - y0) * s)),
                             Image.LANCZOS)
        px = round(p["new"][0] + (x0 - p["old"][0]) * s)
        py = round(p["new"][1] + (y0 - p["old"][1]) * s)
        assert px >= 0 and py >= 0 and px + piece.width <= new.width \
            and py + piece.height <= new.height, (name, p["box"], px, py)
        region = new.crop((px, py, px + piece.width, py + piece.height))
        new.paste(ImageChops.darker(region, piece), (px, py))
    out = os.path.join(HERE, name, name + "_merge.png")
    new.save(out)
    print(out)


# Fig 4. Old coordinates are pixels of Figure_4.svg rendered at 150 dpi and
# scaled to the new figure's width (1500 px); new ones are pixels of Fig4.png.
FIG4 = dict(
    svg="Figure_4.svg", dpi=150,
    a_box=(0, 0, 1500, 1160),           # the old A schematic ...
    a_blank=[(760, 680, 1500, 1160),    # ... without the old B plot
             (40, 25, 80, 65),          # ... and the old letter A
             (168, 86, 188, 98),        # ... and two stray marks
             (828, 108, 836, 126)],
    b_box=(700, 30, 1500, 890),         # new B plot ...
    b_letter=(750, 30, 800, 90),        # ... with its letter redrawn full size
    b_ink_right=1425,                   # right edge of the B plot's ink
    b_scale=0.85,                       # B is taller than the old B slot
    b_at=(None, 610),                   # top of B, below the actin sketch
    rest_from=900,                      # new C-F: rows from here down
    letter="A", letter_at=(42, 39),     # where Fig4.png has its letters
    letter_pt=28, letter_dpi=150,       # as plot_fig4.py draws them
)


def merge_fig4(tmp):
    f = FIG4
    old = render(os.path.join(OLD, f["svg"]), os.path.join(tmp, "Fig4.png"),
                 dpi=f["dpi"])
    new = Image.open(os.path.join(HERE, "Fig4", "Fig4.png")).convert("RGB")
    w = new.width
    old = old.resize((w, round(old.height * w / old.width)), Image.LANCZOS)
    top = old.crop(f["a_box"])
    for e in f["a_blank"]:
        top.paste((255, 255, 255), e)
    s = f["b_scale"]
    b = new.crop(f["b_box"])
    lx, ly = f["b_letter"][0] - f["b_box"][0], f["b_letter"][1] - f["b_box"][1]
    b.paste((255, 255, 255), (lx, ly, lx + f["b_letter"][2] - f["b_letter"][0],
                              ly + f["b_letter"][3] - f["b_letter"][1]))
    b = b.resize((round(b.width * s), round(b.height * s)), Image.LANCZOS)
    # right-align the B plot's ink with the right margin of C-F
    bx = round(f["b_ink_right"] - (f["b_ink_right"] - f["b_box"][0]) * s)
    by = f["b_at"][1]
    rest = new.crop((0, f["rest_from"], w, new.height))
    h_top = max(top.height, by + b.height)
    out = Image.new("RGB", (w, h_top + rest.height), "white")
    out.paste(top, (0, 0))
    region = out.crop((bx, by, bx + b.width, by + b.height))
    out.paste(ImageChops.darker(region, b), (bx, by))
    out.paste(rest, (0, h_top))
    font = ImageFont.truetype(os.path.join(
        matplotlib.get_data_path(), "fonts", "ttf", "DejaVuSans-Bold.ttf"),
        round(f["letter_pt"] * f["letter_dpi"] / 72))
    draw = ImageDraw.Draw(out)
    # B goes where the scaled plot put it: Fig4.png's B is at (755, 39)
    b_at = (bx + round((755 - f["b_box"][0]) * s), by + round((39 - f["b_box"][1]) * s))
    for letter, (x, y) in ((f["letter"], f["letter_at"]), ("B", b_at)):
        x0, y0, _, _ = font.getbbox(letter)
        draw.text((x - x0, y - y0), letter, font=font, fill="black")
    path = os.path.join(HERE, "Fig4", "Fig4_merge.png")
    out.save(path)
    print(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("figs", nargs="*", default=list(FIGS) + ["Fig4"])
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        for name in args.figs:
            if name == "Fig4":
                merge_fig4(tmp)
            else:
                merge(name, FIGS[name], tmp)


if __name__ == "__main__":
    main()
