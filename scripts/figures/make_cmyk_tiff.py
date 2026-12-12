# -*- coding: utf-8 -*-
"""Re-export the six figure TIFFs at 300 dpi in CMYK, from the PDFs that ship.

Two reasons this is done from the PDFs rather than from the old TIFFs: figure 2 was
redrawn this round (NFKB1 320, not 321), so its TIFF is stale; and the journal asks
for CMYK while the existing TIFFs are sRGB.

Colour is split by UCR -- K = min(C, M, Y), the residual printed as CMY -- because
no press ICC profile is available here.  Two things are then done on top of it:

  * type, ticks and axes go to K alone.  The house ink colour is #3f3a5b, a dark
    indigo; split as colour it is a 79/92/0/64 build with a total area coverage of
    335%, over the 300% most presses accept, and a four-colour build at 8-9 pt
    fringes on any slight misregistration.  Pixels that are dark and nearly
    neutral are therefore rewritten as C=M=Y=0 with K taken from their luminance,
    so full-strength ink becomes 100% K and an anti-aliased edge keeps its
    coverage.  Coloured elements are left exactly as the UCR split made them.
  * nothing else changes: the same raster, the same 175 mm at 600 dpi.

The RGB TIFFs are kept alongside rather than overwritten, and the vector PDFs are
what a typesetter should prefer if it wants to split the colour itself.
"""
import io
import os
import sys

import fitz
import numpy as np
from PIL import Image

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

D = r"C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission"
SRC = os.path.join(D, "figures")
OUT = os.path.join(D, "figures_tiff_cmyk")
os.makedirs(OUT, exist_ok=True)

# 175 mm, not 170: that is the journal's full print width (page print area
# 175 x 250 mm, two 85 mm columns), so the file is 300 dpi *at final print size*
# rather than 291 dpi after the typesetter scales it up.  600 dpi rather than 300
# because these six are line drawings: the instructions allow 300 dpi only for
# "colour and greyscale illustrations" and ask 1200 dpi for "monochrome line
# drawings", and a colour line drawing sits between the two clauses.
WIDTH_MM = 175.0
DPI = 600
PX = int(round(WIDTH_MM / 25.4 * DPI))

for name in sorted(os.listdir(SRC)):
    if not name.lower().endswith(".pdf"):
        continue
    pdf = os.path.join(SRC, name)
    doc = fitz.open(pdf)
    page = doc[0]
    zoom = PX / page.rect.width
    pm = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), colorspace=fitz.csRGB, alpha=False)
    rgb = np.frombuffer(pm.samples, dtype=np.uint8).reshape(pm.height, pm.width, 3)
    doc.close()

    arr = rgb.astype(np.float32) / 255.0
    c = 1.0 - arr[:, :, 0]
    m = 1.0 - arr[:, :, 1]
    y = 1.0 - arr[:, :, 2]
    k = np.minimum(np.minimum(c, m), y)
    denom = np.clip(1.0 - k, 1e-6, None)
    out = np.stack([(c - k) / denom, (m - k) / denom, (y - k) / denom, k], axis=2)

    # ---- type to K only ---------------------------------------------------
    # INK is #3f3a5b (luminance 70).  A pixel counts as type if it is darker than
    # 150 and its channels sit within 45 of each other; that takes in the ink
    # colour (spread 33) and the secondary grey #5b6478 (spread 29) while leaving
    # the blues and lilacs (spread 50+) alone.
    lum = rgb.astype(np.float32).mean(axis=2)
    spread = rgb.astype(np.float32).max(axis=2) - rgb.astype(np.float32).min(axis=2)
    is_type = (spread < 45.0) & (lum < 150.0)
    frac = float(is_type.mean())
    cover = np.clip((255.0 - lum) / (255.0 - 70.0), 0.0, 1.0)
    out[is_type, 0] = 0.0
    out[is_type, 1] = 0.0
    out[is_type, 2] = 0.0
    out[is_type, 3] = cover[is_type]

    # ---- hold total area coverage at 300% ---------------------------------
    # Applied to the coloured fills; the type pixels are already 100K and stay put.
    s = out.sum(axis=2)
    over = s > 3.0
    cmy = out[:, :, :3].sum(axis=2)
    scale = np.ones_like(s)
    ok = over & (cmy > 1e-6)
    scale[ok] = np.clip((3.0 - out[:, :, 3][ok]) / cmy[ok], 0.0, 1.0)
    out[:, :, :3] *= scale[:, :, None]

    img = Image.fromarray((np.clip(out, 0, 1) * 255).astype(np.uint8), mode="CMYK")

    stem = os.path.splitext(name)[0]
    dst = os.path.join(OUT, stem + ".tif")
    img.save(dst, compression="tiff_lzw", dpi=(DPI, DPI))
    # TAC in percent: the four channels sum to 1.0 at a full-coverage black
    tac = np.round(np.clip(out, 0, 1).sum(axis=2) * 100).astype(np.int16)
    print("%-20s %4d x %4d px  cmyk  %8d B  Kmax %3d  TACmax %3d  type %.2f%%"
          % (stem + ".tif", img.width, img.height, os.path.getsize(dst),
             int(out[:, :, 3].max() * 255), int(tac.max()), 100.0 * frac))
