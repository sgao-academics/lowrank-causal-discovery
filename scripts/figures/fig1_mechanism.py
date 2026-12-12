# -*- coding: utf-8 -*-
"""Figure 1 -- mechanism schematic for the Indian oral-cancer manuscript.

1:1 layout replica of the reference mechanism diagram (mRNA-LNP vaccine):
a central cell carrying the mechanism, eight numbered steps arranged around it
in a counter-clockwise cycle, and a four-card "what this paper shows" bar at
the bottom.

Colour comes only from 00_核心规范/palette.py -- no hex value is invented here.

Outputs fig1_mechanism.pptx (editable) and, through PowerPoint, .pdf / .png.
"""
import os
import math
import sys

sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\高帅东\WorkBuddy\Claw_New2')
# J Genet: genotype symbols italic, protein/complex/pathway names roman.
# NF-kappaB, AP-1 and JAK/STAT are deliberately absent from that set.
from _fig_gene_italic import split_runs

from pptx import Presentation
from pptx.util import Emu, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.oxml.ns import qn
from lxml import etree

# --------------------------------------------------------------------------
# palette -- mirrors 00_核心规范/palette.py
# --------------------------------------------------------------------------
PAL = {
    'mist':   '4D6EAF',
    'peri':   '7A9AC3',
    'lilac':  'B0B9CB',
    'orchid': 'D0A0B6',
    'moss':   '8FB578',
    'violet': '9A5A9F',
    'indigo': '3F3A5B',
}
RAMP = ['E9EEF5', 'C6D3E5', 'A9BFD9', '7A9AC3', '5A6A94', '3F3A5B']
INK, TICK, GREY = '3F3A5B', '5B6478', '8A93A6'
GRID, TRACK, FRAME = 'EDF1F7', 'EFF3F8', 'C9D2E0'
BOXFC, BOXEC = 'FBFCFE', 'DDE4EF'
SHADOW = 'AEB8CC'
WHITE = 'FFFFFF'
KAPPA = '\u03ba'

NS_A = 'http://schemas.openxmlformats.org/drawingml/2006/main'

# authored at the journal column width (174 mm) but the manuscript sets figures
# at width=\textwidth = 159.2 mm, so everything is scaled to land 1:1 and the
# 7.5 pt floor survives inclusion.
S = 159.2 / 174.0
CANVAS_W, CANVAS_H = 174.0, 178.0
FONT = 'Arial'


def mm(v):
    return int(round(v * S * 36000))


# --------------------------------------------------------------------------
# low-level helpers
# --------------------------------------------------------------------------
def solid(shape, hexcol):
    shape.fill.solid()
    shape.fill.fore_color.rgb = RGBColor.from_string(hexcol)


def nofill(shape):
    shape.fill.background()


def outline(shape, hexcol, w_pt):
    shape.line.color.rgb = RGBColor.from_string(hexcol)
    shape.line.width = Pt(w_pt)


def noline(shape):
    shape.line.fill.background()


def _kill_fill(spPr):
    for t in ('a:noFill', 'a:solidFill', 'a:gradFill', 'a:blipFill',
              'a:pattFill', 'a:grpFill'):
        e = spPr.find(qn(t))
        if e is not None:
            spPr.remove(e)


def _before_ln(spPr, el):
    """insert *el* immediately before <a:ln> so the schema order holds."""
    ln = spPr.find(qn('a:ln'))
    if ln is not None:
        ln.addprevious(el)
    else:
        spPr.append(el)


def gradient(shape, stops, kind='radial', angle=90.0, focus=None):
    spPr = shape._element.spPr
    _kill_fill(spPr)
    gs = ''.join('<a:gs pos="%d"><a:srgbClr val="%s"/></a:gs>'
                 % (int(p * 100000), c) for p, c in stops)
    if kind == 'radial':
        f = focus or (50000, 50000, 50000, 50000)
        tail = ('<a:path path="circle"><a:fillToRect l="%d" t="%d" r="%d" b="%d"/>'
                '</a:path>' % f)
    else:
        tail = '<a:lin ang="%d" scaled="0"/>' % int(angle * 60000)
    _before_ln(spPr, etree.fromstring(
        '<a:gradFill xmlns:a="%s" rotWithShape="1"><a:gsLst>%s</a:gsLst>%s'
        '</a:gradFill>' % (NS_A, gs, tail)))


def shadow(shape, blur=8, dist=2.0, direction=5400000, alpha=24000, col=SHADOW):
    spPr = shape._element.spPr
    for e in spPr.findall(qn('a:effectLst')):
        spPr.remove(e)
    el = etree.fromstring(
        '<a:effectLst xmlns:a="%s"><a:outerShdw blurRad="%d" dist="%d" '
        'dir="%d" rotWithShape="0"><a:srgbClr val="%s"><a:alpha val="%d"/>'
        '</a:srgbClr></a:outerShdw></a:effectLst>'
        % (NS_A, int(blur * 12700), int(dist * 12700), direction, col, alpha))
    ln = spPr.find(qn('a:ln'))
    if ln is not None:
        ln.addnext(el)
    else:
        spPr.append(el)


def line_props(conn, hexcol, w_pt, tail=False, dash=None):
    conn.line.color.rgb = RGBColor.from_string(hexcol)
    conn.line.width = Pt(w_pt)
    ln = conn.line._get_or_add_ln()
    if dash:
        ln.append(etree.fromstring('<a:prstDash xmlns:a="%s" val="%s"/>'
                                   % (NS_A, dash)))
    if tail:
        ln.append(etree.fromstring('<a:tailEnd xmlns:a="%s" type="triangle" '
                                   'w="med" len="med"/>' % NS_A))


def textbox(slide, x, y, w, h, paras, align=PP_ALIGN.LEFT,
            anchor=MSO_ANCHOR.TOP, spacing=1.0):
    """paras: one list of (text, pt, bold, hexcolour[, italic]) tuples per line.

    The optional fifth element is what lets one line mix roman prose with an
    italic gene symbol (see gene_runs below).
    """
    tb = slide.shapes.add_textbox(mm(x), mm(y), mm(w), mm(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    bodyPr = tf._txBody.bodyPr
    for tag in ('a:normAutofit', 'a:spAutoFit'):
        e = bodyPr.find(qn(tag))
        if e is not None:
            bodyPr.remove(e)
    for i, para in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = spacing
        p.space_after = Pt(0)
        p.space_before = Pt(0)
        for item in para:
            txt, size, bold, col = item[0], item[1], item[2], item[3]
            ital = bool(item[4]) if len(item) > 4 else False
            r = p.add_run()
            r.text = txt
            r.font.size = Pt(size)
            r.font.bold = bold
            r.font.italic = ital
            r.font.color.rgb = RGBColor.from_string(col)
            r.font.name = FONT
    return tb


def gene_runs(text, size, bold, col):
    """Split one line into runs so gene symbols come out italic and the rest
    roman -- the same rule the LaTeX text obeys (see _fig_gene_italic.py)."""
    return [(chunk, size, bold, col, is_gene)
            for chunk, is_gene in split_runs(text)]


def blob(slide, cx, cy, rx, ry, amps, n=240):
    pts = []
    for i in range(n):
        th = 2.0 * math.pi * i / n
        r = 1.0
        for (k, a, ph) in amps:
            r += a * math.sin(k * th + ph)
        pts.append((mm(cx + rx * r * math.cos(th)),
                    mm(cy + ry * r * math.sin(th))))
    b = slide.shapes.build_freeform(pts[0][0], pts[0][1], scale=1.0)
    b.add_line_segments(pts[1:], close=True)
    return b.convert_to_shape()


def shape(slide, kind, cx, cy, w, h, fill=None, line_col=None, line_w=1.0,
          rot=None, shad=False, adj=None):
    """centred autoshape."""
    s = slide.shapes.add_shape(kind, mm(cx - w / 2.0), mm(cy - h / 2.0),
                               mm(w), mm(h))
    if rot:
        s.rotation = rot
    if adj is not None:
        try:
            s.adjustments[0] = adj
        except Exception:
            pass
    if fill is None:
        nofill(s)
    elif isinstance(fill, (list, tuple)):
        gradient(s, fill)
    else:
        solid(s, fill)
    if line_col:
        outline(s, line_col, line_w)
    else:
        noline(s)
    if shad:
        shadow(s)
    return s


def oval(slide, cx, cy, w, h, **kw):
    return shape(slide, MSO_SHAPE.OVAL, cx, cy, w, h, **kw)


def capsule(slide, cx, cy, w, h, **kw):
    return shape(slide, MSO_SHAPE.ROUNDED_RECTANGLE, cx, cy, w, h, adj=0.5, **kw)


def arc(slide, cx, cy, w, h, col, w_pt, rot=0.0):
    s = slide.shapes.add_shape(MSO_SHAPE.ARC, mm(cx - w / 2.0), mm(cy - h / 2.0),
                               mm(w), mm(h))
    s.rotation = rot
    nofill(s)
    outline(s, col, w_pt)
    return s


# --------------------------------------------------------------------------
# content
# --------------------------------------------------------------------------
STEPS = [
    (1, 'Exposure',
     'Areca nut and smokeless tobacco are held against the gingivobuccal mucosa.'),
    (2, 'Chronic injury',
     'Sustained irritation of the buccal and gingival epithelium, for years.'),
    (3, 'Inflammation',
     'A persistent inflammatory infiltrate in the subepithelial stroma.'),
    (4, 'Regulatory core',
     'NF-%sB, AP-1 and JAK/STAT transcription factors dominate the causal '
     'network.' % KAPPA),
    (5, 'Nuclear action',
     'NFKB1 mRNA is unchanged: the core is activated after translation.'),
    (6, 'Chemokine output',
     'CXCL8, CXCL10, CCL5, IL6 and IL1B are released into the stroma.'),
    (7, 'Effector programme',
     'MMP9, PTGS2, CCND1, VEGFA and BCL2 sustain growth and invasion.'),
    (8, 'Progression',
     'Leukoplakia advances to invasive gingivobuccal carcinoma.'),
]

CARDS = [
    ('Network-nominated',
     'A dependency network blind to oral cancer.'),
    ('Cohort replication',
     'Up in two Indian cohorts: 61 tumours, 20 controls.'),
    ('Not an artefact',
     'Survives immune and stromal adjustment.'),
    ('Core, not edges',
     'Genes replicate in TCGA-HNSC; edges do not.'),
]

STEP_L = (2.0, 45.0)      # left column x0, x1
STEP_R = (129.0, 172.0)   # right column
CX, CY = 87.0, 71.0       # cell centre
RX, RY = 42.0, 50.0


def build():
    prs = Presentation()
    prs.slide_width = Emu(mm(CANVAS_W))
    prs.slide_height = Emu(mm(CANVAS_H))
    slide = prs.slides.add_slide(prs.slide_layouts[6])

    bg = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0,
                                Emu(mm(CANVAS_W)), Emu(mm(CANVAS_H)))
    gradient(bg, [(0.0, WHITE), (0.5, BOXFC), (1.0, RAMP[0])], kind='radial',
             focus=(46000, 34000, 54000, 66000))
    noline(bg)

    # ------------------------------------------------------------- the cell
    amp = [(3, 0.030, 0.7), (5, 0.016, 2.1), (2, 0.013, 4.0)]
    cell = blob(slide, CX, CY, RX, RY, amp)
    gradient(cell, [(0.0, WHITE), (0.46, BOXFC), (1.0, RAMP[0])], kind='radial',
             focus=(42000, 28000, 56000, 68000))
    outline(cell, PAL['mist'], 2.5)
    shadow(cell, blur=16, dist=3.0, alpha=26000)

    inner = blob(slide, CX, CY, RX - 2.2, RY - 2.5, amp)
    nofill(inner)
    outline(inner, PAL['peri'], 0.8)

    # ------------------------------------------------------- centre heading
    textbox(slide, CX - 34.0, 37.0, 68.0, 24.0,
            [[('An inflammatory regulatory', 11.0, True, INK)],
             [('core activated in oral', 11.0, True, INK)],
             [('squamous cell carcinoma', 11.0, True, INK)]],
            align=PP_ALIGN.CENTER, spacing=0.95)

    # --------------------------------------------------------- cytoplasm
    # mitochondria (capsules with a pale inner lumen)
    for (dx, dy, w, h, rot) in [(-26.5, -12.0, 17.0, 7.2, -26),
                                (25.0, -16.5, 15.5, 6.6, 20),
                                (-25.5, 15.5, 15.0, 6.4, 12),
                                (25.0, 13.5, 16.0, 6.8, -16)]:
        capsule(slide, CX + dx, CY + dy, w, h, fill=PAL['orchid'],
                line_col=PAL['indigo'], line_w=0.6, rot=rot)
        capsule(slide, CX + dx + 0.8, CY + dy, w * 0.52, h * 0.36,
                fill=RAMP[0], line_col=None, rot=rot)

    # endoplasmic reticulum and Golgi ribbons
    for (dx, dy, w, h, rot) in [(-33.0, 2.0, 12.5, 9.0, -35),
                                (33.0, 1.0, 12.5, 9.0, -145),
                                (17.5, 6.0, 11.0, 7.0, -30),
                                (17.5, 10.5, 9.0, 6.0, -30)]:
        arc(slide, CX + dx, CY + dy, w, h, PAL['moss'], 1.5, rot)

    # ribosomes
    for (fx, fy) in [(0.52, 0.30), (0.60, 0.24), (0.38, 0.26), (0.30, 0.40),
                     (0.68, 0.40), (0.73, 0.56), (0.27, 0.58), (0.34, 0.72),
                     (0.66, 0.72), (0.47, 0.20), (0.44, 0.80), (0.57, 0.82),
                     (0.22, 0.50), (0.78, 0.50), (0.45, 0.28), (0.55, 0.88)]:
        oval(slide, CX + (fx - 0.5) * 2 * (RX - 6.0),
             CY + (fy - 0.5) * 2 * (RY - 6.0), 1.9, 1.9, fill=RAMP[2])

    # ------------------------------------------------------------ nucleus
    NX, NY = CX - 2.0, CY + 21.0
    oval(slide, NX, NY, 38.0, 26.0, fill=PAL['lilac'],
         line_col=PAL['indigo'], line_w=1.1, shad=True)
    for (dx, dy, w, h, rot) in [(-9.5, -4.0, 15.0, 9.0, -20),
                                (-6.0, 4.0, 12.0, 7.0, 25),
                                (1.5, -6.5, 11.0, 7.0, -10)]:
        arc(slide, NX + dx, NY + dy, w, h, PAL['peri'], 0.9, rot)
    oval(slide, NX - 8.0, NY + 1.5, 9.6, 8.6, fill=PAL['violet'])
    for i, c in enumerate([PAL['mist'], PAL['moss'], PAL['violet']]):
        oval(slide, NX + 5.0 + i * 6.4, NY + 1.0, 4.6, 4.6, fill=c,
             line_col=WHITE, line_w=0.75)

    textbox(slide, CX - 34.0, NY + 14.5, 68.0, 4.6,
            [[('NF-%sB' % KAPPA, 7.5, True, PAL['mist']),
              ('   \u00b7   ', 7.5, False, GREY),
              ('AP-1', 7.5, True, PAL['moss']),
              ('   \u00b7   ', 7.5, False, GREY),
              ('JAK/STAT', 7.5, True, PAL['violet'])]],
            align=PP_ALIGN.CENTER)

    # secretory vesicles crowding the inner membrane, and the cytokine cargo
    # they carry on the way out
    for (vx, vy) in [(-31.0, -24.0), (28.0, -26.0), (-33.0, 32.0),
                     (31.0, 30.0), (24.0, 38.0)]:
        oval(slide, CX + vx, CY + vy, 4.6, 4.6, fill=RAMP[1],
             line_col=WHITE, line_w=0.6, shad=True)
    for (vx, vy) in [(-31.0, -6.0), (31.0, -6.0), (-30.0, 34.0),
                     (27.0, 34.0)]:
        oval(slide, CX + vx, CY + vy, 2.8, 2.8, fill=PAL['orchid'],
             line_col=WHITE, line_w=0.5)

    # ------------------------------------------------------------- the ring
    blocks = {
        1: (STEP_L[0], 12.0, STEP_L[1] - STEP_L[0], 19.0),
        2: (STEP_L[0], 48.0, STEP_L[1] - STEP_L[0], 19.0),
        3: (STEP_L[0], 84.0, STEP_L[1] - STEP_L[0], 19.0),
        4: (54.0, 126.0, 66.0, 19.0),
        5: (STEP_R[0], 84.0, STEP_R[1] - STEP_R[0], 19.0),
        6: (STEP_R[0], 48.0, STEP_R[1] - STEP_R[0], 19.0),
        7: (STEP_R[0], 12.0, STEP_R[1] - STEP_R[0], 19.0),
        8: (54.0, 2.0, 66.0, 19.0),
    }
    for (n, title, desc) in STEPS:
        x, y, w, h = blocks[n]
        textbox(slide, x, y, w, h,
                [[('%d. %s' % (n, title), 8.5, True, PAL['mist'])],
                 gene_runs(desc, 7.5, False, TICK)], spacing=0.98)

    ends = {
        (1, 2): (23.5, 31.5, 23.5, 47.5),
        (2, 3): (23.5, 67.5, 23.5, 83.5),
        (3, 4): (34.0, 103.0, 55.0, 127.0),
        (4, 5): (117.5, 126.5, 140.0, 103.0),
        (5, 6): (150.5, 83.5, 150.5, 67.5),
        (6, 7): (150.5, 47.5, 150.5, 31.5),
        (7, 8): (129.0, 15.0, 120.5, 13.0),
        (8, 1): (54.0, 13.0, 45.5, 17.0),
    }
    for k in [(i, i + 1) for i in range(1, 8)] + [(8, 1)]:
        x1, y1, x2, y2 = ends[k]
        c = slide.shapes.add_connector(MSO_CONNECTOR.CURVE, mm(x1), mm(y1),
                                       mm(x2), mm(y2))
        line_props(c, GREY, 1.6, tail=True)

    # ---------------------------------------------------------- bottom bar
    BAR_X0, BAR_X1, BAR_Y0, BAR_Y1 = 6.0, 168.0, 147.0, 175.0
    shape(slide, MSO_SHAPE.ROUNDED_RECTANGLE, (BAR_X0 + BAR_X1) / 2.0,
          (BAR_Y0 + BAR_Y1) / 2.0, BAR_X1 - BAR_X0, BAR_Y1 - BAR_Y0,
          fill=BOXFC, line_col=BOXEC, line_w=0.75, adj=0.09, shad=True)
    cw = (BAR_X1 - BAR_X0) / 4.0
    for i in range(1, 4):
        x = BAR_X0 + i * cw
        c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT,
                                       mm(x), mm(BAR_Y0 + 5.0),
                                       mm(x), mm(BAR_Y1 - 5.0))
        line_props(c, FRAME, 0.6, dash='sysDash')

    icon_cols = [PAL['mist'], PAL['peri'], PAL['violet'], PAL['moss']]
    for i, (title, desc) in enumerate(CARDS):
        x0 = BAR_X0 + i * cw
        icx, icy = x0 + 7.4, 153.6
        oval(slide, icx, icy, 9.6, 9.6, fill=icon_cols[i], shad=True)
        if i == 0:                                     # network glyph
            for (ax, ay) in [(-2.1, -1.7), (2.1, -1.7), (-2.1, 1.9), (2.1, 1.9)]:
                oval(slide, icx + ax, icy + ay, 1.4, 1.4, fill=WHITE)
            for (ax1, ay1, ax2, ay2) in [(-2.1, -1.7, 2.1, -1.7),
                                         (-2.1, -1.7, -2.1, 1.9),
                                         (2.1, -1.7, 2.1, 1.9),
                                         (-2.1, 1.9, 2.1, 1.9)]:
                l = slide.shapes.add_connector(
                    MSO_CONNECTOR.STRAIGHT, mm(icx + ax1), mm(icy + ay1),
                    mm(icx + ax2), mm(icy + ay2))
                line_props(l, WHITE, 0.6)
        elif i == 1:                                   # two cohorts
            oval(slide, icx - 1.6, icy - 1.5, 5.0, 5.0, fill=WHITE)
            oval(slide, icx + 1.6, icy + 1.5, 5.0, 5.0, fill=RAMP[1],
                 line_col=WHITE, line_w=0.6)
        elif i == 2:                                   # tick
            for (ax1, ay1, ax2, ay2) in [(-2.6, 0.2, -0.7, 2.2),
                                         (-0.7, 2.2, 2.8, -2.4)]:
                l = slide.shapes.add_connector(
                    MSO_CONNECTOR.STRAIGHT, mm(icx + ax1), mm(icy + ay1),
                    mm(icx + ax2), mm(icy + ay2))
                line_props(l, WHITE, 1.5)
        else:                                          # transfer
            shape(slide, MSO_SHAPE.RIGHT_ARROW, icx, icy, 6.4, 3.0,
                  fill=WHITE)
        textbox(slide, x0 + 13.6, 151.8, cw - 15.0, 21.0,
                [[(title, 8.5, True, INK)],
                 gene_runs(desc, 7.5, False, TICK)], spacing=0.98)

    return prs


if __name__ == '__main__':
    OUT = r'C:\Users\高帅东\Desktop\JGenet_OralCancer_Submission\figures_src'
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'fig1_mechanism.pptx')
    prs = build()
    prs.save(p)
    print('saved', p, os.path.getsize(p), 'bytes')
    print('slide mm: %.1f x %.1f' % (prs.slide_width / 36000.0,
                                     prs.slide_height / 36000.0))
