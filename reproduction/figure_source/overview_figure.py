"""Draw the OmitSource overview with source-labelled specimens and proportional bars."""
from math import isclose
from pathlib import Path
from xml.sax.saxutils import escape

import reportlab
from reportlab import rl_config
from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Drawing, Line, PolyLine, Polygon, Rect, String
from reportlab.graphics.shapes import Path as ShapePath
from reportlab.lib.colors import HexColor, black, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont


OUT = Path(__file__).resolve().parents[1] / "figures"
WIDTH, HEIGHT = 600, 360
UNIT = 190  # Width of a complete composition in every panel.
REGULAR, BOLD = "SchematicRegular", "SchematicBold"
TITLE = "Overview of OmitSource"
LABELS = ("Unknown", "A", "B", "C")
# Okabe–Ito hues at 78% of the original CIELAB chroma, preserving L* (D65).
FILLS = tuple(map(HexColor, ("#DEA23E", "#72B2DB", "#3F9B78", "#C080A3")))
INK = HexColor("#333333")
# Count ramps use the same chroma adjustment and matched lightness steps; white is zero.
COUNT_SHADES = {
    key: tuple(map(HexColor, shades)) for key, shades in {
        "A": ("#FFFFFF", "#CFE0F0", "#8BBCE0", "#5B90B3", "#3E647C"),
        "B": ("#FFFFFF", "#D4E1DB", "#9BBFAE", "#3E9A78", "#296A52"),
        "C": ("#FFFFFF", "#EADAE2", "#D2ABBF", "#B57899", "#7E526A"),
        "Sink": ("#FFFFFF", "#DFDDE4", "#B8B5C6", "#8E86A6", "#66578B"),
    }.items()
}
# The same two specimen columns travel with a source throughout the diagram.
PROFILES = {
    "A": ((4, 3), (1, 2), (2, 1), (0, 0), (1, 0)),
    "B": ((1, 1), (4, 3), (0, 1), (2, 3), (0, 1)),
    "C": ((0, 1), (1, 0), (3, 4), (1, 2), (4, 3)),
}
SINK = ((2,), (3,), (2,), (1,), (3,))


def render():
    rl_config.invariant = 1
    for alias, face, fallback in [(REGULAR, "Arial.ttf", "Vera.ttf"),
                                  (BOLD, "Arial Bold.ttf", "VeraBd.ttf")]:
        path = Path("/System/Library/Fonts/Supplemental") / face
        if not path.is_file():
            path = Path(reportlab.__file__).parent / "fonts" / fallback
        pdfmetrics.registerFont(TTFont(alias, str(path)))

    drawing = Drawing(WIDTH, HEIGHT)

    def rect(x, y, w, h, fill, stroke=None, weight=.55):
        drawing.add(Rect(x, HEIGHT-y-h, w, h, fillColor=fill, strokeColor=stroke,
                         strokeWidth=weight))

    def text(x, y, label, size=10, face=REGULAR, align="middle"):
        drawing.add(String(x, HEIGHT-y, label, fontName=face, fontSize=size,
                           textAnchor=align, fillColor=black))

    def line(x0, y0, x1, y1, weight=.65, color=black, dash=None):
        drawing.add(Line(x0, HEIGHT-y0, x1, HEIGHT-y1, strokeWidth=weight,
                         strokeColor=color, strokeDashArray=dash))

    def arrow(x0, x1, y):
        line(x0, y, x1-3, y, .75)
        drawing.add(Polygon([x1, HEIGHT-y, x1-4.4, HEIGHT-y+2, x1-4.4, HEIGHT-y-2],
                            fillColor=black, strokeColor=None))

    def title(letter, y, label):
        text(6, y, letter+".", 14.2, BOLD, "start")
        text(WIDTH/2, y, label, 13.0, BOLD)

    def grid(x, y, values, cell_w, cell_h, group):
        shades = COUNT_SHADES[group]
        for r, row in enumerate(values):
            for j, value in enumerate(row):
                rect(x+j*cell_w, y+r*cell_h, cell_w, cell_h, shades[value],
                     white, .4)
        rect(x, y, len(values[0])*cell_w, len(values)*cell_h, None, INK, .45)

    def hatch(x, y, w, h, source):
        """Source A slopes up, B is vertical and C slopes down on every copy."""
        spacing = 4
        if source == 2:
            for tick in range(2, int(w), spacing):
                line(x+tick, y, x+tick, y+h, .50, INK)
            return
        for tick in range(-int(h)-spacing, int(w)+1, spacing):
            left, right = max(0, tick), min(w, tick+h)
            if right <= left:
                continue
            y_left, y_right = left-tick, right-tick
            if source == 1:
                y_left, y_right = h-y_left, h-y_right
            line(x+left, y+y_left, x+right, y+y_right, .50, INK)

    def ribbon(source, x_top, x_bottom, width, top, bottom):
        """Join equal-width intervals; both edges use the same horizontal shift."""
        length = bottom-top
        bend = .40*length
        band = ShapePath(fillColor=FILLS[source], strokeColor=INK, strokeWidth=.42)
        band.moveTo(x_top, HEIGHT-top)
        band.curveTo(x_top, HEIGHT-top-bend, x_bottom, HEIGHT-bottom+bend,
                     x_bottom, HEIGHT-bottom)
        band.lineTo(x_bottom+width, HEIGHT-bottom)
        band.curveTo(x_bottom+width, HEIGHT-bottom+bend, x_top+width, HEIGHT-top-bend,
                     x_top+width, HEIGHT-top)
        band.closePath()
        drawing.add(band)

    def bar(x, y, fractions, h=16, deductions=None, label=True, label_offset=0):
        """All widths use UNIT, including an omission response scaled below one."""
        start = x
        edges = [x]
        for j, fraction in enumerate(fractions):
            w = UNIT*fraction
            if w > 0:
                rect(x, y, w, h, FILLS[j])
                if deductions is not None and deductions[j] > 0:
                    dw = UNIT*deductions[j]
                    assert dw <= w+1e-8
                    hatch(x, y, dw, h, j)
                    if dw < w-1e-8:
                        line(x+dw, y, x+dw, y+h, .45)
                if label:
                    text(x+w/2, y+h/2+3+label_offset, LABELS[j], 8.8 if j == 0 else 9.2)
                x += w
            edges.append(x)
        for edge in sorted(set(edges[1:-1])-{start,x}):
            line(edge,y,edge,y+h,.55)
        rect(start, y, x-start, h, None, INK, .65)
        return edges

    rect(0, 0, WIDTH, HEIGHT, white)
    # Schematic fractions, ordered Unknown, A, B, C. Each row averages the
    # specimens of one withheld source; give the three source rows equal weight.
    weights = ((23, 0, 15, 7), (25, 9, 0, 11), (18, 12, 15, 0))
    rows = [tuple(v/sum(row) for v in row) for row in weights]
    mean = tuple(sum(row[j] for row in rows)/len(rows) for j in range(len(LABELS)))
    sink_weights = (22, 30, 26, 25)
    full = tuple(v/sum(sink_weights) for v in sink_weights)
    u = full[0]/mean[0]
    scaled = tuple(u*v for v in mean)
    deductions = (0., *scaled[1:])
    estimated = (u, *(s-d for s,d in zip(full[1:],deductions[1:])))
    assert all(row[i+1] == 0 and isclose(sum(row),1) for i,row in enumerate(rows))
    assert all(v >= 0 for v in estimated) and isclose(sum(estimated),1)
    assert isclose(scaled[0],full[0]) and isclose(u-full[0],sum(deductions))

    # a. Group the reference matrix by origin; use identical specimen profiles in b.
    right = 399
    title("a", 15, "Assign sink reads to microbial sources")
    text(107, 33, "Reference counts", 10.3, BOLD)
    text(226, 33, "Sink counts", 10.3, BOLD)
    text(21, 64, "Taxa", 9.2, align="start")
    for i, source in enumerate(PROFILES):
        x = 56+i*35
        text(x+16, 47, source, 9.4)
        grid(x, 51, PROFILES[source], 16, 5.7, source)
    grid(220, 51, SINK, 12, 5.7, "Sink")
    text(318, 56, "Fit to A, B, C", 9.5)
    arrow(244, 392, 66)
    text(right+UNIT/2, 48, "Full-panel assignments", 10.3, BOLD)
    bar(right, 56, full, 19)

    # b. Omit the entire reference group. Each traced specimen has known origin.
    title("b", 108, "Withhold each source")
    text(37, 127, "True source", 10, BOLD)
    text(116, 127, "References", 10, BOLD)
    text(181+UNIT/2, 127, "Assignments", 10, BOLD)
    for j, source in enumerate(PROFILES):
        text(90+j*25, 142, source, 9.3)
    for i, source in enumerate(PROFILES):
        y=148+i*23
        text(19, y+11, source, 10.2, BOLD)
        grid(31,y,PROFILES[source],9,3.2,source)
        for j, ref in enumerate(PROFILES):
            x=82+j*25
            if source==ref:
                # An empty position marks a source missing from the fitted panel.
                line(x+3,y+8,x+13,y+8,.8,INK)
            else:
                grid(x,y,PROFILES[ref],8,3.2,ref)
        arrow(155,174,y+8)
        bar(181,y,rows[i],16)
    drawing.add(PolyLine([376,HEIGHT-148,380,HEIGHT-148,
                          380,HEIGHT-210,376,HEIGHT-210],
                         strokeColor=INK,strokeWidth=.65,fillColor=None))
    arrow(380,395,179)
    text(right+UNIT/2, 162, "Aggregated omission response", 10.3, BOLD)
    bar(right,170,mean,18)

    # c. Scale the omission response and compare whole sink compositions.
    title("c", 234, "Estimate source fractions")
    origin=108
    text(origin+UNIT/2, 254, "Scale the response", 10.8, BOLD)
    text(right+UNIT/2, 254, "Sink composition", 10.8, BOLD)
    for baseline, label in [(277.5, "Omission response"), (292.5, "Sink reads"),
                            (303, "assigned to unknown"), (322.5, "Scaled response")]:
        text(origin-7, baseline, label, 9.4, align="end")
    template=bar(origin,267,mean,15)
    blue_end=origin+UNIT*full[0]
    fit_y=312
    # The sink unknown and the recognized part of the scaled mean coincide.
    fit_end=origin+UNIT*u
    for old,new in ((template[1],blue_end),(template[-1],fit_end)):
        line(old,282,new,fit_y,.65,INK)
    rect(origin,289,blue_end-origin,11,FILLS[0],INK,.55)
    for x in (origin,blue_end):
        line(x,301,x,fit_y-1,.65,INK,[1.8,1.5])
    scaled_edges = bar(origin,fit_y,scaled,14,deductions=deductions,label=False)
    line(origin,330,fit_end,330)
    for x in (origin,fit_end):
        line(x,327.8,x,332.2)
    text((origin+fit_end)/2,343,"Total unknown",9.4,BOLD)
    arrow(302, 346, 296)
    # Each ribbon carries the same interval from its known-source assignment
    # into the unknown portion of the estimated composition. The narrow strip
    # inside that portion is an exact copy of the scaled response at left.
    full_y, est_y, h = 263, 319, 21
    text(right-7, full_y+h/2+3, "Full panel", 9.7, align="end")
    text(right-7, est_y+h/2+3, "Estimated", 9.7, BOLD, "end")
    upper = bar(right, full_y, full, h, label_offset=-2.9)
    strip_h = 5.5
    for j in range(1, len(LABELS)):
        width = UNIT*deductions[j]
        # Place each removed piece directly beneath its source letter.
        start = (upper[j]+upper[j+1]-width)/2
        target = right + scaled_edges[j] - origin
        rect(start, full_y+h-strip_h, width, strip_h, FILLS[j], INK, .55)
        hatch(start, full_y+h-strip_h, width, strip_h, j)
        ribbon(j, start, target, width, full_y+h, est_y)
    lower = bar(right, est_y, estimated, h)
    strip = bar(right, est_y, scaled, strip_h, deductions=deductions, label=False)
    assert isclose(upper[0],lower[0]) and isclose(upper[-1],lower[-1])
    assert isclose(strip[-1], lower[1])
    for j in range(1,len(LABELS)):
        width = UNIT*deductions[j]
        assert isclose(strip[j+1]-strip[j], width)
        assert isclose(strip[j]-right, scaled_edges[j]-origin)
        assert isclose((upper[j+1]-upper[j])-(lower[j+1]-lower[j]), width)
    key_text = "Reassigned to unknown"
    swatch = 10
    key_width = 3*swatch+4+pdfmetrics.stringWidth(key_text, REGULAR, 9.1)
    key_x = right+(UNIT-key_width)/2
    for j in range(1, len(LABELS)):
        x = key_x+(j-1)*swatch
        rect(x, 349, swatch, 7, FILLS[j], INK, .5)
        hatch(x, 349, swatch, 7, j)
    text(key_x+3*swatch+4, 355.8, key_text, 9.1, align="start")

    OUT.mkdir(exist_ok=True)
    renderPDF.drawToFile(drawing, str(OUT/"fig1_omission.pdf"), title=TITLE)
    svg = OUT/"fig1_omission.svg"
    renderSVG.drawToFile(drawing, str(svg))
    markup = svg.read_text()
    for alias, style in [(REGULAR,""),(BOLD," font-weight: bold;")]:
        markup=markup.replace("font-family: "+alias+";", "font-family: Arial, Helvetica, sans-serif;"+style)
    start=markup.index(">",markup.index("<svg"))+1
    description=("A, B and C represent sampled habitats or materials that could contribute microbes "
                 "to the sink. Reference matrices share their source colours with the bars. "
                 "White cells denote zero counts and darker cells denote higher counts. Each group is withheld in "
                 "turn and its specimens are traced against the other two groups. The three assignment "
                 "bars give equal weight to each source in the aggregated omission response. In the illustrated "
                 "fit, the mean bar is scaled until its unknown segment matches the sink assignment. "
                 "The whole scaled bar estimates the total unknown fraction. Full-panel and estimated "
                 "composition bars share a scale. Matching upward, vertical and downward hatching identifies the A, B and C deductions. Ribbons trace them from the full-panel bar into the estimated unknown fraction. "
                 "All counts and proportions are schematic.")
    svg.write_text(markup[:start]+"<title>"+escape(TITLE)+"</title><desc>"+
                   escape(description)+"</desc>"+markup[start:])


if __name__ == "__main__":
    render()
