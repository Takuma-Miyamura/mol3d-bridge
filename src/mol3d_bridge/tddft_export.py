"""
TDDFT exports: an Excel workbook driven by formulas (shifts / broadening / gauge editable in Excel, live
UV-vis and CD charts, MO energy-level diagram) and a ChemDraw MO diagram (.cdxml).

Adapted from orca_mo_diagram.py by Takuma Miyamura; the data now come from Mol3D Bridge's ORCA *and*
Gaussian reader (qcout) instead of an ORCA-only parser.
"""
from __future__ import annotations

import math
from pathlib import Path

from openpyxl import Workbook
from openpyxl.chart import ScatterChart, Reference, Series
from openpyxl.chart.label import DataLabel, DataLabelList
from openpyxl.chart.series import SeriesLabel, StrRef
from openpyxl.chart.shapes import GraphicalProperties
from openpyxl.chart.text import RichText
from openpyxl.drawing.line import LineProperties, LineEndProperties
from openpyxl.drawing.text import (Paragraph, ParagraphProperties,
                                   CharacterProperties, RichTextProperties, Font as DFont)
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.workbook.defined_name import DefinedName
from openpyxl.worksheet.datavalidation import DataValidation

HC = 1239.84193          # eV nm
COLORS = ["5BB55B", "3A86FF", "E8336D", "F39C12", "8E44AD", "16A085"]
N_GRID = 401             # points in the simulated spectra

ARIAL = Font(name="Arial")
ARIAL_B = Font(name="Arial", bold=True)
BLUE = Font(name="Arial", color="0000FF")
BLUE_B = Font(name="Arial", color="0000FF", bold=True)
HDR_FONT = Font(name="Arial", bold=True, color="FFFFFF")
HDR_FILL = PatternFill("solid", fgColor="404040")
INPUT_FILL = PatternFill("solid", fgColor="FFFF00")
GROUP_FILLS = ["D9D9D9", "DDEBF7", "FCE4D6", "E2EFDA"]
THIN = Side(style="thin", color="999999")


# ----------------------------------------------------------------- chart helpers
def _txt(size=1000, bold=False, color="000000", rot=None):
    body = RichTextProperties(rot=rot, vert="horz") if rot is not None else RichTextProperties()
    return RichText(bodyPr=body, p=[Paragraph(
        pPr=ParagraphProperties(defRPr=CharacterProperties(
            sz=size, b=bold, solidFill=color, latin=DFont(typeface="Arial"))),
        r=[], endParaRPr=CharacterProperties())])


def _hide_other_labels(s):
    for k in ("showVal", "showSerName", "showCatName", "showLegendKey", "showPercent"):
        setattr(s.dLbls, k, False)


def _series(ws, col, xs, ys, name, color="000000", width_pt=2.5, dash=None, tail=None,
            name_formula=None):
    """Write xs/ys to two columns of ws (row 1 = name) and return a styled series."""
    ws.cell(row=1, column=col, value=name_formula or name)
    for k, (x, y) in enumerate(zip(xs, ys)):
        ws.cell(row=2 + k, column=col, value=x)
        ws.cell(row=2 + k, column=col + 1, value=y).number_format = "0.000"
    xr = Reference(ws, min_col=col, min_row=2, max_row=1 + len(xs))
    yr = Reference(ws, min_col=col + 1, min_row=2, max_row=1 + len(xs))
    s = Series(yr, xr, title=name)
    if name_formula:   # series name taken from a (formula) cell -> live label
        from openpyxl.utils import get_column_letter
        s.tx = SeriesLabel(strRef=StrRef(f"'{ws.title}'!${get_column_letter(col)}$1"))
    s.marker.symbol = "none"
    s.smooth = False
    ln = LineProperties(solidFill=color, w=int(width_pt * 12700))
    if dash:
        ln.prstDash = dash
    if tail:
        ln.tailEnd = LineEndProperties(type=tail, w="med", len="med")
    s.graphicalProperties = GraphicalProperties(ln=ln)
    return s


def _spectrum_chart(title, ydata, xdata, ytitle, color):
    ch = ScatterChart()
    ch.title = title
    ch.style = 13
    ch.legend = None
    ch.height, ch.width = 8.5, 16
    s = Series(ydata, xdata, title=title)
    s.marker.symbol = "none"
    s.smooth = True
    s.graphicalProperties = GraphicalProperties(ln=LineProperties(solidFill=color, w=25400))
    ch.series.append(s)
    ch.x_axis.title = "λ / nm"
    ch.y_axis.title = ytitle
    ch.x_axis.number_format = "0"
    ch.y_axis.number_format = "General"
    ch.x_axis.majorGridlines = None
    ch.x_axis.delete = False
    ch.y_axis.delete = False
    ch.x_axis.tickLblPos = "low"          # keep λ labels at the bottom (CD goes negative)
    ch.x_axis.txPr = _txt(900)
    ch.y_axis.txPr = _txt(900)
    return ch


# ----------------------------------------------------------------- workbook
def build(mos, states, source_name, xlsx, nstates=3, n_occ=3, n_virt=3, one_based=False,
          shift_uv=0.0, shift_cd=0.0, sigma_uv=0.20, sigma_cd=0.20, gauge="length"):
    homo = max(i for i, occ, _ in mos if occ > 0.5)
    lumo = homo + 1
    E = {i: round(e, 3) for i, _, e in mos}
    OCC = {i: o for i, o, _ in mos}
    off = 1 if one_based else 0
    snums = sorted(states)

    def mo_name(i):
        d = i - homo if i <= homo else i - lumo
        base = "HOMO" if i <= homo else "LUMO"
        return base if d == 0 else f"{base}{d:+d}"

    wb = Workbook()
    wb.calculation.fullCalcOnLoad = True

    # ================= Control sheet (the "UI") =================
    cs = wb.active
    cs.title = "Control"
    cs.column_dimensions["A"].width = 36
    cs.column_dimensions["B"].width = 12
    cs.column_dimensions["C"].width = 58
    cs["A1"] = "Spectrum controls"
    cs["A1"].font = Font(name="Arial", bold=True, size=14)
    cs["A2"] = f"Source: {source_name}"
    cs["A2"].font = Font(name="Arial", italic=True, color="666666")

    lam_lo = max(150, 10 * math.floor((HC / states[snums[-1]]["eV"] - 30) / 10))
    lam_hi = 10 * math.ceil((HC / states[snums[0]]["eV"] + 80) / 10)
    inputs = [  # name, label, value, format, note
        ("ShiftUV", "UV-vis energy shift ΔE (eV)", shift_uv, "+0.000;-0.000;0.000",
         "Added to every excitation energy. Negative = red shift (longer λ)."),
        ("ShiftCD", "CD energy shift ΔE (eV)", shift_cd, "+0.000;-0.000;0.000",
         "Added to every excitation energy. Negative = red shift (longer λ)."),
        ("SigmaUV", "UV-vis broadening σ (eV)", sigma_uv, "0.000",
         "Gaussian half-width at 1/e of maximum."),
        ("SigmaCD", "CD broadening σ (eV)", sigma_cd, "0.000",
         "Gaussian half-width at 1/e of maximum."),
        ("Gauge", "Rotatory strength used for CD", gauge, "@",
         "Dropdown: length or velocity."),
        ("LamMin", "Spectrum range: λ min (nm)", lam_lo, "0", ""),
        ("LamMax", "Spectrum range: λ max (nm)", lam_hi, "0", ""),
    ]
    r0 = 4
    for k, (nm, lab, val, fmt, note) in enumerate(inputs):
        r = r0 + k
        cs.cell(row=r, column=1, value=lab).font = ARIAL_B
        c = cs.cell(row=r, column=2, value=val)
        c.font, c.fill, c.number_format = BLUE_B, INPUT_FILL, fmt
        c.alignment = Alignment(horizontal="center")
        c.border = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
        cs.cell(row=r, column=3, value=note).font = Font(name="Arial", size=9, color="666666")
        wb.defined_names[nm] = DefinedName(nm, attr_text=f"Control!$B${r}")
    r = r0 + len(inputs) + 1
    cs.cell(row=r, column=1, value="hc (eV·nm), λ = hc / E").font = ARIAL
    cs.cell(row=r, column=2, value=HC).font = BLUE
    cs.cell(row=r, column=2).number_format = "0.00000"
    wb.defined_names["HC"] = DefinedName("HC", attr_text=f"Control!$B${r}")

    dv = DataValidation(type="list", formula1='"length,velocity"', allow_blank=False)
    cs.add_data_validation(dv)
    dv.add(f"B{r0 + 4}")
    num = DataValidation(type="decimal", operator="between", formula1="-5", formula2="5")
    cs.add_data_validation(num)
    num.add(f"B{r0}:B{r0 + 3}")

    r += 2
    cs.cell(row=r, column=1, value="How to use").font = ARIAL_B
    for t in ["Edit only the yellow cells. Table (States sheet), spectra and diagram labels update.",
              "Shifted energy E' = E + ΔE ;  shifted λ' = hc / E'.",
              "UV-vis: ε(E) = 1.3063e8 / σ(cm⁻¹) · Σ f·exp[−((E−E')/σ)²]   (L mol⁻¹ cm⁻¹)",
              "CD: Δε(E) = Σ E'·R·exp[−((E−E')/σ)²] / (2.296e−39·√π·σ),  R in cgs",
              "Example: ΔE = −0.25 moves a 398 nm band to ~433 nm."]:
        r += 1
        cs.cell(row=r, column=1, value=t).font = Font(name="Arial", size=9)

    # ================= States sheet (table) =================
    st = wb.create_sheet("States")
    groups = [("Calculated (unshifted)", 2, 3), ("UV-vis, shifted", 4, 5),
              ("CD, shifted", 6, 7), ("Strengths", 8, 11)]
    for (g, c1, c2), fill in zip(groups, GROUP_FILLS):
        st.merge_cells(start_row=1, start_column=c1, end_row=1, end_column=c2)
        c = st.cell(row=1, column=c1, value=g)
        c.font, c.alignment = ARIAL_B, Alignment(horizontal="center")
        for cc in range(c1, c2 + 1):
            st.cell(row=1, column=cc).fill = PatternFill("solid", fgColor=fill)
    st["D1"].value = '="UV-vis, shifted (ΔE = "&TEXT(ShiftUV,"+0.000;-0.000;0.000")&" eV)"'
    st["F1"].value = '="CD, shifted (ΔE = "&TEXT(ShiftCD,"+0.000;-0.000;0.000")&" eV)"'
    heads = ["State", "E (eV)", "λ (nm)", "E' (eV)", "λ' (nm)", "E' (eV)", "λ' (nm)",
             "f", "R length (10⁻⁴⁰ cgs)", "R velocity (10⁻⁴⁰ cgs)", "R used for CD",
             "Major contributions (≥ 5 %)"]
    for c, h in enumerate(heads, 1):
        cell = st.cell(row=2, column=c, value=h)
        cell.font, cell.fill = HDR_FONT, HDR_FILL
        cell.alignment = Alignment(horizontal="center", wrap_text=True)
    st.row_dimensions[2].height = 30
    first = 3
    srow = {}
    for k, n in enumerate(snums):
        r = first + k
        srow[n] = r
        s = states[n]
        contrib = ", ".join(f"{mo_name(a)}→{mo_name(b)} ({w*100:.0f}%)"
                            for a, b, w in sorted(s["conf"], key=lambda c: -c[2]) if w >= 0.05)
        row = [f"S{n}", s["eV"], s["nm"],
               f"=B{r}+ShiftUV", f"=HC/D{r}", f"=B{r}+ShiftCD", f"=HC/F{r}",
               s["f"], s["R_len"], s["R_vel"],
               f'=IF(Gauge="velocity",J{r},I{r})', contrib]
        fmts = [None, "0.0000", "0.0", "0.0000", "0.0", "0.0000", "0.0",
                "0.0000", "0.00", "0.00", "0.00", None]
        for c, (v, f) in enumerate(zip(row, fmts), 1):
            cell = st.cell(row=r, column=c, value=v)
            raw = c in (2, 3, 8, 9, 10)
            cell.font = BLUE if raw else ARIAL
            if f:
                cell.number_format = f
    last = first + len(snums) - 1
    note_r = last + 2
    st.cell(row=note_r, column=1,
            value="Blue = values read from the ORCA output; black = formulas. "
                  "Shifts are set on the Control sheet.").font = Font(name="Arial", size=9, italic=True)
    for col, w in zip("ABCDEFGHIJKL", [8, 9, 9, 9, 9, 9, 9, 9, 12, 12, 11, 55]):
        st.column_dimensions[col].width = w
    st.freeze_panes = "B3"
    rng = lambda c: f"States!${c}${first}:${c}${last}"

    # ================= SpectraData sheet =================
    sd = wb.create_sheet("SpectraData")
    for c, h in enumerate(["λ (nm)", "E (eV)", "ε (L mol⁻¹ cm⁻¹)", "Δε (L mol⁻¹ cm⁻¹)"], 1):
        cell = sd.cell(row=1, column=c, value=h)
        cell.font, cell.fill = HDR_FONT, HDR_FILL
    for k in range(N_GRID):
        r = 2 + k
        sd.cell(row=r, column=1, value=f"=LamMin+{k}*(LamMax-LamMin)/{N_GRID - 1}").number_format = "0.0"
        sd.cell(row=r, column=2, value=f"=HC/A{r}").number_format = "0.0000"
        sd.cell(row=r, column=3, value=(
            f"=1.3062974E8/(SigmaUV*8065.544)*SUMPRODUCT({rng('H')},"
            f"EXP(-(((B{r}-{rng('D')})/SigmaUV)^2)))")).number_format = "0"
        sd.cell(row=r, column=4, value=(
            f"=1E-40/(2.296E-39*SQRT(PI())*SigmaCD)*SUMPRODUCT({rng('F')},{rng('K')},"
            f"EXP(-(((B{r}-{rng('F')})/SigmaCD)^2)))")).number_format = "0.0"
    for col in "ABCD":
        sd.column_dimensions[col].width = 18
    xg = Reference(sd, min_col=1, min_row=2, max_row=1 + N_GRID)
    uv = _spectrum_chart("UV-vis", Reference(sd, min_col=3, min_row=2, max_row=1 + N_GRID),
                         xg, "ε / L mol⁻¹ cm⁻¹", "1F4E9A")
    cd = _spectrum_chart("CD", Reference(sd, min_col=4, min_row=2, max_row=1 + N_GRID),
                         xg, "Δε / L mol⁻¹ cm⁻¹", "C0392B")
    cs.add_chart(uv, "E1")
    cs.add_chart(cd, "E19")

    # ================= Diagram sheet =================
    ds = wb.create_sheet("Diagram")
    pdat = wb.create_sheet("PlotData")
    trans = []
    for n in snums[:nstates]:
        if states[n]["conf"]:
            frm, to, w = max(states[n]["conf"], key=lambda c: c[2])
            trans.append(dict(n=n, frm=frm, to=to, w=w))
    lo = min([homo - n_occ + 1] + [t["frm"] for t in trans])
    hi = max([lumo + n_virt - 1] + [t["to"] for t in trans])
    shown = [i for i in range(lo, hi + 1) if i in E]

    ds["N1"] = f"Source: {source_name}"
    ds["N1"].font = Font(name="Arial", italic=True)
    for c, h in enumerate(["Orbital", "Label", "Occ", "E (eV)"]):
        cell = ds.cell(row=3, column=14 + c, value=h)
        cell.font, cell.fill = HDR_FONT, HDR_FILL
    row_of = {}
    for k, i in enumerate(reversed(shown)):
        r = 4 + k
        row_of[i] = r
        for c, v in enumerate([f"ψ{i + off}", mo_name(i), OCC[i], E[i]]):
            ds.cell(row=r, column=14 + c, value=v).font = BLUE if c == 3 else ARIAL
        ds.cell(row=r, column=17).number_format = "0.000"
    r = 5 + len(shown)
    ds.cell(row=r, column=14, value="HOMO–LUMO gap (eV)").font = ARIAL_B
    c = ds.cell(row=r, column=17, value=f"=Q{row_of[lumo]}-Q{row_of[homo]}")
    c.font, c.number_format = ARIAL_B, "0.000"
    ds.cell(row=r + 2, column=14,
            value="Arrow labels use the UV-vis shifted λ' (States sheet).").font = Font(name="Arial", size=9, italic=True)
    for col, wdt in zip("NOPQ", [12, 11, 7, 9]):
        ds.column_dimensions[col].width = wdt

    ch = ScatterChart()
    ch.style = 13
    ch.legend = None
    ch.height, ch.width = 17, 15
    span = E[shown[-1]] - E[shown[0]]
    e_arrow = max(0.08, 0.05 * span)
    col = 1
    for i in shown:
        s = _series(pdat, col, [0.0, 1.0], [E[i], E[i]], f"{mo_name(i)}   ψ{i + off}")
        s.dLbls = DataLabelList(dLbl=[
            DataLabel(idx=0, showVal=True, showSerName=False, showLegendKey=False,
                      showCatName=False, dLblPos="l", numFmt="0.000", txPr=_txt(1000)),
            DataLabel(idx=1, showVal=False, showSerName=True, showLegendKey=False,
                      showCatName=False, dLblPos="r", txPr=_txt(1000, bold=True))])
        _hide_other_labels(s)
        ch.series.append(s)
        col += 3
        if i <= homo:
            for x, y0, y1 in [(0.13, E[i] - e_arrow / 2, E[i] + e_arrow / 2),
                              (0.19, E[i] + e_arrow / 2, E[i] - e_arrow / 2)]:
                ch.series.append(_series(pdat, col, [x, x], [y0, y1], "e",
                                         width_pt=1.25, tail="arrow"))
                col += 3
    nT = len(trans)
    for k, t in enumerate(trans):
        x = 0.40 + 0.45 * k / (nT - 1) if nT > 1 else 0.6
        color = COLORS[k % len(COLORS)]
        y0, y1 = E[t["frm"]], E[t["to"]]
        sr = srow[t["n"]]
        f_txt = (f'TEXT(States!$H${sr},"0.000")' if states[t["n"]]["f"] is not None else '"n/a"')
        label_formula = (f'="S0→S{t["n"]}, "&TEXT(States!$E${sr},"0")&" nm (f = "&{f_txt}&")"')
        s = _series(pdat, col, [x, x, x], [y0, (y0 + y1) / 2, y1], f"S0→S{t['n']}",
                    color=color, width_pt=2.0, dash="sysDot", tail="triangle",
                    name_formula=label_formula)
        s.dLbls = DataLabelList(dLbl=[
            DataLabel(idx=1, showVal=False, showSerName=True, showLegendKey=False,
                      showCatName=False, dLblPos="l", txPr=_txt(900, True, color, rot=-5400000))])
        _hide_other_labels(s)
        ch.series.append(s)
        col += 3
    ch.x_axis.scaling.min, ch.x_axis.scaling.max = -0.45, 1.55
    ch.x_axis.delete = True
    ch.x_axis.majorGridlines = None
    ch.y_axis.majorGridlines = None
    ch.y_axis.title = "E / eV"
    ch.y_axis.scaling.min = math.floor(E[shown[0]] - 0.08 * span)
    ch.y_axis.scaling.max = math.ceil(E[shown[-1]] + 0.05 * span)
    ch.y_axis.majorUnit = 1.0
    ch.y_axis.number_format = ";;;"        # hide tick numbers (like the paper figure);
    ch.y_axis.majorTickMark = "none"       # delete these two lines to show a numeric axis
    ch.y_axis.delete = False
    ch.y_axis.txPr = _txt(1000)
    ds.add_chart(ch, "A1")

    wb.save(xlsx)
    return (f"HOMO = {homo + off} ({E[homo]:.3f} eV), LUMO = {lumo + off} ({E[lumo]:.3f} eV), "
            f"gap = {E[lumo] - E[homo]:.3f} eV;  {len(states)} excited states")



# ----------------------------------------------------------------- ChemDraw (.cdxml)
# Arial widths (1/1000 em) for rough text-width estimates (used for alignment only)
_AW = {**{d: 556 for d in "0123456789"}, ".": 278, ",": 278, "-": 333, " ": 278, "(": 333,
       ")": 333, "=": 584, "+": 584, "/": 278, "H": 722, "O": 778, "M": 833, "L": 556,
       "U": 722, "S": 667, "E": 667, "V": 667, "n": 556, "m": 833, "f": 278, "e": 556,
       "v": 500, "®": 987, "y": 686}
SYM_ARROW, SYM_PSI = "\u00ae", "y"     # '→' and 'ψ' in the Symbol font


def _runs_width(runs):
    w = 0.0
    for text, font, face, size, _ in runs:
        k = 0.7 if face & 32 else 1.0                       # subscript is smaller
        w += sum(_AW.get(ch, 556) for ch in text) / 1000 * size * k
    return w


def mo_diagram_objects(mos, states, nstates=3, n_occ=3, n_virt=3, one_based=False,
                       shift_uv=0.0, colors=COLORS):
    """Return (lines, texts) of the MO diagram in points, y pointing down.
    lines: dict(x1,y1,x2,y2, kind='level'|'axis'|'electron'|'transition', color)
           the arrow head (if any) is at (x2, y2)
    texts: dict(x, y (baseline), runs=[(text, font, face, size, color)], rot=0|-90)
           font: 'A' Arial, 'S' Symbol; face bits: 1 bold, 2 italic, 32 subscript
    """
    homo = max(i for i, occ, _ in mos if occ > 0.5)
    lumo = homo + 1
    E = {i: e for i, _, e in mos}
    off = 1 if one_based else 0
    snums = sorted(states)
    trans = []
    for n in snums[:nstates]:
        if states[n]["conf"]:
            frm, to, w = max(states[n]["conf"], key=lambda c: c[2])
            trans.append(dict(n=n, frm=frm, to=to))
    lo = min([homo - n_occ + 1] + [t["frm"] for t in trans])
    hi = max([lumo + n_virt - 1] + [t["to"] for t in trans])
    shown = [i for i in range(lo, hi + 1) if i in E]

    e_top, e_bot = E[shown[-1]], E[shown[0]]
    height = 380.0
    k = height / max(e_top - e_bot, 1e-6)                    # pt per eV
    Y = lambda e: 40 + (e_top - e) * k
    X0, X1 = 150.0, 250.0                                    # level line
    lines, texts = [], []

    # energy axis
    lines.append(dict(x1=40, y1=Y(e_bot) + 40, x2=40, y2=Y(e_top) - 30, kind="axis", color=None))
    texts.append(dict(x=2, y=(Y(e_top) + Y(e_bot)) / 2 + 4, rot=0, runs=[
        ("E", "A", 2, 11, None), (" / eV", "A", 0, 11, None)]))

    # label positions pushed apart so text does not overlap (lines stay exact)
    ys = sorted(((Y(E[i]), i) for i in shown))
    lab_y, prev = {}, -1e9
    for y, i in ys:
        y2 = max(y, prev + 12)
        lab_y[i], prev = y2, y2
    for i in shown:
        y = Y(E[i])
        lines.append(dict(x1=X0, y1=y, x2=X1, y2=y, kind="level", color=None))
        ly = lab_y[i] + 3.5
        val = [(f"{E[i]:.3f}", "A", 0, 10, None)]
        texts.append(dict(x=X0 - 6 - _runs_width(val), y=ly, rot=0, runs=val))
        d = i - homo if i <= homo else i - lumo
        name = ("HOMO" if i <= homo else "LUMO") + ("" if d == 0 else f"{d:+d}")
        if abs(d) <= 1:                                      # like the paper: name only for frontier MOs
            texts.append(dict(x=62, y=ly, rot=0, runs=[(name, "A", 1, 10, None)]))
        texts.append(dict(x=X1 + 6, y=ly, rot=0, runs=[
            (SYM_PSI, "S", 2, 11, None), (str(i + off), "A", 32, 10, None)]))
        if i <= homo:                                        # electron pair
            for x, up in ((160, True), (167, False)):
                a, b = (y + 7, y - 7) if up else (y - 7, y + 7)
                lines.append(dict(x1=x, y1=a, x2=x, y2=b, kind="electron", color=None))

    for kk, t in enumerate(trans):
        x = 190 + 16 * kk
        col = colors[kk % len(colors)]
        y0, y1 = Y(E[t["frm"]]), Y(E[t["to"]])
        lines.append(dict(x1=x, y1=y0, x2=x, y2=y1 + 1, kind="transition", color=col))
        st = states[t["n"]]
        nm = HC / (st["eV"] + shift_uv)
        f = st.get("f")
        runs = [("S", "A", 0, 9, col), ("0", "A", 32, 9, col), (" ", "A", 0, 9, col),
                (SYM_ARROW, "S", 0, 9, col), (" S", "A", 0, 9, col), (str(t["n"]), "A", 32, 9, col),
                (f", {nm:.0f} nm (", "A", 0, 9, col), ("f", "A", 2, 9, col),
                (f" = {f:.3f})" if f is not None else " = n/a)", "A", 0, 9, col)]
        w = _runs_width(runs)
        texts.append(dict(x=x - 3, y=(y0 + y1) / 2 + w / 2, rot=-90, runs=runs))
    return lines, texts


def _xml_escape(s):
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
             .replace('"', "&quot;"))


def write_cdxml(path, lines, texts):
    """Write the diagram as a ChemDraw CDXML file (lines, arrows and text in one group)."""
    # color table: index 2 = white, 3 = black, 4+ = custom   (CDXML colors are 2-based)
    custom = []
    for o in lines + [r for t in texts for r in t["runs"]]:
        c = o["color"] if isinstance(o, dict) else o[4]
        if c and c not in custom:
            custom.append(c)
    cidx = {c: 4 + n for n, c in enumerate(custom)}
    ci = lambda c: cidx.get(c, 3)

    # shift everything so it starts at a 36 pt margin
    xs = [v for l in lines for v in (l["x1"], l["x2"])] + [t["x"] for t in texts]
    ys = [v for l in lines for v in (l["y1"], l["y2"])] + [t["y"] for t in texts]
    dx, dy = 36 - min(xs), 36 - min(ys) + 12
    W = max(xs) + dx + 120
    H = max(ys) + dy + 36

    out = ['<?xml version="1.0" encoding="UTF-8" ?>',
           '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >',
           '<CDXML CreationProgram="orca_mo_diagram.py" Name="MO diagram" '
           'BoundingBox="0 0 %.2f %.2f" LabelFont="3" LabelSize="10" LabelFace="96" '
           'CaptionFont="3" CaptionSize="10" HashSpacing="2.5" MarginWidth="1.6" '
           'LineWidth="1" BoldWidth="2.5" BondLength="14.4" BondSpacing="18" '
           'color="3" bgcolor="2">' % (W, H),
           '<colortable>', '<color r="1" g="1" b="1"/>', '<color r="0" g="0" b="0"/>']
    for c in custom:
        r, g, b = (int(c[i:i + 2], 16) / 255 for i in (0, 2, 4))
        out.append(f'<color r="{r:.4f}" g="{g:.4f}" b="{b:.4f}"/>')
    out += ['</colortable>', '<fonttable>',
            '<font id="3" charset="iso-8859-1" name="Arial"/>',
            '<font id="4" charset="iso-8859-1" name="Symbol"/>', '</fonttable>',
            f'<page id="1" BoundingBox="0 0 {W:.2f} {H:.2f}" HeaderPosition="36" '
            'FooterPosition="36" PrintTrimMarks="yes" HeightPages="1" WidthPages="1">',
            '<group id="2">']
    oid = 10
    for l in lines:
        x1, y1, x2, y2 = l["x1"] + dx, l["y1"] + dy, l["x2"] + dx, l["y2"] + dy
        # for a graphic Line the first BoundingBox point is the arrow-head end
        attrs = {"level": 'LineType="Bold"',
                 "axis": 'ArrowType="FullHead" HeadSize="1000"',
                 "electron": 'ArrowType="HalfHead" HeadSize="1000"',
                 "transition": 'LineType="Dashed" ArrowType="FullHead" HeadSize="1000"'}[l["kind"]]
        out.append(f'<graphic id="{oid}" BoundingBox="{x2:.2f} {y2:.2f} {x1:.2f} {y1:.2f}" '
                   f'color="{ci(l["color"])}" GraphicType="Line" {attrs}/>')
        oid += 1
    for t in texts:
        x, y = t["x"] + dx, t["y"] + dy
        w, h = _runs_width(t["runs"]), max(r[3] for r in t["runs"])
        if t["rot"]:
            bb = f"{x - h:.2f} {y - w:.2f} {x + 2:.2f} {y:.2f}"
            rot = f' RotationAngle="{int((t["rot"] % 360) * 65536)}"'
        else:
            bb = f"{x:.2f} {y - h:.2f} {x + w:.2f} {y + 2:.2f}"
            rot = ""
        s = "".join(f'<s font="{3 if f == "A" else 4}" size="{sz}" face="{face}" '
                    f'color="{ci(c)}">{_xml_escape(txt)}</s>'
                    for txt, f, face, sz, c in t["runs"])
        out.append(f'<t id="{oid}" p="{x:.2f} {y:.2f}" BoundingBox="{bb}"{rot} '
                   f'InterpretChemically="no">{s}</t>')
        oid += 1
    out += ['</group>', '</page>', '</CDXML>']
    Path(path).write_text("\n".join(out), encoding="utf-8")


def build_cdxml(mos, states, cdxml, nstates=3, n_occ=3, n_virt=3, one_based=False, shift_uv=0.0):
    lines, texts = mo_diagram_objects(mos, states, nstates, n_occ, n_virt, one_based, shift_uv)
    write_cdxml(cdxml, lines, texts)
    return lines, texts




# ----------------------------------------------------------------- data from qcout
def from_result(r):
    """(mos, states) in the structure the workbook / diagram code expects:
    mos = [(index, occupation, E eV)], states = {n: {eV, nm, f, R_len, R_vel, conf=[(from, to, weight)]}}.
    Singlet (or, for open shells, all) states, renumbered 1..N in energy order; α orbitals."""
    if not r.mos:
        raise ValueError("The output has no orbital energies (needed for the MO diagram).")
    mos = [(i, occ, e) for i, occ, e in r.mos["a"]]
    sts = [s for s in r.states if s.mult == r.mult or r.mult != 1]
    sts.sort(key=lambda s: s.ev)
    states = {}
    for k, s in enumerate(sts, 1):
        states[k] = {"eV": s.ev, "nm": HC / s.ev, "f": s.f, "R_len": s.r_len, "R_vel": s.r_vel,
                     "conf": [(a, b, w) for a, b, w, spin in s.conf if spin == "a"] or
                             [(a, b, w) for a, b, w, _ in s.conf],
                     "label": s.label, "orig": s.n}
    if not states:
        raise ValueError("No excited states in this output.")
    return mos, states
