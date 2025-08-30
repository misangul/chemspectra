from __future__ import annotations
from pathlib import Path
from typing import Dict
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen import canvas
from reportlab.lib.units import cm
from reportlab.lib.utils import ImageReader

def draw_wrapped(c: canvas.Canvas, text: str, x: float, y: float, max_width: float, leading: float = 12):
    from reportlab.pdfbase.pdfmetrics import stringWidth
    words = text.split(); line = ""
    while words:
        w = words.pop(0)
        test = (line + " " + w).strip()
        if stringWidth(test, "Helvetica", 10) <= max_width:
            line = test
        else:
            c.drawString(x, y, line); y -= leading; line = w
    if line: c.drawString(x, y, line); y -= leading
    return y

def generate_pdf(stats: Dict, figs: Dict[str, str], out_path: str | Path):
    out_path = Path(out_path)
    c = canvas.Canvas(str(out_path), pagesize=A4)
    w,h = A4; margin = 2*cm; y = h - margin
    c.setFont("Helvetica-Bold", 16); c.drawString(margin, y, "MS Dataset — EDA Report"); y -= 18
    c.setFont("Helvetica", 10)
    y = draw_wrapped(c, "Unified mass-spectrometry dataset report.", margin, y, w-2*margin)
    y -= 6; c.setFont("Helvetica-Bold", 12); c.drawString(margin, y, "Key figures:"); y -= 14; c.setFont("Helvetica",10)
    for k in ["n_spectra","n_structures","n_unique_pairs"]:
        c.drawString(margin, y, f"- {k.replace('_',' ').title()}: {stats.get(k, 0)}"); y -= 12
    for title,fig in figs.items():
        if y < 6*cm: c.showPage(); y = h - margin
        c.setFont("Helvetica-Bold", 12); c.drawString(margin, y, title); y -= 12
        try:
            img = ImageReader(fig); imgw,imgh = img.getSize(); scale = min((w-2*margin)/imgw, (h/2)/imgh)
            c.drawImage(img, margin, y-imgh*scale, imgw*scale, imgh*scale); y -= imgh*scale + 10
        except Exception:
            c.setFont("Helvetica", 10); y = draw_wrapped(c, f"[missing figure: {fig}]", margin, y, w-2*margin)
    if y < margin: c.showPage(); y = h - margin
    c.setFont("Helvetica-Bold", 12); c.drawString(margin, y, "Notes:"); y -= 12
    c.setFont("Helvetica", 10); y = draw_wrapped(c, "Resolution counts use overrides where needed; classes via RDKit heuristics.", margin, y, w-2*margin)
    c.save()
