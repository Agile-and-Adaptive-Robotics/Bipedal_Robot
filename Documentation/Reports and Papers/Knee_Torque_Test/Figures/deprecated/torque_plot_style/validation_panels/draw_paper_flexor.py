"""Draw Figure 12(B) from the verified MATLAB series on Figure 12(A)'s print grid."""

import argparse
import importlib.util
import json
from pathlib import Path

from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


HERE = Path(__file__).resolve().parent
PAPERS = HERE.parents[3]
DATA_DIR = PAPERS / 'Dissertation/Notes/figure_names_and_overview_20261119/validation_figures'
SOURCE = importlib.util.spec_from_file_location('validation_plot', DATA_DIR / 'draw_flexor.py')
plot = importlib.util.module_from_spec(SOURCE)
SOURCE.loader.exec_module(plot)


def coordinates(value, key):
    if key == 'angle':
        return plot.scale(value, (-125, 15), 52.5, 424.5)
    return plot.scale(value, (-105, 5), 47.125, 340.375)


def draw_axes(pdf):
    left, bottom = coordinates(-125, 'angle'), coordinates(-105, 'torque')
    right, top = coordinates(15, 'angle'), coordinates(5, 'torque')
    pdf.setStrokeColorRGB(*plot.INK)
    pdf.setFillColorRGB(*plot.INK)
    pdf.setLineWidth(2)
    pdf.setFont('ArialBold', 12)
    pdf.line(left, bottom, right, bottom)
    pdf.line(left, bottom, left, top)
    for angle in range(-125, 16, 5):
        x = coordinates(angle, 'angle')
        major = angle % 30 == 0
        pdf.line(x, bottom, x, bottom + (9.3 if major else 4.65))
        if major:
            pdf.drawCentredString(x, bottom - 15.65, str(angle))
    for torque in range(-104, 5, 2):
        y = coordinates(torque, 'torque')
        major = torque % 10 == 0
        pdf.line(left, y, left + (9.3 if major else 4.65), y)
        if major:
            pdf.drawRightString(left - 4.5, y - 4.12, str(torque))
    pdf.saveState()
    pdf.translate(14.6, (bottom + top) / 2)
    pdf.rotate(90)
    pdf.drawCentredString(0, 0, 'Torque, N m')
    pdf.restoreState()
    mid = (left + right) / 2
    pdf.setFont('ArialBoldItalic', 12.75)
    pdf.drawString(mid - 13.8, 16, 'θ')
    pdf.setFont('ArialBold', 12)
    pdf.drawString(mid - 5.9, 10.5, 'k')
    pdf.setFont('ArialBold', 12.75)
    pdf.drawString(mid + 1.2, 16, ', °')


def draw_key(pdf, series):
    entries = [('design', 'Two-BPA design, 620 kPa'), ('human', 'Biceps femoris short head'),
               ('prediction', 'Model at measured pressure'), ('measured', 'Measured')]
    x, y, height = 68.5, 62.5, 58.5
    width = 41 + max(pdfmetrics.stringWidth(name, 'ArialBold', 12) for _, name in entries)
    pdf.setStrokeColorRGB(*plot.INK)
    pdf.setFillColorRGB(1, 1, 1)
    pdf.setLineWidth(2)
    pdf.rect(x, y, width, height, fill=1, stroke=1)
    pdf.setFillColorRGB(*plot.BLACK)
    pdf.setFont('ArialBold', 12)
    for i, (kind, text) in enumerate(entries):
        baseline = y + height - 12.25 - i * 13.4
        center = baseline + 4.2
        if kind in ('design', 'human'):
            plot.stroke_curve(pdf, [(x + 3, center), (x + 33, center)], kind)
        else:
            plot.marker(pdf, x + 18, center, 36,
                        plot.BLUE if kind == 'measured' else plot.GOLD, series[kind]['alpha'])
        pdf.drawString(x + 35.25, baseline, text)


def draw(output, fonts):
    series = {s['name']: s for s in json.loads((DATA_DIR / 'flexor_data.json').read_text(encoding='utf-8'))['series']}
    pdfmetrics.registerFont(TTFont('ArialBold', fonts / 'arialbd.ttf'))
    pdfmetrics.registerFont(TTFont('ArialBoldItalic', fonts / 'arialbi.ttf'))
    pdf = canvas.Canvas(str(output), pagesize=(500, 354), invariant=1,
                        initialFontName='ArialBold', initialFontSize=12)
    pdf.setTitle('Physical validation of the two-BPA flexor')
    draw_axes(pdf)
    for name in ('design', 'human'):
        values = series[name]
        points = [(coordinates(x, 'angle'), coordinates(y, 'torque')) for x, y in zip(values['x'], values['y'])]
        plot.stroke_curve(pdf, points, name)
    for name, color in [('prediction', plot.GOLD), ('measured', plot.BLUE)]:
        values = series[name]
        for x, y in zip(values['x'], values['y']):
            plot.marker(pdf, coordinates(x, 'angle'), coordinates(y, 'torque'), values['area'], color, values['alpha'])
    draw_key(pdf, series)
    pdf.showPage()
    pdf.save()


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('output', type=Path)
    args.add_argument('--fonts', type=Path, default=Path('C:/Windows/Fonts'))
    opts = args.parse_args()
    draw(opts.output, opts.fonts)
