"""Create the Night Owls brief from the reviewed vector figures.

Requires reportlab and pypdf for the publication step only.
"""

from io import BytesIO
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import ParagraphStyle
import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph


ROOT = Path(__file__).resolve().parent
INK = "#132e40"
TEAL = "#00695f"
GRAY = "#485e6b"
BOLD = "VeraBold"
REGULAR = "Vera"
FIGURES = ("boldref", "boundary", "registration", "components")
LINKS = (
    (42, "OpenNeuro ds006707 v1.1.3", "https://openneuro.org/datasets/ds006707/versions/1.1.3"),
    (
        206,
        "Methods and aggregate results",
        "https://github.com/DVS-Lab/nosc-fmriprep-precision/tree/main/publication",
    ),
)


def brief():
    fonts = Path(reportlab.__file__).parent / "fonts"
    for name, filename in ((BOLD, "VeraBd.ttf"), (REGULAR, "Vera.ttf")):
        pdfmetrics.registerFont(TTFont(name, str(fonts / filename)))
    buffer = BytesIO()
    pdf = canvas.Canvas(
        buffer, pagesize=(612, 792), pageCompression=1, invariant=1, initialFontName=REGULAR
    )

    def text(x, y, value, font=REGULAR, size=11, color=INK):
        pdf.setFillColor(HexColor(color))
        pdf.setFont(font, size)
        pdf.drawString(x, y, value)

    def para(y, body, size=10.0, height=13.5, color=INK):
        p = Paragraph(
            body,
            ParagraphStyle(
                "copy", fontName=REGULAR, fontSize=size, leading=height, textColor=HexColor(color)
            ),
        )
        _, h = p.wrap(528, 740)
        p.drawOn(pdf, 42, y - h)
        return y - h

    def rule(y):
        pdf.setLineWidth(0.6)
        pdf.setStrokeColor(HexColor("#bdcccf"))
        pdf.line(42, y, 570, y)

    def page(number, label, title, lead, subhead, body, interpretation, conclusion):
        text(42, 754, "NIGHT OWLS    /    " + label, BOLD, 9, TEAL)
        text(465, 754, "DECEMBER 14, 2026", BOLD, 9, GRAY)
        rule(742)
        text(42, 701, title, BOLD, 24)
        y = para(685, lead, 11.1, 15.6)
        if y < 618:
            raise ValueError("Lead would overlap figure")
        if number == 1:
            y = para(
                368,
                "<b>A</b> shows the change in boundary rank. <b>B</b> shows the change in "
                "correlation between mean images from matched visits. Dashed lines mark the "
                "single-band reference corrected with the run-mean field. Dots show the median "
                "paired change across four participants. Bars span their individual medians "
                "(56 evaluation runs across 12 visits).",
                9.8,
                13.4,
                GRAY,
            )
            if y < 297:
                raise ValueError("Caption would overlap the next section")
        rule(290)
        text(42, 267, subhead, BOLD, 14)
        y = 256
        for part in body:
            y = para(y, part) - 7
        text(42, y - 15, interpretation, BOLD, 13)
        y = para(y - 23, conclusion, 9.9, 13.4, GRAY)
        if y < 54:
            raise ValueError("Text would overlap footer")
        rule(47)
        for x, word, url in LINKS:
            text(x, 28, word, BOLD, 8.6, TEAL)
            pdf.linkURL(
                url,
                (x, 22, x + pdfmetrics.stringWidth(word, BOLD, 8.6), 38),
                relative=0,
                thickness=0,
            )
        text(536, 28, f"{number}  /  {len(FIGURES)}", BOLD, 9, GRAY)
        pdf.showPage()

    page(
        1,
        "MEDIC REFERENCE OPTIONS",
        "Which field should correct the scan?",
        "In four Night Owls participants, the first, early and mean fieldmaps gave similar results when applied to a separate single-band reference scan. The largest change came from using the average of individually corrected BOLD volumes as the reference. Even that change was small.",
        "What the four options change",
        [
            "We compared the four run-level reference options in fMRIPrep 26.0.0rc1. Each used MCFLIRT for motion correction, MEDIC for framewise distortion correction and FSL boundary-based registration to anatomy. We evaluated each registration on the same second-echo mean image per run.",
            "After excluding unstable initial frames, we corrected the separate scan with the mean field, the first retained field or an average of low-motion fields among the first 30 retained volumes. The fourth option used the functional series itself, bypassing the separate scan.",
        ],
        "How large were the differences?",
        "The first and early fields changed the median boundary score by +0.004 and −0.001 percentile points. With the corrected average it rose by 0.79 points. Mean images were already highly correlated across visits (median r = 0.98451). All three median correlation changes were below 0.001.",
    )

    page(
        2,
        "ANATOMICAL CORRESPONDENCE",
        "Which registration lined up better?",
        "For direct registration to anatomy, replacing the single-band reference scan with an average of corrected volumes raised the median boundary score by 0.79 percentile points across 56 runs in four people. Adding a participant-specific functional template changed the score by less than 0.03 percentile points with either reference.",
        "Why the choice of test image matters",
        [
            "We asked whether sharp changes in functional signal fell at the gray–white matter boundary identified on each person’s anatomical scan. The score ranks changes at that boundary relative to changes elsewhere in the brain. A higher rank means stronger edges at the expected location.",
            "When we scored each registration’s own reference on identical voxels, the separate scan led by 0.88 percentile points. When we held those voxels fixed and scored the same second-echo mean, the corrected average led by 0.86 points. Using all voxels shared by the six means gave the primary estimate of 0.79 points.",
        ],
        "What might explain the reversal?",
        "Contrast and sharpness can affect the score. The median root mean square distance between sampling locations was 0.94 mm. Some volumes contribute to both the corrected reference and the test image, so the score alone cannot establish anatomical accuracy.",
    )

    page(
        3,
        "FUNCTIONAL REGISTRATION",
        "Repeatability across visits",
        "With the corrected run average, all four participants showed slightly higher cross-visit correlations for the Shared Reward partner contrast and monetary reward anticipation. The median paired changes were +0.00545 and +0.00515, respectively. Absolute task correlations remained low.",
        "Study design",
        [
            "We used fMRIPrep 26.0.0rc1 with framewise MEDIC distortion correction and FSL boundary-based registration on four-echo Night Owls data. Each participant contributed three evaluation visits. We matched each run to the nearest eligible training visit with the same task and run number.",
            "We correlated voxel values within each person across visits. Each registration received the same mean image or unthresholded task effect. Paired changes used the same voxels across both visits and both methods. We took medians across runs within visits, visits within people, then across people.",
        ],
        "A small gain from a low starting point",
        "With the separate scan and corrected average, respectively, the median correlations were −0.023 and −0.010 for Shared Reward, +0.060 and +0.062 for monetary reward anticipation, and 0.98451 and 0.98540 for mean images. Paired differences were calculated before aggregation, so they can differ from differences between these medians.",
    )

    page(
        4,
        "FIRST-LEVEL MODEL",
        "Sensitivity to nuisance regressors",
        "The primary task models included motion, slow drift and indicators for unstable initial frames. We added six anatomical CompCor (aCompCor) regressors to each model. The median change in repeatability depended on the task, and individual responses varied.",
        "How to read the task results",
        [
            "The figure holds registration fixed and compares the two statistical models. Median repeatability increased for monetary incentive delay and decreased for Shared Reward. Each contrast showed both positive and negative changes across people. Completing the final pair reversed the preliminary direction for reward anticipation.",
            "The partner contrast compares the reward-minus-punishment effect for a stranger with that for a computer. The all-partner contrast sums those two effects. Monetary incentive delay compares reward with neutral anticipation and positive with negative feedback.",
        ],
        "Did aCompCor change the comparison between references?",
        "We compared both references and both models on voxels shared across visits. For reward anticipation, adding aCompCor shifted the difference in correlation toward the separate scan in all four people (median change −0.00466). For the Shared Reward partner contrast, the direction varied (median −0.00024).",
    )
    pdf.save()
    return PdfReader(buffer)


def main():
    report = brief()
    writer = PdfWriter()
    writer.add_metadata(
        {
            "/Title": "Night Owls | Registration and repeatability",
            "/Author": "Night Owls methods study",
        }
    )
    for i, name in enumerate(FIGURES):
        page = writer.add_page(report.pages[i])
        graphic = PdfReader(ROOT / (name + ".pdf")).pages[0]
        scale = 564 / float(graphic.mediabox.width)
        bottom = 390 if name == "boldref" else 297
        if float(graphic.mediabox.height) * scale + bottom > 615:
            raise ValueError("Unexpected figure aspect ratio")
        page.merge_transformed_page(graphic, Transformation().scale(scale).translate(24, bottom))
    writer.write(ROOT / "Night-Owls-validation.pdf")


if __name__ == "__main__":
    main()
