"""Create the three-page Night Owls brief from the reviewed vector figures.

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
FIGURES = ("boundary", "registration", "components")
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
        text(465, 754, "DECEMBER 13, 2026", BOLD, 9, GRAY)
        rule(742)
        text(42, 701, title, BOLD, 24)
        y = para(685, lead, 11.1, 15.6)
        if y < 618:
            raise ValueError("Lead would overlap figure")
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
        text(536, 28, f"{number}  /  3", BOLD, 9, GRAY)
        pdf.showPage()

    page(
        1,
        "ANATOMICAL CORRESPONDENCE",
        "Which registration lined up better?",
        "We applied six registrations to the same functional image from each of 56 runs. Using an average of corrected volumes instead of a separate single-band reference scan raised the median boundary score by 0.79 percentile points. All four people showed the same direction of change.",
        "Why the choice of test image matters",
        [
            "We asked whether sharp changes in functional signal fell at the gray–white matter boundary identified on each person’s anatomical scan. The score ranks changes at that boundary relative to changes elsewhere in the brain. A higher rank means stronger edges at the expected location.",
            "When we scored each registration’s own reference on identical voxels, the separate scan led by 0.88 percentile points. When we held those voxels fixed and scored the same second-echo mean, the corrected average led by 0.86 points. Using all voxels shared by the six means gave the primary estimate of 0.79 points.",
        ],
        "What might explain the reversal?",
        "Contrast and sharpness can affect the score. The median root mean square distance between sampling locations was 0.94 mm. Because some volumes contribute to both the corrected reference and the test image, an independent measurement would help establish anatomical accuracy.",
    )

    page(
        2,
        "FUNCTIONAL REGISTRATION",
        "Repeatability across visits",
        "With the corrected run average, all four participants showed slightly higher cross-visit correlations for the Shared Reward partner contrast and monetary reward anticipation. The median paired changes were +0.00545 and +0.00515, respectively. Absolute task correlations remained low.",
        "Study design",
        [
            "We evaluated four people with repeated four-echo functional MRI in Night Owls using fMRIPrep 26.0.0rc1 and dynamic MEDIC distortion correction. Each person contributed three evaluation visits. We matched each held-out run to a different visit with the same task and run number.",
            "We correlated voxel values within each person across visits. Each registration received the same mean image or unthresholded task effect. Paired changes used the same voxels across both visits and both methods. We took medians across runs within visits, visits within people, then across people.",
        ],
        "A small gain from a low starting point",
        "With the separate scan and corrected average, respectively, the median correlations were −0.023 and −0.010 for Shared Reward, +0.060 and +0.062 for monetary reward anticipation, and 0.98451 and 0.98540 for mean images. Paired differences were calculated before aggregation, so they can differ from differences between these medians.",
    )

    page(
        3,
        "FIRST-LEVEL MODEL",
        "Sensitivity to nuisance regressors",
        "The primary task models included motion, slow drift and indicators for unstable initial frames. Adding six anatomical CompCor (aCompCor) regressors reduced the median registration difference for the Shared Reward partner contrast to +0.00219 and for monetary reward anticipation to +0.00057.",
        "How to read the task results",
        [
            "The figure holds registration fixed and compares the two statistical models. Median repeatability increased for monetary incentive delay and decreased for Shared Reward. Each contrast showed both positive and negative changes across people. Completing the final pair reversed the preliminary direction for reward anticipation.",
            "The partner contrast compares the reward-minus-punishment effect for a stranger with that for a computer. The all-partner contrast sums those two effects. Monetary incentive delay compares reward with neutral anticipation and positive with negative feedback.",
        ],
        "What remains unresolved",
        "The four participants provide a descriptive comparison. Distinguishing task attenuation from noise reduction requires checking design overlap and contrast uncertainty. Regional, motion and field-variation analyses and a verified static correction comparison remain outside this extract.",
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
        if float(graphic.mediabox.height) * scale > 318:
            raise ValueError("Unexpected figure aspect ratio")
        page.merge_transformed_page(graphic, Transformation().scale(scale).translate(24, 297))
    writer.write(ROOT / "Night-Owls-validation.pdf")


if __name__ == "__main__":
    main()
