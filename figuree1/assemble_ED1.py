"""Optional vector layout for Extended Data Fig. 1 (Python 3, pypdf 6).

After both R plotting scripts have run, place the two PDF pages without
rasterization. The original black frames share their upper and lower edges.
"""
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import DecodedStreamObject, DictionaryObject, NameObject


def compose(folder):
    a = PdfReader(folder / "region_ARG.pdf").pages[0]
    b = PdfReader(folder / "country_ARG_n_ge_10.pdf").pages[0]
    # Coordinates in PDF points, measured from the plot borders in each panel.
    factor = 189.50 / 153.33
    split = float(a.mediabox.width) * factor + 2.0
    height = 329.66 + 29.0
    width = split + float(b.mediabox.width)
    writer = PdfWriter()
    writer.pdf_header = "%PDF-1.5"
    page = writer.add_blank_page(width=width, height=height)
    page.merge_transformed_page(a, Transformation().scale(factor).translate(
        ty=329.66 - 236.06 * factor))
    page.merge_translated_page(b, split, 0)
    font = DictionaryObject({
        NameObject("/Type"): NameObject("/Font"),
        NameObject("/Subtype"): NameObject("/Type1"),
        NameObject("/BaseFont"): NameObject("/Helvetica-Bold"),
    })
    page["/Resources"]["/Font"][NameObject("/PanelTag")] = font
    labels = "".join(
        f"BT /PanelTag 24 Tf 0 g 1 0 0 1 {x:.6f} {height - 23:.6f} Tm ({letter}) Tj ET\n"
        for x, letter in [(13, "a"), (split + 9, "b")]
    )
    stream = DecodedStreamObject()
    stream.set_data(page.get_contents().get_data() + b"\n" + labels.encode("ascii"))
    page.replace_contents(stream)
    page.compress_content_streams()
    writer.add_metadata({"/Title": "Extended Data Fig. 1"})
    writer.write(folder / "Extended_Data_Fig1_ab.pdf")


if __name__ == "__main__":
    compose(Path(__file__).resolve().parent)
