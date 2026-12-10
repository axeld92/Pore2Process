"""Repeat the Fig. 5 pixel readout from the open-access DNB paper. Optional PDF dependencies."""
import argparse
from io import BytesIO
from pathlib import Path

from .run import EVIDENCE, read, sha


def extract(pdf):
    from PIL import Image, ImageChops
    from pypdf import PdfReader
    e = read(EVIDENCE)
    if sha(pdf) != e["pdf_sha256"]:
        raise ValueError("This calibration applies to the archived DNB PDF")
    fig = e["fig5_high"]
    with pdf.open("rb") as f:
        embedded = next(i for i in PdfReader(f).pages[3].images if i.name.split(".")[0]=="Im10")
        im = Image.open(BytesIO(embedded.data)).convert("L")
    if im.size!=(552,470):
        raise ValueError("Unexpected Fig. 5 raster size")
    if im.getpixel((160,200))>128:
        im = ImageChops.invert(im)
    return [next(y for y in range(280,385) if im.getpixel((round(117+(d/10-.5)*96),y))>128)
            for d in range(2,29)]


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf",type=Path)
    result=extract(parser.parse_args().pdf)
    assert result==read(EVIDENCE)["fig5_high"]["top_rows_px"]
    print(result)
