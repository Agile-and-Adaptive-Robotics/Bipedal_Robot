"""Repair the soft-mask declaration in two OpenSim views, with no pixel edits."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

import numpy as np
try:
    import pymupdf as fitz
except ImportError:
    sys.path.append("D:/Anaconda/Lib/site-packages")
    import pymupdf as fitz

work = Path(__file__).resolve().parent
default = Path.home() / "Dissertation_Handoff/Advisor_Scoring/Dec15_Revision/src/figs/60-sns"
notes = {
    "gait2392_human_models": (
        "(A) The Gait2392 human model in the OpenSim Viewer at its initial pose. "
        "(B) The converted human model in MuJoCo at its saved default pose. "
        "Both oblique views show muscle paths on the trunk and lower limbs."
    ),
    "gait2392_robot_models": (
        "(A) The OpenSim model retains the original muscles on the left and has modified actuator paths on the right. "
        "(B) The MuJoCo model mirrors the modified paths onto the left side. "
        "(C) A constant current drives a motor neuron. Its command passes through a gain map to the right vastus medialis, "
        "and the sensor bus returns the modeled force. A separate graphic in panel D shows the selected routes."
    ),
}

def sha(data):
    return hashlib.sha256(data).hexdigest()

def renderer(source, dest):
    run = subprocess.run(["pdftoppm", "-singlefile", "-r", "144", "-png",
                          str(source), str(dest)], capture_output=True, timeout=20, check=True)
    pix = fitz.Pixmap(str(dest.with_suffix(".png")))
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.height,pix.width,pix.n), run.stderr.decode(errors="replace").strip()

def compare_mask(src, dest):
    """Ensure each stream and every object except the mask dictionary is unchanged."""
    with fitz.open(src) as pdf:
        images = pdf[0].get_images()
        mask, = [entry[1] for entry in images if entry[1]]
        key, val = pdf.xref_get_key(mask, "ColorSpace")
        declaration = pdf.xref_object(int(val.split()[0])) if key == "xref" else val
        if "ICCBased" not in declaration or pdf.xref_get_key(int(declaration.split("ICCBased")[1].split()[0]),"N")[1] != "1":
            raise RuntimeError(f"Unexpected incoming mask color space {declaration}")
        pdf.xref_set_key(mask,"ColorSpace","/DeviceGray")
        pdf.save(dest, no_new_id=True)
    with fitz.open(src) as pdf, fitz.open(dest) as repaired:
        assert pdf.xref_length() == repaired.xref_length()
        assert [x for x in range(1,pdf.xref_length()) if pdf.xref_object(x)!=repaired.xref_object(x)] == [mask]
        assert repaired.xref_get_key(mask,"ColorSpace") == ("name","/DeviceGray")
        for k in pdf.xref_get_keys(mask):
            if k != "ColorSpace":
                assert pdf.xref_get_key(mask,k) == repaired.xref_get_key(mask,k)
        for x in range(1,pdf.xref_length()):
            if pdf.xref_is_stream(x):
                assert pdf.xref_stream_raw(x) == repaired.xref_stream_raw(x)
        assert pdf[0].rect == repaired[0].rect
        matrix = fitz.Matrix(2,2)
        assert pdf[0].get_pixmap(matrix=matrix).samples == repaired[0].get_pixmap(matrix=matrix).samples
        bounds = repaired[0].get_image_rects(images[0][0])[0] * matrix
        print(f"{src.name}   {pdf[0].rect}   Soft mask #{mask} → /DeviceGray")
        print(f"  Input SHA256  {sha(src.read_bytes())}\n  Output SHA256 {sha(dest.read_bytes())}")
        print(f"  Every raw stream preserved. MuPDF before and after agree at 144 dpi.")
        return bounds.irect

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--source",type=Path,default=default,help="Original chapter figures directory")
    p.add_argument("--out",type=Path,default=work)
    args=p.parse_args()
    dst=args.out/"figs/60-sns"
    verify=args.out/"verification"
    dst.mkdir(parents=True,exist_ok=True)
    verify.mkdir(parents=True,exist_ok=True)
    if dst.resolve()==args.source.resolve():
        raise RuntimeError("Choose a separate output folder to preserve the source files")
    print("PyMuPDF",fitz.VersionBind)
    print(subprocess.run(["pdftoppm","-v"], capture_output=True, text=True).stderr.splitlines()[0])
    for name,alt in notes.items():
        src=args.source/(name+".pdf")
        dest=dst/src.name
        rect=compare_mask(src,dest)
        (dst/(name+"_alt.txt")).write_text(alt+"\n",encoding="utf8")
        before,msg=renderer(src,verify/(name+"_before"))
        after,err=renderer(dest,verify/(name+"_after"))
        assert not err,err
        print("  Original Poppler diagnostics:",msg or "none")
        print("  Repaired Poppler diagnostics: none")
        x0,y0,x1,y1=rect
        assert np.sum(after[y0:y1,x0:x1,:3]<200)>5000
        diff=np.any(before!=after,axis=2)
        yy,xx=np.where(diff)
        assert np.all((xx>=x0-2)&(xx<=x1+2)&(yy>=y0-2)&(yy<=y1+2))
        print(f"  Poppler changed {diff.sum()} rendered pixels. Every change is within A.")
        print("  Other panel content, labels, and framing agree.")

if __name__=="__main__":
    main()

