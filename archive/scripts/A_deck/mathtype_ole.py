"""MathType equations for the python-pptx decks: OMML builders -> MathML -> MathType OLE objects.

The user writes slide equations in MathType (DRAFT_REVIEW_v2 follow-up, 2026-10-05): Office
math sets subscripts at odd sizes, and every earlier deck used MathType. MathType has no API a
plain process can call -- its transform DLL only works inside Word or PowerPoint -- so the
conversion runs **inside Word over COM**, through the MathType template's own macros:

1. Each equation the deck builds (the OMML ``E`` fragments of ``make_geometry_deck``) is turned
   into MathML with Office's ``OMML2MML.XSL``; run styles (italic / upright / bold italic) are
   carried as ``m:sty`` so MathType sees variables, function names and vectors as such.
2. ``convert_pending`` opens Word, initialises the MathType API (``IsDLLVersionOK`` -- calling
   a macro directly skips the guard that normally does this, and the equation then comes back
   empty), inserts MathType's ``BlankEqn.doc`` once per equation and fills it with
   ``MTSetData.SetMTData(shape, mathml)``. The saved .docx holds one ``Equation.DSMT4`` OLE
   object and one WMF preview per equation.
3. Those two files are cached by a hash of the MathML in ``CACHE``; ``add_equation`` puts the
   cached pair on a slide as a native, double-click-editable MathType object.

Only display equations go through here. Symbols inside running text stay text: an OLE object
cannot sit inside a line of text in PowerPoint.

Run on Windows with Word, MathType 7 and pywin32. Word is visible while it converts (MathType
activates each equation); nothing else on screen is touched.
"""

# The OLE frame template is one XML string per line so it reads as PowerPoint writes it.
# ruff: noqa: E501

from __future__ import annotations

import copy
import hashlib
import io
import json
import re
import shutil
import tempfile
import time
import zipfile
from pathlib import Path

from lxml import etree
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.opc.package import Part
from pptx.opc.packuri import PackURI
from pptx.util import Emu, Inches

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "docs" / "decks" / "swing_bush_work" / "mathtype"
XSL = Path(r"C:\Program Files\Microsoft Office\root\Office16\OMML2MML.XSL")
MATHTYPE_DIR = Path(r"C:\Program Files (x86)\MathType")
M_NS = "http://schemas.openxmlformats.org/officeDocument/2006/math"
A_NS = "http://schemas.openxmlformats.org/drawingml/2006/main"
MML_NS = "http://www.w3.org/1998/Math/MathML"
#: MathType's default equation size; objects are scaled from it to the size the slide asked for.
MT_BASE_PT = 12.0

_transform = None


# ---- OMML -> MathML -----------------------------------------------------------------------------


def _styled(els) -> etree._Element:
    """Wrap OMML fragments in m:oMath, replacing the deck's m:nor + a:rPr styling by m:sty."""

    omath = etree.Element(f"{{{M_NS}}}oMath", nsmap={"m": M_NS})
    for el in els:
        omath.append(copy.deepcopy(el))
    for r in omath.iter(f"{{{M_NS}}}r"):
        a = r.find(f"{{{A_NS}}}rPr")
        italic = a is not None and a.get("i") == "1"
        bold = a is not None and a.get("b") == "1"
        if a is not None:
            r.remove(a)
        mrpr = r.find(f"{{{M_NS}}}rPr")
        if mrpr is None:
            mrpr = etree.Element(f"{{{M_NS}}}rPr")
            r.insert(0, mrpr)
        for child in list(mrpr):
            mrpr.remove(child)
        sty = {(False, False): "p", (True, False): "i", (False, True): "b", (True, True): "bi"}
        etree.SubElement(mrpr, f"{{{M_NS}}}sty").set(f"{{{M_NS}}}val", sty[(italic, bold)])
    return omath


def mathml(els) -> str:
    """MathML string for one equation (a list of OMML elements)."""

    global _transform
    if _transform is None:
        _transform = etree.XSLT(etree.parse(str(XSL)))
    doc = _transform(_styled(els))
    root = doc.getroot()
    # spaces the deck put in runs for the OMML layout (" = ") are MathType's job
    for t in list(
        root.iter(f"{{{MML_NS}}}mo", f"{{{MML_NS}}}mi", f"{{{MML_NS}}}mn", f"{{{MML_NS}}}mtext")
    ):
        if t.text is not None and not t.text.strip() and len(t) == 0:
            t.getparent().remove(t)
        elif t.text:
            # MathType reads a double dot as an embellishment only as combining U+0308 over a
            # bare token; U+00A8 becomes an \overset template (TeX round trip, 2026-10-05)
            t.text = t.text.strip().replace("¨", "̈")
    # an accent base wrapped in a one-child mrow becomes a template in MathType, not an
    # embellishment: unwrap it
    for mover in root.iter(f"{{{MML_NS}}}mover"):
        base = mover[0]
        if base.tag == f"{{{MML_NS}}}mrow" and len(base) == 1:
            mover.replace(base, base[0])
    etree.cleanup_namespaces(root)
    text = etree.tostring(root, encoding="unicode")
    text = re.sub(r'\s+xmlns:(mml|m)="[^"]+"', "", text).replace("mml:", "")
    return text.replace("<math", f'<math xmlns="{MML_NS}"', 1)


def key_of(mml: str) -> str:
    return hashlib.sha1(mml.encode("utf-8")).hexdigest()[:16]


# ---- cache --------------------------------------------------------------------------------------


def _index() -> dict:
    path = CACHE / "index.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def _save_index(index: dict) -> None:
    CACHE.mkdir(parents=True, exist_ok=True)
    (CACHE / "index.json").write_text(
        json.dumps(index, indent=1, ensure_ascii=False), encoding="utf-8"
    )


def cached(mml: str) -> dict | None:
    entry = _index().get(key_of(mml))
    if entry and (CACHE / entry["bin"]).exists() and (CACHE / entry["wmf"]).exists():
        return entry
    return None


# ---- Word / MathType conversion -----------------------------------------------------------------

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"


def convert_pending(mmls: list[str]) -> int:
    """Create MathType objects for every MathML string not yet cached. Returns how many."""

    todo = []
    for m in mmls:
        if cached(m) is None and m not in todo:
            todo.append(m)
    if not todo:
        return 0
    import win32com.client  # noqa: PLC0415 -- Windows-only, needed only when converting

    word = win32com.client.DispatchEx("Word.Application")
    word.Visible = True
    word.DisplayAlerts = 0
    sizes = []
    # Not tempfile.mkdtemp: since Python 3.12.4 its 0o700 mode becomes an owner-only ACL on
    # Windows, and Word (a separate COM process) then cannot save into it ("cannot create").
    tmp = Path(tempfile.gettempdir()) / f"mathtype_{time.time_ns()}"
    tmp.mkdir(parents=True)
    out = tmp / "equations.docx"
    try:
        word.Run("SetDLLPath")
        if not word.Run("IsDLLVersionOK"):
            raise RuntimeError("MathType API did not initialise in Word")
        doc = word.Documents.Add()
        blank = str(MATHTYPE_DIR / "Office Support" / "BlankEqn.doc")
        for k, m in enumerate(todo):
            end = doc.Content
            end.Collapse(0)  # wdCollapseEnd
            if k:
                end.InsertParagraphAfter()
                end = doc.Content
                end.Collapse(0)
            end.InsertFile(blank, "MTBlankEqn")
            if doc.Bookmarks.Exists("MTBlankEqn"):
                doc.Bookmarks("MTBlankEqn").Delete()
            shape = doc.InlineShapes(doc.InlineShapes.Count)
            ok = word.Run("MTSetData.SetMTData", shape, m)
            if not ok:
                raise RuntimeError(f"MathType rejected equation {k}: {m[:120]}")
            shape = doc.InlineShapes(doc.InlineShapes.Count)
            sizes.append((shape.Width, shape.Height))
        if doc.InlineShapes.Count != len(todo):
            raise RuntimeError(
                f"expected {len(todo)} equations, Word holds {doc.InlineShapes.Count}"
            )
        doc.SaveAs2(str(out), 16)
        doc.Close(0)
    finally:
        word.Quit(0)
        time.sleep(0.5)

    # pair each OLE object with its WMF preview, in document order
    z = zipfile.ZipFile(out)
    rels = etree.fromstring(z.read("word/_rels/document.xml.rels"))
    target = {r.get("Id"): r.get("Target") for r in rels}
    body = z.read("word/document.xml").decode("utf-8")
    pairs = []
    for obj in re.finditer(r"<w:object\b.*?</w:object>", body, re.S):
        xml = obj.group(0)
        img = re.search(r'<v:imagedata[^>]*r:id="(rId\d+)"', xml).group(1)
        ole = re.search(r'<o:OLEObject[^>]*r:id="(rId\d+)"', xml).group(1)
        pairs.append(("word/" + target[ole], "word/" + target[img]))
    if len(pairs) != len(todo):
        raise RuntimeError(f"found {len(pairs)} OLE objects for {len(todo)} equations")
    index = _index()
    CACHE.mkdir(parents=True, exist_ok=True)
    for m, (ole, img), (w_pt, h_pt) in zip(todo, pairs, sizes, strict=True):
        key = key_of(m)
        (CACHE / f"{key}.bin").write_bytes(z.read(ole))
        (CACHE / f"{key}.wmf").write_bytes(z.read(img))
        index[key] = {
            "bin": f"{key}.bin",
            "wmf": f"{key}.wmf",
            "w_pt": w_pt,
            "h_pt": h_pt,
            "mathml": m,
        }
    z.close()
    _save_index(index)
    shutil.rmtree(tmp, ignore_errors=True)
    return len(todo)


# ---- slide placement ----------------------------------------------------------------------------

P_NS = "http://schemas.openxmlformats.org/presentationml/2006/main"
_FRAME = (
    '<p:graphicFrame xmlns:p="{p}" xmlns:a="{a}" xmlns:r="{r}">'
    '<p:nvGraphicFramePr><p:cNvPr id="{id}" name="{name}"/>'
    '<p:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect="1"/></p:cNvGraphicFramePr><p:nvPr/></p:nvGraphicFramePr>'
    '<p:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{cx}" cy="{cy}"/></p:xfrm>'
    '<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/presentationml/2006/ole">'
    '<p:oleObj name="Equation" r:id="{ole}" imgW="{iw}" imgH="{ih}" progId="Equation.DSMT4"><p:embed/>'
    '<p:pic><p:nvPicPr><p:cNvPr id="{id2}" name="{name} 미리보기"/><p:cNvPicPr/><p:nvPr/></p:nvPicPr>'
    '<p:blipFill><a:blip r:embed="{img}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>'
    '<p:spPr><a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>'
    '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic></p:oleObj>'
    "</a:graphicData></a:graphic></p:graphicFrame>"
)


def _add_part(slide, pattern: str, content_type: str, blob: bytes, reltype: str) -> str:
    package = slide.part.package
    partname = package.next_partname(pattern)
    part = Part(PackURI(partname), content_type, package, blob)
    return slide.part.relate_to(part, reltype)


def add_equation(
    slide, entry: dict, x_in: float, y_in: float, size_pt: float, name: str = "수식"
) -> tuple[float, float]:
    """Place a cached MathType equation with its top-left at (x, y) inches. Returns (w, h) inches."""

    scale = size_pt / MT_BASE_PT
    w_in = entry["w_pt"] * scale / 72.0
    h_in = entry["h_pt"] * scale / 72.0
    ole = _add_part(
        slide,
        "/ppt/embeddings/oleObject%d.bin",
        "application/vnd.openxmlformats-officedocument.oleObject",
        (CACHE / entry["bin"]).read_bytes(),
        RT.OLE_OBJECT,
    )
    img = _add_part(
        slide,
        "/ppt/media/image%d.wmf",
        "image/x-wmf",
        (CACHE / entry["wmf"]).read_bytes(),
        RT.IMAGE,
    )
    tree = slide.shapes._spTree
    next_id = max([int(e.get("id")) for e in tree.iter(f"{{{P_NS}}}cNvPr")] + [1]) + 1
    xml = _FRAME.format(
        p=P_NS,
        a=A_NS,
        r=R_NS,
        id=next_id,
        id2=next_id + 1,
        name=name,
        x=int(Inches(x_in)),
        y=int(Inches(y_in)),
        cx=int(Inches(w_in)),
        cy=int(Inches(h_in)),
        iw=int(Emu(int(entry["w_pt"] * 12700))),
        ih=int(Emu(int(entry["h_pt"] * 12700))),
        ole=ole,
        img=img,
    )
    tree.append(etree.fromstring(xml))
    return w_in, h_in


def wmf_png(entry: dict, out: Path, dpi: int = 200) -> Path:
    """Render the cached WMF preview to PNG (Windows GDI via Pillow) -- QA only."""

    from PIL import Image  # noqa: PLC0415

    im = Image.open(io.BytesIO((CACHE / entry["wmf"]).read_bytes()))
    im.load(dpi=dpi)
    im.save(out)
    return out


def prune(keep: set[str]) -> int:
    """Drop cached equations the deck no longer uses. Returns how many were removed."""

    index = _index()
    gone = [k for k in index if k not in keep]
    for k in gone:
        for name in (index[k]["bin"], index[k]["wmf"]):
            (CACHE / name).unlink(missing_ok=True)
        del index[k]
    if gone:
        _save_index(index)
    return len(gone)
