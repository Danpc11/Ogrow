"""One look for the Word files: Arial, black, and landscape where tables need it.

pandoc writes headings in a theme colour and a theme font. A journal's
submission system, and most readers, want plain black text in one common face,
so after pandoc has written a file every style and every run in it is set to
Arial and to black. Equations keep the mathematics font Word gives them.

Needs python-docx. Without it the file pandoc wrote is left as it is, and the
caller is told.
"""


def house_style(path, landscape=False, table_pt=None, font="Arial"):
    """Restyle the .docx at `path` in place. Returns one line saying what was done."""
    try:
        from docx import Document
        from docx.enum.section import WD_ORIENT
        from docx.oxml import OxmlElement
        from docx.oxml.ns import qn
        from docx.shared import Inches, Pt
    except ImportError:
        return (f"left {path.name} as pandoc wrote it: `pip install python-docx` and run "
                f"again for {font}, black text" + (" and landscape pages" if landscape else ""))

    def plain(rpr):
        fonts = rpr.find(qn("w:rFonts"))
        if fonts is None:
            fonts = OxmlElement("w:rFonts")
            rpr.insert(0, fonts)
        for a in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme"):
            fonts.attrib.pop(qn(a), None)
        for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
            fonts.set(qn(a), font)
        colour = rpr.find(qn("w:color"))
        if colour is None:
            colour = OxmlElement("w:color")
            rpr.append(colour)
        for a in ("w:themeColor", "w:themeTint", "w:themeShade"):
            colour.attrib.pop(qn(a), None)
        colour.set(qn("w:val"), "000000")

    def rpr_of(el, tag="w:rPr"):
        r = el.find(qn(tag))
        if r is None:
            r = OxmlElement(tag)
            el.insert(0, r) if tag == "w:rPr" and el.tag == qn("w:r") else el.append(r)
        return r

    d = Document(str(path))
    styles = d.styles.element
    defaults = styles.find(qn("w:docDefaults"))
    if defaults is not None:
        rd = defaults.find(qn("w:rPrDefault"))
        if rd is not None:
            plain(rpr_of(rd))
    for st in styles.findall(qn("w:style")):
        plain(rpr_of(st))
    for r in d.element.body.iter(qn("w:r")):
        rp = r.find(qn("w:rPr"))
        if rp is not None and (rp.find(qn("w:rFonts")) is not None or rp.find(qn("w:color")) is not None):
            plain(rp)
    if landscape:
        for sec in d.sections:
            sec.orientation = WD_ORIENT.LANDSCAPE
            sec.page_width, sec.page_height = Inches(11), Inches(8.5)
            for m in ("left_margin", "right_margin", "top_margin", "bottom_margin"):
                setattr(sec, m, Inches(0.7))
    if table_pt:
        for t in d.tables:
            t.autofit = True
            for row in t.rows:
                for c in row.cells:
                    for p in c.paragraphs:
                        p.paragraph_format.space_after = Pt(1)
                        p.paragraph_format.space_before = Pt(1)
                        for r in p.runs:
                            r.font.size = Pt(table_pt)
    d.save(str(path))
    return f"{path.name}: {font}, black" + (", landscape" if landscape else "")
