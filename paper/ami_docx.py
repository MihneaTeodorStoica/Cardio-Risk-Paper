# SPDX-License-Identifier: MIT
"""Build the Original Research DOCX with the official AMI Word template."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from xml.dom import Node, minidom
from zipfile import ZipFile

from paper.render import _sha256, render


W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
DRAFT_MARKER = "Protocol draft — no confirmatory results"
DOCUMENT = "word/document.xml"
STYLES = "word/styles.xml"
STYLE_MAP = {
    "Title": "MTitel",
    "Subtitle": "Maddress",
    "Author": "Mauthor",
    "Heading1": "MHeading1",
    "Heading2": "MHeading2",
    "Bibliography": "MDPI71References",
}
TEMPLATE_STYLES = set(STYLE_MAP.values()) | {"MText", "Mreceived", "MTablecaption"}


def _children(node, name):
    return [child for child in node.childNodes if child.namespaceURI == W and child.localName == name]


def _prop(node, name, *, first=False, before=()):
    if matches := _children(node, name):
        return matches[0]
    prop = node.ownerDocument.createElementNS(W, f"w:{name}")
    anchor = node.firstChild if first else next(
        (child for child in node.childNodes if child.namespaceURI == W and child.localName in before), None,
    )
    node.insertBefore(prop, anchor)
    return prop


def _attrs(node, **attrs):
    for key, value in attrs.items():
        node.setAttributeNS(W, f"w:{key}", value)


def _text(paragraph):
    return "".join(text.data for run in paragraph.getElementsByTagNameNS(W, "t")
                   for text in run.childNodes if text.nodeType == Node.TEXT_NODE)


def _style(paragraph):
    for props in _children(paragraph, "pPr"):
        for style in _children(props, "pStyle"):
            return style.getAttributeNS(W, "val")
    return ""


def _apply_style(paragraph, style):
    props = _prop(paragraph, "pPr", first=True)
    _attrs(_prop(props, "pStyle", first=True), val=style)
    return props


def _article_type(document, *, second_page=False):
    paragraph = document.createElementNS(W, "w:p")
    props = _apply_style(paragraph, "Maddress")
    if second_page:
        _prop(props, "pageBreakBefore")
    run = _prop(paragraph, "r")
    run_props = _prop(run, "rPr")
    _prop(run_props, "b")
    _prop(run_props, "i")
    _prop(run, "t").appendChild(document.createTextNode("Original Research"))
    return paragraph


def _styling(target, source):
    target_styles = target.documentElement
    matched = set()
    for entry in _children(source.documentElement, "style"):
        style_id = entry.getAttributeNS(W, "styleId")
        if style_id not in TEMPLATE_STYLES:
            continue
        matched.add(style_id)
        style = target.importNode(entry, deep=True)
        ppr = _prop(style, "pPr")
        rpr = _prop(style, "rPr")
        font = "Palatino Linotype" if style_id == "MDPI71References" else "Garamond"
        _attrs(_prop(rpr, "rFonts", first=True), ascii=font, hAnsi=font, cs=font, eastAsia=font)
        if style_id == "MDPI71References":
            _attrs(_prop(ppr, "jc"), val="left")
        if style_id in {"MHeading1", "MHeading2", "MTitel", "MTablecaption", "Mreceived"}:
            _prop(ppr, "keepNext", first=True)
        if style_id in {"MHeading1", "MHeading2", "MTitel"}:
            _prop(rpr, "b", before=("color", "sz", "szCs", "lang"))
        if style_id in {"MHeading1", "MHeading2"}:
            _attrs(_prop(ppr, "outlineLvl"), val="0" if style_id == "MHeading1" else "1")
        if style_id not in {"MTitel", "MDPI71References"}:
            size = "22" if style_id in {"Maddress", "Mreceived", "Mauthor"} else "20"
            _attrs(_prop(rpr, "sz", before=("szCs", "lang")), val=size)
        target_styles.appendChild(style)
    if missing := TEMPLATE_STYLES - matched:
        raise ValueError(f"Not the AMI template: missing Word styles {', '.join(sorted(missing))}")


def _layout(document, source, *, draft: bool = False):
    body, = _children(document.documentElement, "body")
    paragraphs = _children(body, "p")
    title, = (p for p in paragraphs if _style(p) == "Title")
    authors = [p for p in paragraphs if _style(p) == "Author"]
    addresses = [p for p in paragraphs if _style(p) == "Subtitle"]
    if not authors or not addresses or any(not _text(p).strip() for p in [title, *authors, *addresses]):
        raise ValueError("The AMI title page needs a title, author and subtitle")
    headings = [(i, _text(p)) for i, p in enumerate(paragraphs) if _style(p) == "Heading1"]
    indices = [i for i, name in headings if name == "Abstract"]
    marked = any(_text(p) == DRAFT_MARKER for p in addresses)
    if marked != draft:
        raise ValueError("The protocol draft marker and --draft must occur together")
    body.insertBefore(_article_type(document), title)
    for author in authors:
        body.insertBefore(author, addresses[0])
    abstract = summary = keywords = None
    if draft:
        forbidden = {"Abstract", "Results", "Discussion", "Conclusion", "Conclusions"}
        if (len(addresses) != 1 or any(name in forbidden for _, name in headings)
                or any(_text(p).startswith("Keywords:") for p in paragraphs)):
            raise ValueError("Draft mode is only for the marked pre-results protocol")
    else:
        if len(indices) != 1 or indices[0]+2 >= len(paragraphs):
            raise ValueError("The final AMI manuscript requires one Abstract")
        abstract, summary, keywords = paragraphs[indices[0]:indices[0]+3]
        text = _text(summary).strip()
        if (not _text(keywords).startswith("Keywords:") or not text
                or not re.fullmatch(r"Aim:.+Materials and Methods:.+Results:.+Conclusions:.+", text, re.S)):
            raise ValueError("The AMI abstract must be one structured paragraph followed by Keywords")
        terms = _text(keywords).removeprefix("Keywords:").split(";")
        if not 200 <= len(text.split()) <= 250 or len(terms) not in (4, 5) or not all(k.strip() for k in terms):
            raise ValueError("Expected 200–250 abstract words and 4–5 semicolon-separated keywords")
        body.insertBefore(_article_type(document, second_page=True), abstract)
        body.insertBefore(title.cloneNode(deep=True), abstract)
    for table in body.getElementsByTagNameNS(W, "tbl"):
        for index, row in enumerate(_children(table, "tr")):
            props = _prop(row, "trPr", before=("tc",))
            _attrs(_prop(props, "cantSplit", before=("trHeight", "tblHeader")), val="1")
            if index == 0:
                _attrs(_prop(props, "tblHeader"), val="1")
    cell_paragraphs = {p for cell in body.getElementsByTagNameNS(W, "tc") for p in _children(cell, "p")}
    figure_count = 0
    for paragraph in body.getElementsByTagNameNS(W, "p"):
        original = _style(paragraph)
        if paragraph in cell_paragraphs:
            props = _apply_style(paragraph, "MText")
            _attrs(_prop(props, "spacing", before=("ind", "jc")), before="0", after="0", line="240", lineRule="auto")
            _attrs(_prop(props, "ind", before=("jc",)), firstLine="0")
        elif paragraph is abstract or paragraph is keywords:
            _apply_style(paragraph, "Mreceived")
            if paragraph is abstract:
                for run in _children(paragraph, "r"):
                    _prop(_prop(run, "rPr", first=True), "b", before=("color", "sz", "lang"))
        elif paragraph is summary:
            props = _apply_style(paragraph, "MText")
            _attrs(_prop(props, "spacing"), line="276", lineRule="auto")
            _attrs(_prop(props, "ind"), firstLine="0")
        elif original == "CaptionedFigure":
            props = _apply_style(paragraph, "CaptionedFigure")
            _prop(props, "keepNext", before=("spacing", "ind", "jc"))
            _attrs(_prop(props, "jc"), val="center")
        elif original == "ImageCaption":
            figure_count += 1
            props = _apply_style(paragraph, "MTablecaption")
            _attrs(_prop(props, "keepNext", before=("spacing", "ind", "jc")), val="0")
            _prop(props, "keepLines", before=("spacing", "ind", "jc"))
            if not re.match(r"Figure \d+[.:] ", _text(paragraph)):
                first = paragraph.getElementsByTagNameNS(W, "t")[0]
                first.insertBefore(document.createTextNode(f"Figure {figure_count}. "), first.firstChild)
        elif original in STYLE_MAP:
            _apply_style(paragraph, STYLE_MAP[original])
        elif not original or original in {"BodyText", "FirstParagraph", "Compact"}:
            caption = re.match(r"(?:Table|Figure) S?\d+\. ", _text(paragraph))
            _apply_style(paragraph, "MTablecaption" if caption else "MText")

    template_section = source.getElementsByTagNameNS(W, "sectPr")[-1]
    section, = _children(body, "sectPr")
    body.removeChild(section)
    section = document.createElementNS(W, "w:sectPr")
    for prop in ("pgSz", "pgMar", "cols"):
        node, = _children(template_section, prop)
        section.appendChild(document.importNode(node, deep=True))
    body.appendChild(section)


def build(template: Path, output: Path, source: Path, *, draft: bool = False) -> None:
    if output.suffix.lower() != ".docx":
        raise ValueError("Output must be a DOCX path")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".ami-", dir=output.parent) as scratch:
        stage = Path(scratch) / output.name
        render(source, stage, format="docx")
        product = stage.with_suffix(".journal.docx")
        with ZipFile(template) as reference, ZipFile(stage) as manuscript:
            document = minidom.parseString(manuscript.read(DOCUMENT))
            styles = minidom.parseString(manuscript.read(STYLES))
            _layout(document, minidom.parseString(reference.read(DOCUMENT)), draft=draft)
            _styling(styles, minidom.parseString(reference.read(STYLES)))
            changed_parts = {DOCUMENT: document.toxml(encoding="utf-8"), STYLES: styles.toxml(encoding="utf-8")}
            with ZipFile(product, "w") as journal:
                for part in manuscript.infolist():
                    journal.writestr(part, changed_parts[part.filename] if part.filename in changed_parts
                                     else manuscript.read(part))
        manifest = json.loads(stage.with_name(stage.stem + "_docx_render_manifest.json").read_bytes())
        manifest["format"] = "ami-docx"
        manifest["draft"] = draft
        manifest["sources_and_outputs_sha256"].update({
            "template/" + template.name: _sha256(template),
            Path(__file__).name: _sha256(Path(__file__)),
            "render.py": _sha256(Path(__file__).with_name("render.py")),
            output.name: _sha256(product),
        })
        product.replace(output)
    output.with_name(output.stem + "_render_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                                                      encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template", type=Path, required=True)
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("manuscript.md"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--draft", action="store_true", help="Build only the marked pre-results protocol")
    args = parser.parse_args()
    build(args.template, args.output, args.input, draft=args.draft)
