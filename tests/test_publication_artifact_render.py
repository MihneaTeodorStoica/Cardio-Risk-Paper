# SPDX-License-Identifier: MIT
import hashlib
import json
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET
from zipfile import ZipFile
import zlib

from paper import render as renderer


MANUSCRIPT = """---
title: Fixture for verified rendering
author: Ada Example
lang: en
---

# Abstract {.unnumbered}

An invented example, not study evidence.

# Results

The fixture cites [@example].

<!-- result: summary.md -->

<!-- result: clinical-v3/summary.md -->

![First comparison](tables/clinical-v3/comparison.svg)

![Second comparison](tables/public-synthetic/comparison.svg)
"""

BIBLIOGRAPHY = """@article{example,
  author={Example, Ada},
  title={Bibliography for the rendering fixture},
  journal={Fixture Journal},
  year={2026}
}
"""

FRAGMENTS = {
    "clinical-v2": "The first fixture reports 7 rows.",
    "clinical-v3": "The second fixture reports 11 rows.",
    "public-synthetic": "The third fixture reports 13 rows.",
}
SVG = ('<svg xmlns="http://www.w3.org/2000/svg" width="32" height="24" viewBox="0 0 32 24">'
       '<rect width="32" height="24" fill="{}"/></svg>')
FIGURES = {"clinical-v3": (40, 100, 160), "public-synthetic": (150, 70, 60)}


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _png(rgb: tuple[int, int, int]) -> bytes:
    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data))

    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", 32, 24, 8, 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress((b"\0" + bytes(rgb) * 32) * 24)) + chunk(b"IEND", b""))


class PublicationRenderer(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(TemporaryDirectory()))
        self.source = root / "paper"
        self.source.mkdir()
        self.build = root / "build"
        self.manuscript = self.source / "manuscript.md"
        self.manuscript.write_text(MANUSCRIPT, encoding="utf-8")
        (self.source / "references.bib").write_text(BIBLIOGRAPHY, encoding="utf-8")
        shutil.copyfile(Path(renderer.__file__).with_name("layout.typ"), self.source / "layout.typ")
        for namespace, text in FRAGMENTS.items():
            folder = self.source / "tables" / namespace
            folder.mkdir(parents=True)
            fragment = folder / "summary.md"
            fragment.write_text(text + "\n", encoding="utf-8")
            if namespace in FIGURES:
                rgb = FIGURES[namespace]
                (folder / "comparison.svg").write_text(SVG.format("#%02x%02x%02x" % rgb), encoding="utf-8")
                (folder / "comparison.png").write_bytes(_png(rgb))
            self.write_receipt(folder)

    def write_receipt(self, folder):
        manifest = {
            "fragments": {path.name: _digest(path) for path in folder.glob("*.md")},
            "figures": {path.relative_to(self.source).as_posix(): _digest(path)
                        for path in folder.glob("comparison.*")},
        }
        (folder / "table_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    def test_expands_original_v2_and_explicit_v3_and_public_synthetic(self):
        self.manuscript.write_text(MANUSCRIPT + "\n<!-- result: public-synthetic/summary.md -->\n", encoding="utf-8")
        expanded, hashes, _ = renderer._expand(self.manuscript)
        for namespace, text in FRAGMENTS.items():
            with self.subTest(namespace=namespace):
                self.assertIn(text, expanded)
                fragment = f"tables/{namespace}/summary.md"
                self.assertEqual(hashes[fragment], _digest(self.source / fragment))

    def test_stale_and_missing_named_fragments_are_rejected(self):
        self.manuscript.write_text(MANUSCRIPT + "\n<!-- result: public-synthetic/summary.md -->\n", encoding="utf-8")
        fragment = self.source / "tables/public-synthetic/summary.md"
        fragment.write_text("Different values, same name.\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "fragment differs from its report receipt"):
            renderer._expand(self.manuscript)
        fragment.unlink()
        with self.assertRaisesRegex(FileNotFoundError, "Missing result fragment"):
            renderer._expand(self.manuscript)

    def test_default_docx_contains_cited_results_and_both_verified_pngs(self):
        runner = self.source / "render.py"
        shutil.copyfile(renderer.__file__, runner)
        existing = set(self.source.iterdir())
        subprocess.run([sys.executable, str(runner), "--format", "docx"], check=True,
                       capture_output=True, text=True)
        output = self.source / "manuscript.docx"
        manifest_path = self.source / "manuscript_docx_render_manifest.json"
        self.assertEqual(set(self.source.iterdir()) - existing, {output, manifest_path})
        with ZipFile(output) as archive:
            body = ET.fromstring(archive.read("word/document.xml"))
            text = " ".join(body.itertext())
            self.assertIn(FRAGMENTS["clinical-v2"], text)
            self.assertIn(FRAGMENTS["clinical-v3"], text)
            self.assertIn("(Example 2026)", text)
            self.assertIn("bibliography for the rendering fixture", text.casefold())
            embedded = [archive.read(name) for name in archive.namelist() if name.startswith("word/media/")]
            self.assertCountEqual(embedded, [_png(rgb) for rgb in FIGURES.values()])
        hashes = json.loads(manifest_path.read_bytes())["sources_and_outputs_sha256"]
        for namespace in FIGURES:
            for name in ("table_manifest.json", "comparison.svg", "comparison.png"):
                key = f"tables/{namespace}/{name}"
                self.assertEqual(hashes[key], _digest(self.source / key))

    def test_stale_and_missing_docx_figure_variants_are_rejected(self):
        output = self.build / "fixture.docx"
        for suffix in ("svg", "png"):
            with self.subTest(suffix=suffix):
                figure = self.source / f"tables/public-synthetic/comparison.{suffix}"
                original = figure.read_bytes()
                figure.write_bytes(original + b"\n")
                with self.assertRaisesRegex(ValueError, rf"not bound.*comparison\.{suffix}"):
                    renderer.render(self.manuscript, output, format="docx")
                figure.unlink()
                with self.assertRaisesRegex(FileNotFoundError, rf"Missing figure: .*comparison\.{suffix}"):
                    renderer.render(self.manuscript, output, format="docx")
                figure.write_bytes(original)
                self.assertEqual(list(self.build.iterdir()), [])

    def test_figure_has_to_stay_in_its_own_namespace(self):
        self.manuscript.write_text(MANUSCRIPT.replace("tables/clinical-v3/comparison.svg",
                                                     "tables/public-synthetic/../clinical-v3/comparison.svg"),
                                   encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Expected a local relative figure"):
            renderer.render(self.manuscript, self.build / "fixture.docx", format="docx")

    def test_figure_key_from_another_namespaces_manifest_is_rejected(self):
        forged = "tables/public-synthetic/comparison.svg"
        receipt = self.source / "tables/clinical-v3/table_manifest.json"
        manifest = json.loads(receipt.read_bytes())
        manifest["figures"][forged] = _digest(self.source / forged)
        receipt.write_text(json.dumps(manifest), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Figure receipt is outside its result namespace"):
            renderer.render(self.manuscript, self.build / "fixture.docx", format="docx")

    def test_typst_renders_with_verified_svgs_from_fixture(self):
        output = self.build / "fixture.pdf"
        renderer.render(self.manuscript, output)
        self.assertTrue(output.read_bytes().startswith(b"%PDF-"))
        actual = [path.read_bytes() for path in (self.build / "fixture_figures").glob("*.svg")]
        expected = [(self.source / "tables" / name / "comparison.svg").read_bytes() for name in FIGURES]
        self.assertCountEqual(actual, expected)
        if shutil.which("pdffonts"):
            fonts = subprocess.check_output(["pdffonts", str(output)], text=True)
            self.assertRegex(fonts, r"(?m)^\w+\+DejaVuSerif\S*\s+.*\s+yes\s+yes\s+yes\s+")

    def test_arxiv_archive_uses_verified_pdf_siblings(self):
        try:
            renderer._tex_environment()
        except RuntimeError as error:
            self.skipTest(str(error))
        import typst

        figure_source = self.source / "figure.typ"
        for namespace, rgb in FIGURES.items():
            folder = self.source / "tables" / namespace
            figure_source.write_text('#rect(width: 32pt, height: 24pt, fill: rgb("#%02x%02x%02x"))' % rgb,
                                     encoding="utf-8")
            typst.compile(str(figure_source), output=str(folder / "comparison.pdf"))
            self.write_receipt(folder)
        output = self.build / "fixture.pdf"
        renderer.render(self.manuscript, output, format="arxiv")
        self.assertTrue(output.read_bytes().startswith(b"%PDF-"))
        with tarfile.open(self.build / "fixture_source.tar.gz", "r:gz") as archive:
            embedded = [archive.extractfile(item).read() for item in archive if item.name.startswith("figures/")]
            expected = [(self.source / "tables" / name / "comparison.pdf").read_bytes() for name in FIGURES]
            self.assertCountEqual(embedded, expected)
