# SPDX-License-Identifier: MIT
from contextlib import redirect_stdout
import csv
import io
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from xml.dom import minidom
from zipfile import ZipFile

from paper import ami_docx as word, audit_figure, bind_tables, render

STYLE = 'nlm-citation-sequence-brackets-year-only-no-issue.csl'
PAPER = Path(word.__file__).parent


def _template(path):
    # Only the XML consumed by the renderer; no official template content is redistributed.
    styles = ''.join(f'<w:style w:type="paragraph" w:styleId="{name}"/>' for name in sorted(word.TEMPLATE_STYLES))
    with ZipFile(path, 'w') as archive:
        archive.writestr(word.STYLES, f'<w:styles xmlns:w="{word.W}">{styles}</w:styles>')
        archive.writestr(word.DOCUMENT, f'<w:document xmlns:w="{word.W}"><w:body><w:sectPr>'
            '<w:pgSz/><w:pgMar/><w:cols/></w:sectPr></w:body></w:document>')


def _source(subtitle, abstract=''):
    return f'''---
title: Invented software comparison
author:
- Ada EXAMPLE
- Bo EXAMPLE
subtitle: '{subtitle}'
lang: en-US
csl: {STYLE}
---

{abstract}

# Introduction

An invented example [@example].

# Materials and Methods

Table 1. Artificial inputs.

| Task | Value |
|:-----|------:|
| Example | 7 |
'''


class Article(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.paper = self.root / 'paper'
        self.paper.mkdir()
        self.source = self.paper / 'manuscript.md'
        self.template = self.root / 'invented.dotx'
        _template(self.template)
        self.output = self.root / 'proof.docx'
        self.enterContext(redirect_stdout(io.StringIO()))
        (self.paper / 'references.bib').write_text('@article{example,author={Example, Ada},title={Test citation},journal={J Test},year={2025}}')
        shutil.copyfile(PAPER / STYLE, self.paper / STYLE)
        self.source.write_text(_source(word.DRAFT_MARKER))

    def _render(self, draft):
        word.build(self.template, self.output, self.source, draft=draft)
        with ZipFile(self.output) as doc:
            body = minidom.parseString(doc.read(word.DOCUMENT)).getElementsByTagNameNS(word.W, 'body')[0]
        manifest = json.loads((self.root / 'proof_render_manifest.json').read_bytes())
        hashes = manifest['sources_and_outputs_sha256']
        self.assertEqual(hashes['template/invented.dotx'], bind_tables.digest(self.template))
        self.assertEqual(hashes['proof.docx'], bind_tables.digest(self.output))
        self.assertEqual(hashes['ami_docx.py'], bind_tables.digest(Path(word.__file__)))
        self.assertEqual(manifest['draft'], draft)
        return body, [word._text(p) for p in word._children(body, 'p')]

    def test_marker_author_order_and_repeatable_header(self):
        body, paragraphs = self._render(True)
        self.assertEqual(paragraphs[:5], ['Original Research', 'Invented software comparison',
                         'Ada EXAMPLE', 'Bo EXAMPLE', word.DRAFT_MARKER])
        self.assertIn('An invented example [1].', paragraphs)
        self.assertNotIn('Abstract', paragraphs)
        self.assertFalse(body.getElementsByTagNameNS(word.W, 'pageBreakBefore'))
        table, = body.getElementsByTagNameNS(word.W, 'tbl')
        rows = word._children(table, 'tr')
        self.assertEqual([len(r.getElementsByTagNameNS(word.W, 'tblHeader')) for r in rows], [1, 0])
        self.assertTrue(all(word._style(p) == 'MText' for p in table.getElementsByTagNameNS(word.W, 'p')))
        with self.assertRaisesRegex(ValueError, 'marker'):
            self._render(False)
        self.source.write_text(_source('Example department'))
        with self.assertRaisesRegex(ValueError, 'marker'):
            self._render(True)
        with self.assertRaisesRegex(ValueError, 'requires one Abstract'):
            self._render(False)

    def test_strict_final_mode_and_multiple_addresses(self):
        paragraph = ('Aim: Test. Materials and Methods: ' + 'example '*193 + 'Results: Example. Conclusions: Example.')
        abstract = '# Abstract {.unnumbered}\n\n'+paragraph+'\n\nKeywords: Test; Example; Figure; Table'
        self.source.write_text(_source('Example department', abstract))
        body, paragraphs = self._render(False)
        self.assertEqual(paragraphs.count('Original Research'), 2)
        self.assertEqual(paragraphs.count('Invented software comparison'), 2)
        self.assertEqual(len(body.getElementsByTagNameNS(word.W, 'pageBreakBefore')), 1)
        self.assertEqual(paragraphs[paragraphs.index('Abstract')+1], paragraph)
        self.source.write_text(_source('Example department', abstract.replace('Results:', '\n\nResults:')))
        with self.assertRaisesRegex(ValueError, 'one structured paragraph'):
            self._render(False)
        self.source.write_text(_source(word.DRAFT_MARKER, abstract))
        with self.assertRaisesRegex(ValueError, 'pre-results'):
            self._render(True)
        # Exercise Word producers that emit a separate subtitle per address.
        def para(style, text):
            return f'<w:p><w:pPr><w:pStyle w:val="{style}"/></w:pPr><w:r><w:t>{text}</w:t></w:r></w:p>'
        content = ''.join(para(s, t) for s, t in [('Title', 'Example'), ('Subtitle', 'First'), ('Subtitle', 'Second'),
                          ('Author', 'A'), ('Author', 'B'), ('Heading1', 'Abstract'), ('BodyText', paragraph),
                          ('BodyText', 'Keywords: A; B; C; D')])
        xml = minidom.parseString(f'<w:document xmlns:w="{word.W}"><w:body>{content}<w:sectPr/></w:body></w:document>')
        with ZipFile(self.template) as doc:
            word._layout(xml, minidom.parseString(doc.read(word.DOCUMENT)))
        self.assertEqual([word._text(p) for p in xml.getElementsByTagNameNS(word.W, 'p')][2:6], ['A', 'B', 'First', 'Second'])

    def test_namespace_missing_altered_and_preservation(self):
        base = self.paper / 'tables'
        for ns in bind_tables.NAMESPACES:
            (base / ns).mkdir(parents=True)
            (base / ns / 'table_manifest.json').write_bytes(b'frozen')
        audit = base / 'audit-v1'
        audit.mkdir()
        with (audit / 'figure.csv').open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(('panel', 'arm', 'center_pp', 'n', 'p10', 'median', 'p90'))
            for panel in ('broad', 'near'):
                for arm in ('implementation', 'rounded', 'independent', 'shared_update'):
                    for i in range(10):
                        writer.writerow((panel, arm, -.225+.05*i, 3, -.01, 0, .01))
        audit_figure.draw(audit)
        fragment = audit / 'table1.md'
        fragment.write_text('Invented numerical example.\n\n![](tables/audit-v1/distance.svg)\n')
        bind_tables.bind_namespace(self.root, 'audit-v1')
        for ns in bind_tables.NAMESPACES:
            self.assertEqual((base / ns / 'table_manifest.json').read_bytes(), b'frozen')
        self.source.write_text(_source(word.DRAFT_MARKER) + '\n<!-- result: audit-v1/table1.md -->\n')
        _, paragraphs = self._render(True)
        self.assertIn('Invented numerical example.', paragraphs)
        with ZipFile(self.output) as doc:
            self.assertIn((audit / 'distance.png').read_bytes(), [doc.read(k) for k in doc.namelist() if k.startswith('word/media/')])
        for path in (fragment, audit / 'distance.svg', audit / 'distance.png', audit / 'distance.pdf'):
            def check():
                if path.suffix == '.pdf':
                    _, hashes, figures = render._expand(self.source)
                    render._stage_figures({'t': 'Image', 'c': [[], [], ['tables/audit-v1/distance.svg', '']]},
                        self.paper, self.root, Path('figures'), format='arxiv', hashes=hashes, report_figures=figures)
                else:
                    self._render(True)
            saved = path.read_bytes()
            path.write_bytes(saved+b'changed')
            with self.assertRaisesRegex(ValueError, 'differs from|not bound'):
                check()
            path.unlink()
            with self.assertRaisesRegex(FileNotFoundError, 'Missing'):
                check()
            path.write_bytes(saved)

    def test_development_figure_cannot_outlive_its_input_or_data(self):
        folder = self.paper / 'tables/audit-development'
        folder.mkdir(parents=True)
        for key in ('threshold_figure.py', 'build_displays.py', 'requirements.lock'):
            (self.paper / key).write_bytes((PAPER / key).read_bytes())
        dev = self.root / 'experiments/audit/development'
        dev.mkdir(parents=True)
        for key in ('esc-cell-bands.csv', 'esc-color-cases.csv', 'esc-pressure-steps.csv'):
            shutil.copyfile(PAPER.parent / 'experiments/audit/development' / key, dev / key)
        from paper import threshold_figure
        shutil.copyfile(PAPER.parent / 'experiments/audit/development/manifest.json', dev / 'manifest.json')
        threshold_figure.draw(self.root)
        self.source.write_text(_source(word.DRAFT_MARKER) +
                               '\n![An earlier crossing.](tables/audit-development/threshold.svg){width=100%}\n')
        _, paragraphs = self._render(True)
        self.assertIn('Figure 1. An earlier crossing.', paragraphs)
        for path, error in ((dev / 'esc-pressure-steps.csv', 'source changed'),
                            (folder / 'threshold.json', 'data changed')):
            original = path.read_bytes()
            path.write_bytes(original+b'changed')
            with self.assertRaisesRegex(ValueError, error):
                self._render(True)
            path.write_bytes(original)

    def test_crosswalk_and_draft_declarations(self):
        with (PAPER / 'reporting-checklist.csv').open(newline='') as stream:
            items = list(csv.DictReader(stream))
        self.assertEqual([int(r['item']) for r in items], list(range(1, 28)))
        self.assertTrue(all(r['location'] and r['adaptation_or_reason'] and None not in r for r in items))
        with (PAPER / 'ai-use.csv').open(newline='') as stream:
            records = list(csv.DictReader(stream))
        self.assertTrue(all(r['human_verification'] == 'unconfirmed' for r in records))
        self.assertIn('drafting', {r['activity'] for r in records if r['version'] == 'ami-submission-r4'})
