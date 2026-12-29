# SPDX-License-Identifier: MIT
"""Recalculate disposable copies of pinned workbooks. Never trust cached formula values."""

import argparse
import hashlib
from io import BytesIO
from itertools import batched
import math
from pathlib import Path
import subprocess
import tempfile
from xml.dom import minidom
from xml.etree import ElementTree
import zipfile

from . import known, sources
from .registry import PROTOCOL

CALCULATOR = 'xl/worksheets/sheet2.xml'
VALUES = 'xl/worksheets/sheet3.xml'


def _sheet(data, inputs):
    # Keep namespace declarations, formatting and formulas. Clear all formula
    # caches, including shared formulas, so a stale workbook cannot pass.
    with minidom.parseString(data) as doc:
        cells = {c.getAttribute('r'): c for c in doc.getElementsByTagName('c')}
        for formula in doc.getElementsByTagName('f'):
            cell = formula.parentNode
            for value in cell.getElementsByTagName('v'):
                cell.removeChild(value)
        for address, value in inputs.items():
            cell = cells[address]
            if cell.getElementsByTagName('f'):
                raise ValueError(f'not an input cell: {address}')
            while cell.firstChild:
                cell.removeChild(cell.firstChild)
            if isinstance(value, str):
                cell.setAttribute('t', 'inlineStr')
                field = cell.appendChild(doc.createElement('is')).appendChild(doc.createElement('t'))
            else:
                cell.setAttribute('t', 'n')
                field = cell.appendChild(doc.createElement('v'))
            field.appendChild(doc.createTextNode(str(value)))
        return doc.toxml(encoding='UTF-8')


def pinned(path, key):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != sources.PINS['originals'][key]['sha256']:
        raise ValueError(f'{key}: workbook digest mismatch')
    return data


def prepare(book, path, sheets):
    """Write a disposable copy. Only replace inputs and discard formula caches."""
    with zipfile.ZipFile(path, 'w', compression=zipfile.ZIP_DEFLATED) as out:
        for key in book.namelist():
            data = book.read(key)
            out.writestr(key, _sheet(data, sheets[key]) if key in sheets else data)


def convert(root, files, dest, *, excel_refs=False):
    # No existing profile, trusted directories, macros or live office process.
    profile = root / 'profile'
    user = profile / 'user'
    if not user.exists():
        user.mkdir(parents=True)
        # Omnibus builds Excel A1 sheet names inside INDIRECT. Calc's default
        # address syntax interprets these unmodified references as #REF!.
        syntax = (
            '<item oor:path="/org.openoffice.Office.Calc/Formula/Syntax">'
            '<prop oor:name="Grammar" oor:op="fuse"><value>1</value></prop>'
            '<prop oor:name="StringRefAddressSyntax" oor:op="fuse"><value>1</value></prop>'
            '</item>'
        ) if excel_refs else ''
        (user / 'registrymodifications.xcu').write_text(
            '<oor:items xmlns:oor="http://openoffice.org/2001/registry">'
            '<item oor:path="/org.openoffice.Office.Common/Security/Scripting">'
            '<prop oor:name="DisableMacrosExecution" oor:op="fuse"><value>true</value></prop>'
            '<prop oor:name="MacroSecurityLevel" oor:op="fuse"><value>3</value></prop>'
            '</item>' + syntax + '</oor:items>', encoding='utf-8')
    dest.mkdir()
    result = subprocess.run(['libreoffice', '-env:UserInstallation='+profile.as_uri(), '--headless',
                             '--convert-to', 'xlsx', '--outdir', dest, *files], check=True, timeout=180,
                            stdout=subprocess.PIPE, text=True)
    # Calc can exit successfully without producing a file. Never read a partial batch.
    for source in files:
        output = dest / (source.stem + '.xlsx')
        if not output.is_file() or not output.stat().st_size:
            raise ValueError(f'Calc did not convert {source.name}: {result.stdout.strip()}')


def number(sheet, address):
    cell = sheet.find(f'.//{{*}}c[@r="{address}"]')
    if cell is None or cell.get('t', 'n') != 'n' or cell.find('{*}f') is None or not cell.findtext('{*}v'):
        raise ValueError(f'missing recalculated numeric {address} formula')
    value = float(cell.findtext('{*}v'))
    if not math.isfinite(value):
        raise ValueError(f'nonfinite result in {address}')
    return value


def _copies(book, root, profiles):
    values = _sheet(book.read(VALUES), {})
    calc = book.read(CALCULATOR)
    files = []
    for i, p in enumerate(profiles):
        inputs = (p['region'].replace('_', ' ').capitalize() + ' risk region', p['sex'].capitalize(),
                  p['age'], p['age_at_diabetes_diagnosis'], 'yes' if p['smoker'] else 'no', p['sbp'],
                  p['total_chol'], p['hdl_chol'], p['hba1c'], p['egfr'])
        path = root / f'case-{i:02d}.xlsx'
        with zipfile.ZipFile(path, 'w', compression=zipfile.ZIP_DEFLATED) as out:
            for key in book.namelist():
                if key not in (CALCULATOR, VALUES):
                    out.writestr(key, book.read(key))
            out.writestr(CALCULATOR, _sheet(calc, {f'B{j}': x for j, x in enumerate(inputs, 2)}))
            out.writestr(VALUES, values)
        files.append(path)
    return files


def _percent(path):
    with zipfile.ZipFile(path) as book:
        sheet = ElementTree.fromstring(book.read(CALCULATOR))
    value = number(sheet, 'B13')
    if not 0 <= value <= 100:
        raise ValueError('invalid Appendix 2 percentage')
    return value


def diabetes_scores(data, root, profiles):
    """B13 already reports percent. Preserve input order across Calc batches."""
    with zipfile.ZipFile(BytesIO(data)) as book:
        for batch in batched(profiles, 32):
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                folder = Path(tmp)
                files = _copies(book, folder, batch)
                dest = folder / 'recalculated'
                convert(root, files, dest)
                for path in files:
                    yield _percent(dest / path.name)


def verify(path):
    data = pinned(path, 'diabook')
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        keys = [f'reference/score2/fixtures/uprevent_diabetes_{name}' for name in ('patients.json', 'results.jsonl')]
        with sources.acquire(keys) as upstream:
            cases = known.workbook_cases(known.diabetes(upstream))
        scores = diabetes_scores(data, root, (p for _, p, _ in cases))
        maximum = 0.
        for value, (case, _, expected) in zip(scores, cases, strict=True):
            delta = abs(value-expected)
            if not math.isfinite(delta) or delta > PROTOCOL['agreement']['tolerance_pp']:
                raise ValueError(f'{case}: recalculated B13 differs from the stored observation')
            maximum = max(maximum, delta)
    print(f'Appendix 2: {len(cases)} known inputs verified; maximum difference from stored B13 {maximum:.3g} pp')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('xlsx', type=Path)
    verify(parser.parse_args().xlsx)
