# SPDX-License-Identifier: MIT
"""Developer calculations on supplied inputs only. No sampler, fit or web form."""

from importlib.metadata import distribution
from itertools import batched
from pathlib import Path
import shutil
import subprocess
import tempfile
from xml.etree import ElementTree
import zipfile

import numpy as np

from . import adapters, bundle, controls, gates, sources, workbook
from .registry import FIELDS, PROTOCOL, SPECS, TASKS, read_csv

NAMES = PROTOCOL['reference']['executable']
FHS, GLOBO = TASKS[:2], TASKS[2:4]
DIABETES = 'SCORE2-Diabetes'
R_COLUMNS = ('id', 'age', 'sex', 'sbp', 'smoker', 'country', 'year', 'total_chol', 'diabetes', 'bmi', 'horizon')


def source_hash(task):
    if task in FHS:
        return sources.PINS['originals']['fram'+SPECS[task]['options']['model']]['sha256']
    if task in GLOBO:
        return gates.fingerprint({k: v['sha256'] for k, v in sources.PINS['globorisk']['files'].items()})
    if task == DIABETES:
        return sources.PINS['originals']['diabook']['sha256']
    if task == 'QRISK3':
        return gates.fingerprint({k: sources.PINS['fixtures'][k]['sha256'] for k in sources.C_FILES})
    raise ValueError(f'{task}: no developer executable')


def calibration():
    """Check every country, sex, baseline age and attained year, without drawing profiles."""
    key = 'cvd_risk/globorisk/data.npz'
    path = Path(distribution('cvd-risk').locate_file(key))
    if bundle.digest(path) != sources.PINS['wheel_files'][key]:
        raise ValueError('Globorisk calibration digest mismatch')
    with np.load(path, allow_pickle=False) as data:
        codes, means, rates = data['isos'], data['means'], data['rates'][0]
    country = FIELDS[GLOBO[0]]['country']
    valid = np.isfinite(means[:, :, :7, :]).all(axis=(1, 2, 3))
    hazards = np.ones(len(codes), bool)
    for t in range(10):
        hazards &= np.isfinite(rates[:, :, 15+t, t:35+t]).all(axis=(1, 2))
    if (codes[valid & hazards].tolist() != country['labels'] or codes[~valid].tolist() != country['missing_means']
            or codes[~hazards].tolist() != country['missing_hazards']):
        raise ValueError('Globorisk 2015 country support differs from the protocol')
    for t, version in zip(GLOBO, ('lab', 'office'), strict=True):
        age = FIELDS[t]['age']
        if ((age['low'], age['high']) != (40, 74) or FIELDS[t]['country'] != country
                or SPECS[t]['options'] != dict(version=version, year=2015, horizon=10, lac=False)):
            raise ValueError('unverified Globorisk calibration domain')


# Execute the pinned function without rewriting it or installing a package.
R_DRIVER = '''
args <- commandArgs(trailingOnly=TRUE)
stopifnot(read.dcf("DESCRIPTION")[1, "Version"] == args[3])
source("R/globorisk.R")
load("R/sysdata.rda")
h <- subset(cvdr, type == "FNF" & year == 2015 & age %in% 40:74)
m <- subset(rf, agec %in% 1:7)
stopifnot(setequal(h$iso, strsplit(args[4], ",")[[1]]), setequal(m$iso, strsplit(args[5], ",")[[1]]),
          all(table(h$iso, h$sex, h$age) == 1L), all(table(m$iso, m$sex, m$agec) == 1L),
          all(is.finite(as.matrix(h[paste0("cvd_", 0:9)]))),
          all(is.finite(as.matrix(m[c("mean_sbp", "mean_tc", "mean_dm", "mean_smk", "mean_bmi")]))))
p <- read.csv(args[1], na.strings="", stringsAsFactors=FALSE, colClasses=c(id="character"))
p <- p[p$horizon == 10, ]
stopifnot(!anyDuplicated(p$id), all(p$sex %in% c("male", "female")))
out <- data.frame(id=p$id)
for (v in args[6:length(args)]) {
    s <- globorisk(sex=as.integer(p$sex == "female"), age=p$age, sbp=p$sbp,
                   tc=p$total_chol, dm=p$diabetes, smk=p$smoker, bmi=p$bmi,
                   iso=p$country, year=p$year, time=10, version=v,
                   type="risk", updated_lac=FALSE)
    stopifnot(length(s) == nrow(p), !any(is.nan(s)))
    out[[v]] <- ifelse(is.na(s), "", sprintf("%.17g", s))
}
write.csv(out, args[2], row.names=FALSE, quote=FALSE)
message(R.version.string)
'''


def entered(task, row):
    """Preserve the developer inputs: mmol/L for both Appendix 2 lipids and for R cholesterol."""
    values = adapters.labelled(task, row)
    mmol = task in GLOBO or task == DIABETES
    units = controls.units(task, mmol=mmol)
    if task in GLOBO:
        values['year'] = SPECS[task]['options']['year']
        units['year'] = 'calendar year'
    if mmol:
        for key in adapters.LIPIDS:
            if key in values:
                values[key] = adapters.convert(key, values[key], 'mg/dL', 'mmol/L')
    return values, units


def _sheet(n):
    return f'xl/worksheets/sheet{n}.xml'


def fhs_fraction(book, model):
    """The FHS calculation is not capped. Only the visible formula changes to text."""
    sheet = ElementTree.fromstring(book.read(_sheet(3)))
    visible = ElementTree.fromstring(book.read(_sheet(2)))
    raw, display = ('D31', 'E31') if model == 'lab' else ('H31', 'I31')
    fraction = workbook.number(sheet, raw)
    if not 0 <= fraction <= 1:
        raise ValueError('invalid FHS fraction')
    for page, address in ((sheet, display), (visible, 'C14')):
        if fraction <= .3:
            matches = workbook.number(page, address) == fraction
        else:
            cell = page.find(f'.//{{*}}c[@r="{address}"]')
            matches = (cell is not None and cell.get('t') == 'str' and cell.find('{*}f') is not None
                       and cell.findtext('{*}v') == 'risk>30%')
        if not matches:
            raise ValueError(f'{address}: FHS display differs from underlying fraction')
    return fraction


def _fhs_inputs(model, p):
    values = [p['sex'][0], p['age'], p['sbp']]
    values.extend('y' if p[k] else 'n' for k in ('bp_treated', 'smoker', 'diabetes'))
    values.extend([p['bmi']] if model == 'bmi' else [p['hdl_chol'], p['total_chol']])
    sheets = {_sheet(j): {} for j in range(1, 5)}
    sheets[_sheet(2)] = {f'C{j}': x for j, x in enumerate(values, 5)}
    return sheets


class Engines:
    """One scratch directory per acquisition. The caller selects the permitted tasks."""

    def __init__(self, root, tasks, *, framingham=None, score2_diabetes=None, binary=None):
        self.root, self.tasks = root, set(tasks)
        if self.tasks - NAMES.keys():
            raise ValueError('unsupported developer executable')
        if DIABETES in self.tasks:
            if not score2_diabetes:
                raise ValueError('provide the external Appendix 2 original with --score2-diabetes XLSX')
            self.diabook = workbook.pinned(score2_diabetes, 'diabook')
            if not shutil.which('libreoffice'):
                raise ValueError('Appendix 2 requires LibreOffice Calc')
        if 'QRISK3' in self.tasks:
            self.binary = binary or controls.compile_qrisk(root)
        if self.tasks.intersection(GLOBO):
            calibration()
            if not shutil.which('Rscript'):
                raise ValueError('Globorisk requires Rscript')
            sources.globorisk(root / 'authors')
        if self.tasks.intersection(FHS):
            if not framingham:
                raise ValueError('provide the external FHS originals with --framingham LIPIDS_XLS BMI_XLS')
            paths = dict(zip(('lab', 'bmi'), framingham, strict=True))
            originals = []
            for task in FHS:
                if task in self.tasks:
                    model = SPECS[task]['options']['model']
                    original = root / (model+'.xls')
                    original.write_bytes(workbook.pinned(paths[model], 'fram'+model))
                    originals.append(original)
            # Reopen as XLSX: the first XLS import alone can cache #VALUE!.
            workbook.convert(root, originals, root / 'imported')

    def globorisk(self, patients, tasks):
        if not tasks or any(t not in self.tasks or t not in GLOBO for t in tasks):
            raise ValueError('unselected Globorisk source')
        versions = [SPECS[t]['options']['version'] for t in tasks]
        country = FIELDS[GLOBO[0]]['country']
        hazards = country['labels'] + country['missing_means']
        means = country['labels'] + country['missing_hazards']
        scores = {t: {} for t in tasks}
        with tempfile.TemporaryDirectory(dir=self.root) as tmp:
            result = Path(tmp) / 'r-scores.csv'
            subprocess.run(['Rscript', '--vanilla', '-', patients, result, sources.PINS['globorisk']['version'],
                            ','.join(hazards), ','.join(means), *versions], cwd=self.root / 'authors',
                           input=R_DRIVER, text=True, check=True, timeout=180)
            for row in read_csv(result):
                if tuple(row) != ('id', *versions) or not row['id'] or row['id'] in scores[tasks[0]]:
                    raise ValueError('invalid or duplicate Globorisk answer ID or version')
                for t, v in zip(tasks, versions, strict=True):
                    fraction = float(row[v]) if row[v] else None
                    if fraction is not None and not 0 <= fraction <= 1:
                        raise ValueError('invalid Globorisk fraction')
                    scores[t][row['id']] = fraction
        return scores

    def framingham(self, task, cases):
        if task not in self.tasks or task not in FHS:
            raise ValueError('unselected FHS source')
        model = SPECS[task]['options']['model']
        with zipfile.ZipFile(self.root / 'imported' / (model+'.xlsx')) as book:
            for batch in batched(cases, 32):
                with tempfile.TemporaryDirectory(dir=self.root) as tmp:
                    root = Path(tmp)
                    files = []
                    for i, (_, p) in enumerate(batch):
                        path = root / f'{model}-{i}.xlsx'
                        workbook.prepare(book, path, _fhs_inputs(model, p))
                        files.append(path)
                    dest = root / 'recalculated'
                    workbook.convert(self.root, files, dest)
                    for path, (key, _) in zip(files, batch, strict=True):
                        with zipfile.ZipFile(dest / path.name) as calculated:
                            yield key, fhs_fraction(calculated, model)

    def scores(self, task, rows):
        if task not in self.tasks:
            raise ValueError(f'{task}: unselected executable')
        if not rows:
            return []
        if task == 'QRISK3':
            return controls.c_scores(self.binary, rows)
        if any(adapters.normalize(task, adapters.request(task, row)) != row for row in rows):
            raise ValueError(f'{task}: unsafe executable input')
        if task == DIABETES:
            profiles = (entered(task, row)[0] for row in rows)
            return list(workbook.diabetes_scores(self.diabook, self.root, profiles))
        if task in FHS:
            cases = ((i, adapters.labelled(task, row)) for i, row in enumerate(rows))
            return [100*x for _, x in self.framingham(task, cases)]
        patients = self.root / 'r-inputs.csv'
        bundle.write_csv(patients, (dict(id=i, horizon=10, **entered(task, row)[0])
                                    for i, row in enumerate(rows)), R_COLUMNS)
        answers = self.globorisk(patients, [task])[task]
        if len(answers) != len(rows):
            raise ValueError('unpaired Globorisk answers')
        result = []
        for i in range(len(rows)):
            x = answers[str(i)]
            result.append(None if x is None else 100*x)
        return result
