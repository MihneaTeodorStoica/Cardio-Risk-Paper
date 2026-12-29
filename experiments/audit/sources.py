# SPDX-License-Identifier: MIT
"""Pin installed code AND calibration to the wheel, never to a local installation."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import hashlib
from importlib.metadata import distribution
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import zipfile

from experiments.public_synthetic.run import digest, _environment, THREAD_VARS
from .registry import HERE, ROOT, read_json

PINS = read_json(HERE / 'sources.json')
UPSTREAM = 'https://raw.githubusercontent.com/m-aljasem/PyCVDRisk/' + PINS['commit'] + '/'
MESA_DISPLAYS = 'tests/testthat/test-mesa.R'
C_FILES = ('reference/qrisk3/harness.c', 'reference/qrisk3/source/qrisk3_2017.c',
           'src/cvd_risk/qrisk3/LICENSE', 'LICENSE')


def verify_wheel(path):
    if digest(path) != PINS['wheel_sha256']:
        raise ValueError('wheel digest mismatch')
    with zipfile.ZipFile(path) as archive:
        receipt = {k: hashlib.sha256(archive.read(k)).hexdigest() for k in archive.namelist()
                   if k.startswith('cvd_risk/') or k.endswith(('/LICENSE', '/METADATA', '/WHEEL'))}
    if receipt != PINS['wheel_files']:
        raise ValueError('pinned files differ from original wheel')


def check_installed(base, expected):
    actual = {f.relative_to(base).as_posix() for f in (base / 'cvd_risk').rglob('*')
              if f.is_file() and '__pycache__' not in f.parts and f.suffix != '.pyc'}
    if actual != {k for k in expected if k.startswith('cvd_risk/')}:
        raise ValueError('unexpected or missing cvd-risk file')
    for key, value in expected.items():
        path = base / key
        if path.resolve() != path or digest(path) != value:
            raise ValueError(f'cvd-risk digest mismatch: {key}')


def environment():
    if (platform.system(), platform.machine(), platform.python_implementation(), sys.version_info[:2]) != (
            'Linux', 'x86_64', 'CPython', (3, 13)):
        raise ValueError('requires Linux x86-64 CPython 3.13')
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    if any(os.getenv(k) != '1' for k in THREAD_VARS):
        raise ValueError('require one thread')
    legacy = HERE.parent / 'public_synthetic'
    prior = read_json(legacy / 'protocol.json')['reference']
    if (prior['tag_commit'] != PINS['commit'] or prior['wheel_sha256'] != PINS['wheel_sha256']
            or digest(legacy / 'requirements.lock') != PINS['requirements_lock_sha256']):
        raise ValueError('reference or requirements pin mismatch')
    env = _environment(cpu)
    package = distribution(PINS['package'])
    if package.version != PINS['version']:
        raise ValueError('reference version mismatch')
    check_installed(Path(package.locate_file('')).resolve(), PINS['wheel_files'])
    env['compiler'] = subprocess.check_output(['cc', '--version'], text=True).splitlines()[0]
    env['curl'] = subprocess.check_output(['curl', '--version'], text=True).split()[1]
    if (ROOT / '.git').exists():
        env['base_revision'] = subprocess.check_output(['git', '-C', ROOT, 'rev-parse', 'HEAD'], text=True).strip()
    else:
        env['base_revision'] = 'uncommitted source snapshot'
    return env


def _get(root, key, *, pins=None, origin=UPSTREAM, revision=PINS['commit']):
    item = (PINS['fixtures'] if pins is None else pins)[key]
    dest = root / key
    if (dest.resolve() != dest or root not in dest.parents or item['url'] != origin + key
            or item['revision'] != revision):
        raise ValueError(f'unsafe source path: {key}')
    dest.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(['curl', '-q', '--fail', '--silent', '--show-error', '--proto', '=https', '--max-time', '90',
                    '--max-filesize', str(item['bytes']), '--output', dest, item['url']], check=True)
    if dest.stat().st_size != item['bytes'] or digest(dest) != item['sha256']:
        raise ValueError(f'fixture digest mismatch: {key}')


def verification_reports(root):
    pins = PINS['verification_reports']

    def fetch(key):
        _get(root, key, pins=pins)
        return key.removeprefix('reference/'), len((root / key).read_bytes().splitlines())

    with ThreadPoolExecutor(4) as pool:
        return dict(pool.map(fetch, pins))


def globorisk(root):
    package = PINS['globorisk']
    revision = package['revision']
    origin = f'https://raw.githubusercontent.com/boyercb/globorisk/{revision}/'
    for key in ('DESCRIPTION', 'R/globorisk.R', 'R/sysdata.rda', 'LICENSE', 'LICENSE.md'):
        _get(root, key, pins=package['files'], origin=origin, revision=revision)


def preventr(root, version):
    name = f'preventr_{version}.tar.gz'
    base = 'https://cran.r-project.org/src/contrib/'
    if version != '0.12.2':
        base += 'Archive/preventr/'
    _get(root, name, pins=PINS['preventr']['files'], origin=base, revision=version)
    return root / name


def stata(root, name):
    package = PINS[name]
    revision = package['revision']
    origin = f'https://raw.githubusercontent.com/skkceu/stata/{revision}/'

    def fetch(key):
        _get(root, key, pins=package['files'], origin=origin, revision=revision)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(fetch, package['files']))


def who(root):
    stata(root, 'who')
    _get(root, 'mmc2.pdf', pins={'mmc2.pdf': PINS['originals']['whosupp']},
         origin='https://pmc-oa-opendata.s3.amazonaws.com/PMC7025029.1/', revision='PMC7025029.1')


def cook_statements(root):
    key = 'reference/reynolds/source/cook_sas/risk_score_code.sas'
    _get(root, key, pins=PINS['originals'])
    return (root / key).read_text(encoding='utf-8')


def _fixture(root, key):
    if key == MESA_DISPLAYS:
        revision = PINS['fixtures'][key]['revision']
        _get(root, key, origin=f'https://raw.githubusercontent.com/raminrzn/mesachdpexa/{revision}/',
             revision=revision)
    else:
        _get(root, key)


@contextmanager
def acquire(keys=None):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        selected = tuple(PINS['fixtures'] if keys is None else keys)
        with ThreadPoolExecutor(4) as pool:
            list(pool.map(lambda key: _fixture(root, key), selected))
        yield root


NOTICES = {'ClinRisk.md': '### QRISK3 ClinRisk disclaimer',
           'SCORE2-Diabetes.md': '## SCORE2-Diabetes attribution',
           'Framingham.md': '## Framingham attribution',
           'Verification.md': '## Verification terms'}


def notice(name='ClinRisk.md'):
    text = (ROOT / 'docs/third-party.md').read_text(encoding='utf-8')
    return text.split(NOTICES[name] + '\n', 1)[1].split('\n## ', 1)[0].strip()


def checked_notice(path):
    """Reject missing or substituted credit before exporting any underlying scores."""
    data = path.read_bytes()
    if data != (notice(path.name) + '\n').encode():
        raise ValueError(f'changed score notice: {path.name}')
    return data


def write_notices(out):
    for name in NOTICES:
        (out / name).write_text(notice(name) + '\n', encoding='utf-8')
