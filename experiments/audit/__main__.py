# SPDX-License-Identifier: MIT
"""Development and prospective software audit. No clinical use."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import zipfile

from experiments.public_synthetic.run import THREAD_VARS

for name in THREAD_VARS:
    os.environ[name] = '1'


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    for cmd in ('preflight', 'develop', 'recalculate', 'references', 'smoke', 'run', 'verify', 'replay', 'tables'):
        sub = commands.add_parser(cmd)
        if cmd not in ('verify', 'preflight'):
            sub.add_argument('--output', type=Path, required=True)
        if cmd == 'preflight':
            sub.add_argument('--check-workbooks', action='store_true',
                             help='run fixed controls in Calc against all selected original workbooks and check the receipts')
        if cmd == 'recalculate':
            sub.add_argument('--globorisk', action='store_true', help='run the pinned authors’ package with Rscript')
            sub.add_argument('--preventr', action='store_true', help='compare three pinned CRAN releases using Rscript and dplyr')
            sub.add_argument('--pooled-cohort', action='store_true', help='repeat the PREVENT BMI fix with Rscript and glue')
            sub.add_argument('--repairs', action='store_true', help='replay the pinned historical changes with Rscript, Node and rustc')
            sub.add_argument('--who', action='store_true', help='check the Stata source, calibration and original charts with Poppler')
            sub.add_argument('--prevent', type=Path, metavar='NIH_XLSX', help='historical NIH S12 workbook')
            sub.add_argument('--pce', type=Path, metavar='XLS', help='original AHA Omnibus workbook, four known cases only')
        if cmd in ('recalculate', 'references', 'preflight'):
            sub.add_argument(
                '--score2-diabetes', type=Path, metavar='XLSX',
                help='external SCORE2-Diabetes 2023 Appendix 2 for noncommercial checks only',
            )
        if cmd in ('recalculate', 'references', 'run', 'preflight'):
            sub.add_argument(
                '--framingham', type=Path, nargs=2,
                metavar=('LIPIDS_XLS', 'BMI_XLS'),
                help='external FHS originals; only reviewed variants are used in a locked study',
            )
        if cmd == 'run':
            sub.add_argument('--references', type=Path, required=True)
        if cmd in ('verify', 'replay', 'tables'):
            sub.add_argument('--bundle', type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        from . import gates, sources
        cmd = args.command
        if cmd == 'recalculate' and not (
            args.globorisk or args.prevent or args.framingham or args.preventr
            or args.pooled_cohort or args.repairs or args.who or args.score2_diabetes or args.pce
        ):
            parser.error(
                'select --globorisk, --prevent, --pce, --framingham, --preventr, '
                '--pooled-cohort, --repairs, --who or --score2-diabetes'
            )
        if cmd in ('references', 'run'):
            protocol_hash = gates.check_protocol()
        from . import bundle
        src = getattr(args, 'bundle', getattr(args, 'references', None))
        if src is not None:
            src = bundle.checked(src)
        if cmd == 'run':
            from .references import validate_references
            eligible = validate_references(src)
            gates.check_reference(protocol_hash, eligible)
        env = sources.environment()
        if cmd == 'preflight':
            from .readiness import preflight
            result = preflight(framingham=args.framingham, score2_diabetes=args.score2_diabetes,
                               check_workbooks=args.check_workbooks)
            print(json.dumps(result, indent=2))
            return
        if cmd == 'verify':
            manifest = bundle.verify(src)
            print('verified', manifest['phase'], len(manifest['roster']), 'tasks in roster')
            return
        if cmd == 'tables' and bundle.verify(src)['phase'] != 'run':
            raise ValueError('smoke cannot supply publication tables')
        with bundle.stage(args.output, src) as out:
            if cmd in ('references', 'develop'):
                from .references import collect
                collect(
                    out, cmd, framingham=getattr(args, 'framingham', None),
                    score2_diabetes=getattr(args, 'score2_diabetes', None),
                )
            elif cmd == 'recalculate':
                from .references import recalculate
                recalculate(out, args)
            elif cmd in ('smoke', 'run'):
                from .study import run
                run(out, cmd, env, src, framingham=getattr(args, 'framingham', None))
                bundle.verify(out)
            elif cmd == 'replay':
                bundle.replay(src, out)
            else:
                from .report import export
                export(src, out)
        print(cmd, 'complete')
    except (OSError, ValueError, KeyError, TypeError, RuntimeError, subprocess.SubprocessError, zipfile.BadZipFile) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
