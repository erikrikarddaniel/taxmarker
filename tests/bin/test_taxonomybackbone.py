#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Offline tests of bin/taxonomybackbone.py.

Run: python3 tests/bin/test_taxonomybackbone.py

The CoL answers are replayed from taxonomybackbone/cache/316595/, raw responses of
`dataset/316595/nameusage/search?type=EXACT` recorded from ChecklistBank on 2026-12-11 for
COL26.10. The API host is pointed at a closed local port, so a cache miss fails instead
of reaching the network, and the tests cannot drift with a CoL release.
"""
import csv
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPT = HERE.parents[1] / 'bin' / 'taxonomybackbone.py'
CACHE = HERE / 'taxonomybackbone' / 'cache'
DEAD = 'http://127.0.0.1:9'

passed = failed = 0


def check(name, ok):
    global passed, failed
    passed += bool(ok)
    failed += not ok
    print(f"  {name:<66} {'OK' if ok else 'FAILED'}")


def run(rows, backbone='col', *extra, cache=CACHE):
    """Run the script on `rows` (name, lineage); return (exit code, output rows, genus table
    rows by genus, warnings, stderr)."""
    tmp = Path(tempfile.mkdtemp())
    try:
        (tmp / 'in.tsv').write_text(''.join(f'{n}\t{l}\n' for n, l in rows))
        cmd = [sys.executable, str(SCRIPT), '--taxonomy', str(tmp / 'in.tsv'), '--backbone', str(backbone),
               '--output', str(tmp / 'out.tsv'), '--genus-table', str(tmp / 'genera.tsv'),
               '--warnings', str(tmp / 'warnings.txt'), '--col-api', DEAD, '--cache', str(cache), *extra]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode:
            return p.returncode, None, None, None, p.stderr
        out = [tuple(l.rstrip('\n').split('\t', 1)) for l in open(tmp / 'out.tsv')]
        with open(tmp / 'genera.tsv') as fh:
            table = {}
            for r in csv.DictReader(fh, delimiter='\t'):
                table.setdefault(r['genus'], []).append(r)
        return 0, out, table, (tmp / 'warnings.txt').read_text(), p.stderr
    finally:
        shutil.rmtree(tmp)


PLANT = 'k__Viridiplantae;p__Anthophyta;c__Eudicotyledonae'
ROWS = [
    ('A1', f'{PLANT};o__Fabales;f__Fabaceae;g__Abarema;s__Abarema_cochliacarpos'),
    ('H1', f'{PLANT};o__Gentianales;f__Apocynaceae;g__Hoya;s__Hoya_carnosa'),
    ('L1', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia;s__Leichhardtia_australis'),
    ('L2', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia'),
    ('S1', 'k__Viridiplantae;p__Bryophyta;c__Bryopsida;o__Dicranales;f__Ditrichaceae;g__Swartzia;s__Swartzia_simplex'),
    ('M1', f'{PLANT};o__Rosales;f__Moraceae;g__Morus;s__Morus_alba'),
]


print('\nKept, corrected, and the input vocabulary')
code, out, t, warn, err = run(ROWS)
check('the run succeeds offline from the cache', code == 0)
check('same rows, same names, same order', [n for n, _ in out] == [n for n, _ in ROWS])
check('a genus in the family the backbone gives is kept', t['Abarema'][0]['decision'] == 'kept')
check('kept lineages are left as they are', dict(out)['A1'] == ROWS[0][1])
lei = t['Leichhardtia'][0]
check('Leichhardtia filed under Cupressaceae is corrected', lei['decision'] == 'corrected')
check('to Apocynaceae, in the input\'s own vocabulary (Anthophyta)',
      dict(out)['L1'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis')
check('a row without species gets the same lineage', dict(out)['L2'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia')
check('the reason names the synonym the input family matches', 'Callitris' in lei['reason'])
check('the decision goes to the order', lei['differs_at'] == 'order')
check('the CoL usage id and the release are recorded',
      lei['col_usage_id'] == '8RZN6' and lei['release'] == 'COL26.10 (316595)')
check('the genus table has one row per genus and source lineage', len(t['Leichhardtia']) == 1 and t['Leichhardtia'][0]['rows'] == '2')
check('Swartzia filed as a moss is corrected to Fabaceae',
      t['Swartzia'][0]['decision'] == 'corrected'
      and dict(out)['S1'] == f'{PLANT};o__Fabales;f__Fabaceae;g__Swartzia;s__Swartzia_simplex')
check('the warnings give the coverage and the decisions', 'genera found (100.0%' in warn and 'corrected 2' in warn)

code, out, t, *_ = run([r for r in ROWS if r[0] != 'A1'])
check('a backbone family the input does not use goes to review, unchanged',
      t['Swartzia'][0]['decision'] == 'review' and 'not a family of the input' in t['Swartzia'][0]['reason']
      and dict(out)['S1'] == ROWS[4][1])


print('\nHomonyms across kingdoms')
check('Morus under Viridiplantae is the mulberry',
      run(ROWS)[2]['Morus'][0]['backbone_kingdom'] == 'Plantae')
code, out, t, *_ = run([('B1', 'k__Metazoa;p__Chordata;c__Aves;o__Suliformes;f__Sulidae;g__Morus;s__Morus_bassanus')])
check('Morus under Metazoa is the gannet, and kept',
      t['Morus'][0]['decision'] == 'kept' and t['Morus'][0]['backbone_kingdom'] == 'Animalia')
code, out, t, *_ = run([('F1', 'k__Fungi;p__Ascomycota;c__Sordariomycetes;o__Hypocreales;f__Nectriaceae;g__Morus')], 'col', '--min-coverage', '0')
check('Morus declared a fungus is not found, not moved into a plant family',
      t['Morus'][0]['decision'] == 'not_found' and 'only in Animalia, Plantae' in t['Morus'][0]['reason'])
code, out, t, *_ = run([('P1', f'{PLANT};o__Rosales;f__Rosaceae;g__Bacillus')], 'col', '--min-coverage', '0')
check('Bacillus declared a plant is not found (bacterium and stick insect only)',
      t['Bacillus'][0]['decision'] == 'not_found')
code, out, t, *_ = run([('X1', 'Bacteria;Bacillota;Bacilli;Caryophanales;Bacillaceae;Bacillus;Bacillus_subtilis')])
check('Bacillus in a prokaryote lineage is skipped', t['Bacillus'][0]['decision'] == 'skipped'
      and 'prokaryote' in t['Bacillus'][0]['reason'])


print('\nGTDB input and the none mode')
GTDB = [('G1', 'd__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus_subtilis')]
code, out, t, warn, _ = run(GTDB)
check('d__ prefixes skip the check', code == 0 and out == GTDB and t['Bacillus'][0]['decision'] == 'skipped'
      and 'GTDB' in warn)
code, out, t, warn, _ = run(ROWS, 'col', '--upstream', 'GTDB')
check('--upstream GTDB skips the check, nothing rewritten', out == ROWS and 'GTDB' in warn)
code, out, t, warn, _ = run(ROWS, 'none')
check('--backbone none leaves the taxonomy unchanged', code == 0 and out == ROWS)


print('\nNot found, coverage')
code, out, t, *_ = run([('Z1', f'{PLANT};o__Fabales;f__Fabaceae;g__Xyzzyella')] + ROWS[:1], 'col', '--min-coverage', '0')
check('a genus the backbone does not know is not_found', t['Xyzzyella'][0]['decision'] == 'not_found')
LOW = [('Z1', f'{PLANT};o__Fabales;f__Fabaceae;g__Xyzzyella'), ROWS[2]]
code, out, t, warn, _ = run(LOW, 'col', '--min-coverage', '0.9')
check('below --min-coverage every genus is skipped and nothing rewritten',
      code == 0 and out == LOW and t['Leichhardtia'][0]['decision'] == 'skipped' and 'below --min-coverage' in warn)
check('the skipped row still says what it would have been', 'was corrected' in t['Leichhardtia'][0]['reason'])


print('\nReview')
code, out, t, *_ = run([('C1', 'k__Metazoa;p__Chordata;c__Actinopteri;o__Labriformes;f__Labridae;g__Chromis')])
check('two living usages, neither in the input family: review',
      t['Chromis'][0]['decision'] == 'review' and 'ambiguous' in t['Chromis'][0]['reason'] and out[0][1].endswith('f__Labridae;g__Chromis'))
code, out, t, *_ = run([('C2', 'k__Metazoa;p__Chordata;c__Actinopteri;o__Cichliformes;f__Cichlidae;g__Chromis')])
check('the input family picks the cichlid among homonyms: kept', t['Chromis'][0]['decision'] == 'kept')
code, out, t, *_ = run([('M2', 'k__Metazoa;p__Chordata;c__Actinopteri;o__Mulliformes;f__Mullidae;g__Moolgarda')])
check('no accepted usage (provisional + ambiguous synonym): review', t['Moolgarda'][0]['decision'] == 'review'
      and 'no accepted usage' in t['Moolgarda'][0]['reason'])
UNPREFIXED = [('U1', 'Eukaryota;Pinophyta;Pinopsida;Pinales;Cupressaceae;Leichhardtia;Leichhardtia_australis')]
code, out, t, *_ = run(UNPREFIXED)
check('without a declared kingdom a differing family goes to review',
      t['Leichhardtia'][0]['decision'] == 'review' and 'no declared kingdom' in t['Leichhardtia'][0]['reason'])
code, out, t, *_ = run(UNPREFIXED, 'col', '--kingdom', 'Plantae')
check('unprefixed ranks: genus found from the trailing binomial, --kingdom declares it',
      t['Leichhardtia'][0]['decision'] != 'skipped' and t['Leichhardtia'][0]['kingdom'] == 'Plantae')
code, out, t, *_ = run([('I1', f'{PLANT};o__Fabales;f__Fabaceae;g__Fabaceae_gen_Incertae_sedis')])
check('a placeholder genus is skipped', t['Fabaceae_gen_Incertae_sedis'][0]['decision'] == 'skipped')


print('\nUnreachable backbone')
empty = Path(tempfile.mkdtemp())
code, out, t, warn, _ = run(ROWS, 'auto', cache=empty)
check('auto: warns and skips, taxonomy unchanged', code == 0 and out == ROWS and 'skipped' in warn
      and all(r[0]['decision'] == 'skipped' for r in t.values()))
code, *_ , err = run(ROWS, 'col', cache=empty)
check('col: fails', code != 0 and 'could not be fetched' in err)
partial = Path(tempfile.mkdtemp())
shutil.copytree(CACHE / '316595', partial / '316595', ignore=shutil.ignore_patterns('Swartzia.json'))
code, out, t, warn, _ = run(ROWS, 'auto', cache=partial)
check('auto: a failed genus request skips only that genus', code == 0
      and t['Swartzia'][0]['decision'] == 'skipped' and t['Leichhardtia'][0]['decision'] == 'corrected')
code, *_ , err = run(ROWS, 'col', cache=partial)
check('col: a failed genus request fails the run', code != 0 and 'Swartzia' in err)
shutil.rmtree(empty)
shutil.rmtree(partial)


print('\nBackbone table')
tmp = Path(tempfile.mkdtemp())
p = subprocess.run([sys.executable, str(SCRIPT), '--taxonomy', '/dev/null', '--backbone', 'col', '--output', str(tmp / 'o'),
                    '--genus-table', str(tmp / 'g'), '--warnings', str(tmp / 'w'), '--col-api', DEAD,
                    '--cache', str(CACHE)], capture_output=True, text=True)
check('an empty taxonomy is handled', p.returncode == 0)
written = tmp / 'table.tsv'
in_tsv = tmp / 'in.tsv'
in_tsv.write_text(''.join(f'{n}\t{l}\n' for n, l in ROWS))
subprocess.run([sys.executable, str(SCRIPT), '--taxonomy', str(in_tsv), '--backbone', 'col', '--output', str(tmp / 'o3'),
                '--genus-table', str(tmp / 'g3'), '--warnings', str(tmp / 'w3'), '--col-api', DEAD,
                '--cache', str(CACHE), '--write-table', str(written)], check=True, capture_output=True)
lines = written.read_text().splitlines()
check('--write-table writes the documented header',
      lines[0].split('\t') == ['genus', 'kingdom', 'status', 'accepted_name', 'classification', 'id'])
check('with every usage of a homonym', sum(l.startswith('Leichhardtia\t') for l in lines) == 4)
code, out, t, *_ = run(ROWS, str(written))
check('table mode: the same decisions as the CoL mode, offline',
      code == 0 and t['Leichhardtia'][0]['decision'] == 'corrected' and t['Abarema'][0]['decision'] == 'kept'
      and t['Morus'][0]['backbone_kingdom'] == 'Plantae')
check('table mode: the release column names the table', t['Abarema'][0]['release'] == 'table.tsv')
check('table mode: the corrected lineage is the same',
      dict(out)['L1'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis')
code, out, t, *_ = run([('Z1', f'{PLANT};o__Fabales;f__Fabaceae;g__Xyzzyella')] + ROWS[:1], str(written), '--min-coverage', '0')
check('table mode: a genus missing from the table is not_found', t['Xyzzyella'][0]['decision'] == 'not_found')
shutil.rmtree(tmp)



print('\nColDP export (download route)')
# coldp_sample.tsv: the header and the genus rows of these genera, cut from the ColDP export
# of COL26.10 (with flattened classification) that ChecklistBank serves for dataset 316595.
COLDP = HERE / 'taxonomybackbone' / 'coldp_sample.tsv'
tmp = Path(tempfile.mkdtemp())
with zipfile.ZipFile(tmp / 'col.zip', 'w') as z:
    z.writestr('metadata.yaml', 'key: 316595\n')
    z.write(COLDP, 'dataset-316595.tsv')
reference = run(ROWS)
for label, path in (('the ColDP TSV', COLDP), ('the ColDP zip', tmp / 'col.zip')):
    code, out, t, *_ = run(ROWS, str(path))
    check(f'{label}: same output as the CoL API', code == 0 and out == reference[1])
    check(f'{label}: same decisions and usage ids',
          {g: (r[0]['decision'], r[0]['col_usage_id'], r[0]['backbone_lineage']) for g, r in t.items()}
          == {g: (r[0]['decision'], r[0]['col_usage_id'], r[0]['backbone_lineage']) for g, r in reference[2].items()})
p = subprocess.run([sys.executable, str(SCRIPT), '--backbone', str(tmp / 'col.zip'), '--write-table', str(tmp / 'g.tsv')],
                   capture_output=True, text=True)
lines = (tmp / 'g.tsv').read_text().splitlines() if p.returncode == 0 else []
check('a ColDP export converts to a genus table without a taxonomy', len(lines) == 19
      and 'Leichhardtia\tPlantae\tsynonym\tCallitris\tphylum:Tracheophyta;class:Pinopsida;order:Cupressales;family:Cupressaceae\tC6JTP' in lines)
code, out, t, *_ = run(ROWS, str(tmp / 'g.tsv'))
check('and that table gives the same output', code == 0 and out == reference[1])
shutil.rmtree(tmp)

print(f"\n{'PASSED' if failed == 0 else 'FAILED'} {passed}/{passed + failed}")
sys.exit(0 if failed == 0 else 1)
