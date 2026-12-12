#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Offline tests of bin/taxonomybackbonebuild.py and bin/taxonomybackbonecheck.py.

Run: python3 tests/bin/test_taxonomybackbone.py

taxonomybackbone/col_mini.txtree is the Catalogue of Life TextTree of 2026-12-04
(https://download.checklistbank.org/col/monthly/2026-12-04_txtree.zip) cut down to the
genus lines of the genera below and their ancestors, metadata.yaml the provenance of
that release, and coldp_sample.tsv the genus rows of the same genera in a ColDP export of
COL26.10 with the flattened classification. Nothing touches the network.
"""
import csv
import gzip
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BIN = HERE.parents[1] / 'bin'
DATA = HERE / 'taxonomybackbone'
TMP = Path(tempfile.mkdtemp())

passed = failed = 0


def check(name, ok):
    global passed, failed
    passed += bool(ok)
    failed += not ok
    print(f"  {name:<70} {'OK' if ok else 'FAILED'}")


def build(archive, name):
    table, info = TMP / f'{name}.genera.tsv.gz', TMP / f'{name}.info.tsv'
    p = subprocess.run([sys.executable, str(BIN / 'taxonomybackbonebuild.py'), str(archive), str(table), str(info),
                        'Catalogue of Life checklist (2026). CC BY 4.0.'], capture_output=True, text=True)
    return p, table, info


def run(rows, backbone, *extra, info=''):
    """(exit code, output rows, genus table rows by genus, warnings, summary, stderr)."""
    d = Path(tempfile.mkdtemp(dir=TMP))
    (d / 'in.tsv').write_text(''.join(f'{n}\t{l}\n' for n, l in rows))
    p = subprocess.run([sys.executable, str(BIN / 'taxonomybackbonecheck.py'), '--taxonomy', str(d / 'in.tsv'),
                        '--backbone', str(backbone), '--info', str(info), '--output', str(d / 'out.tsv'),
                        '--genus-table', str(d / 'genera.tsv'), '--warnings', str(d / 'warnings.txt'), '--summary', str(d / 'summary.txt'),
                        '--unresolved-pattern', r'(?i)[ _]spp?[.]?$|Incertae[ _]sedis|^unidentified', *extra],
                       capture_output=True, text=True)
    if p.returncode:
        return p.returncode, None, None, None, None, p.stderr
    out = [tuple(l.rstrip('\n').split('\t', 1)) for l in open(d / 'out.tsv')]
    table = {}
    with open(d / 'genera.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            table.setdefault(r['genus'], []).append(r)
    return 0, out, table, (d / 'warnings.txt').read_text(), (d / 'summary.txt').read_text(), p.stderr


print('\nBuild')
with zipfile.ZipFile(TMP / 'col.zip', 'w') as z:
    z.write(DATA / 'col_mini.txtree', 'dataset-317052.txtree')
    z.write(DATA / 'metadata.yaml', 'metadata.yaml')
p, TABLE, INFO = build(TMP / 'col.zip', 'col')
check('a TextTree zip builds', p.returncode == 0)
lines = gzip.open(TABLE, 'rt').read().splitlines()
check('the genus table has the documented header',
      lines[0].split('\t') == ['genus', 'kingdom', 'status', 'accepted_name', 'classification', 'id'])
check('an accepted genus carries its placement from the tree',
      'Leichhardtia\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;family:Apocynaceae\t' in lines)
check('a synonym carries its accepted name and the accepted placement',
      'Swartzia\tPlantae\tsynonym\tDistichium\tphylum:Bryophyta;class:Bryopsida;order:Distichiales;family:Distichiaceae\t' in lines)
check('a ? genus is provisionally accepted', any(l.startswith('Moolgarda\tAnimalia\tprovisionally accepted') for l in lines))
check('every homonym is a row (Leichhardtia: plant, snail, two synonyms)', sum(l.startswith('Leichhardtia\t') for l in lines) == 4)
info = dict(l.split('\t', 1) for l in INFO.read_text().splitlines())
check('the info file has the release and the citation',
      info.get('alias') == 'COL26 Base' and info.get('issued') == '2026-12-04' and info.get('doi') == '10.48580/dgzzv'
      and info.get('format') == 'TextTree' and 'CC BY' in info.get('citation', ''))
p, plain, _ = build(DATA / 'col_mini.txtree', 'plain')
check('a plain TextTree builds the same table', p.returncode == 0
      and gzip.open(plain, 'rt').read().splitlines() == lines)
amb = TMP / 'amb.txtree'
amb.write_text('Plantae [kingdom]\n  Tracheophyta [phylum]\n    Fabales [order]\n      Fabaceae [family]\n'
               '        Abarema Britton & Rose [genus]\n          =Pithecellobium Mart. [genus]\n'
               '        Inga Mill. [genus]\n          =Pithecellobium Mart. [genus]\n')
p, t, _ = build(amb, 'amb')
check('a synonym under two accepted names is an ambiguous synonym',
      sum('\tambiguous synonym\t' in l for l in gzip.open(t, 'rt')) == 2)
p, coldp, _ = build(DATA / 'coldp_sample.tsv', 'coldp')
check('a ColDP export with the flattened classification builds, with ids',
      p.returncode == 0 and 'Leichhardtia\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;family:Apocynaceae\t8RZN6'
      in gzip.open(coldp, 'rt').read())
bad = TMP / 'bad.txt'
bad.write_text('nothing here\n')
check('an archive without a genus fails', build(bad, 'bad')[0].returncode != 0)


PLANT = 'k__Viridiplantae;p__Anthophyta;c__Eudicotyledonae'
ROWS = [
    ('A1', f'{PLANT};o__Fabales;f__Fabaceae;g__Abarema;s__Abarema_cochliacarpos'),
    ('H1', f'{PLANT};o__Gentianales;f__Apocynaceae;g__Hoya;s__Hoya_carnosa'),
    ('L1', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia;s__Leichhardtia_australis'),
    ('L2', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia'),
    ('S1', 'k__Viridiplantae;p__Bryophyta;c__Bryopsida;o__Dicranales;f__Ditrichaceae;g__Swartzia;s__Swartzia_simplex'),
    ('M1', f'{PLANT};o__Rosales;f__Moraceae;g__Morus;s__Morus_alba'),
    ('E1', f'{PLANT};o__Sapindales;f__Sapindaceae;g__Aesculus'),
    ('C1', f'{PLANT};o__Sapindales;f__Aceraceae;g__Acer;s__Acer_campestre'),
]

print('\nCheck: kept, corrected at order, review at family')
code, out, t, warn, summary, err = run(ROWS, TABLE, info=INFO)
check('the run succeeds', code == 0)
check('same rows, same names, same order', [n for n, _ in out] == [n for n, _ in ROWS])
check('a genus in the backbone family is kept, unchanged',
      t['Abarema'][0]['decision'] == 'kept' and dict(out)['A1'] == ROWS[0][1])
lei = t['Leichhardtia'][0]
check('Leichhardtia, filed under Pinales/Cupressaceae, is corrected', lei['decision'] == 'corrected')
check('to Apocynaceae in the input\'s own vocabulary, species kept',
      dict(out)['L1'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis')
check('a row of the genus without species gets the same lineage',
      dict(out)['L2'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia')
check('one genus-table row per genus and source lineage', len(t['Leichhardtia']) == 1 and lei['rows'] == '2')
check('the reason names the synonym the input family matches', 'Callitris' in lei['reason'])
check('the highest rank that differs is named', lei['differs_at'] == 'phylum')
check('the release comes from the info file', lei['release'] == 'COL26 Base (2026-12-04)')
check('Swartzia, filed as a moss, is corrected to Fabaceae',
      t['Swartzia'][0]['decision'] == 'corrected'
      and dict(out)['S1'] == f'{PLANT};o__Fabales;f__Fabaceae;g__Swartzia;s__Swartzia_simplex')
acer = t['Acer'][0]
check('a family difference within one order (Aceraceae, Sapindaceae) goes to review',
      acer['decision'] == 'review' and acer['differs_at'] == 'family' and dict(out)['C1'] == ROWS[7][1])
check('the summary gives coverage and decisions, and nothing is warned',
      'genera found (100.0%' in summary and 'corrected 2' in summary and not warn)

code, out, t, *_ = run([r for r in ROWS if r[0] != 'A1'], TABLE)
check('a backbone family the input does not use goes to review, unchanged',
      t['Swartzia'][0]['decision'] == 'review' and 'not a family of the input' in t['Swartzia'][0]['reason']
      and dict(out)['S1'] == ROWS[4][1])
check('without the info file the release is the table name', t['Leichhardtia'][0]['release'] == TABLE.name)
SAMEORDER = [('D1', f'{PLANT};o__Gentianales;f__Rubiaceae;g__Hoya'), ('D2', f'{PLANT};o__Malpighiales;f__Apocynaceae;g__Abarema')]
code, out, t, *_ = run(SAMEORDER, TABLE, '--min-coverage', '0')
check('the input filing the backbone family elsewhere, the backbone keeping the genus\'s order: review',
      t['Hoya'][0]['decision'] == 'review' and 'backbone keeps it in Gentianales' in t['Hoya'][0]['reason'])


print('\nHomonyms across kingdoms')
check('Morus under Viridiplantae is the mulberry', run(ROWS, TABLE)[2]['Morus'][0]['backbone_kingdom'] == 'Plantae')
code, out, t, *_ = run([('B1', 'k__Metazoa;p__Chordata;c__Aves;o__Suliformes;f__Sulidae;g__Morus')], TABLE)
check('Morus under Metazoa is the gannet, kept', t['Morus'][0]['decision'] == 'kept' and t['Morus'][0]['backbone_kingdom'] == 'Animalia')
code, out, t, *_ = run([('F1', 'k__Fungi;p__Ascomycota;c__Sordariomycetes;o__Hypocreales;f__Nectriaceae;g__Morus')],
                       TABLE, '--min-coverage', '0')
check('Morus declared a fungus is not found, not moved',
      t['Morus'][0]['decision'] == 'not_found' and 'only in Animalia, Plantae' in t['Morus'][0]['reason'])
code, out, t, *_ = run([('P1', f'{PLANT};o__Rosales;f__Rosaceae;g__Bacillus')], TABLE, '--min-coverage', '0')
check('Bacillus declared a plant is not found', t['Bacillus'][0]['decision'] == 'not_found')
code, out, t, *_ = run([('X1', 'Bacteria;Bacillota;Bacilli;Caryophanales;Bacillaceae;Bacillus;Bacillus_subtilis')], TABLE)
check('a prokaryote is skipped', t['Bacillus'][0]['decision'] == 'skipped' and 'prokaryote' in t['Bacillus'][0]['reason'])


print('\nSkips')
GTDB = [('G1', 'd__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus_subtilis')]
code, out, t, warn, summary, _ = run(GTDB, TABLE)
check('d__ prefixes skip the check', code == 0 and out == GTDB and t['Bacillus'][0]['decision'] == 'skipped' and 'GTDB' in summary and not warn)
code, out, t, warn, summary, _ = run(ROWS, TABLE, '--upstream', 'GTDB')
check('--upstream GTDB skips it, nothing rewritten', out == ROWS and 'GTDB' in summary and not warn)
code, out, t, warn, _, _ = run(ROWS, '')
check('no backbone (auto, build failed): warned, all skipped, unchanged',
      code == 0 and out == ROWS and 'no backbone table' in warn and all(r[0]['decision'] == 'skipped' for r in t.values()))
code, out, t, *_ = run([('I1', f'{PLANT};o__Fabales;f__Fabaceae;g__Fabaceae_gen_Incertae_sedis')], TABLE)
check('a placeholder genus is skipped', t['Fabaceae_gen_Incertae_sedis'][0]['decision'] == 'skipped')
code, out, t, *_ = run([('Z1', f'{PLANT};o__Fabales;f__Fabaceae;g__Xyzzyella')] + ROWS[:1], TABLE, '--min-coverage', '0')
check('an unknown genus is not_found', t['Xyzzyella'][0]['decision'] == 'not_found')
LOW = [('Z1', f'{PLANT};o__Fabales;f__Fabaceae;g__Xyzzyella'), ROWS[2]]
code, out, t, warn, _, _ = run(LOW, TABLE)
check('below the default 80% coverage all is skipped, nothing rewritten',
      out == LOW and t['Leichhardtia'][0]['decision'] == 'skipped' and 'below --taxonomy_backbone_min_coverage' in warn)
check('the skipped row says what it would have been', 'was corrected' in t['Leichhardtia'][0]['reason'])


print('\nReview')
code, out, t, *_ = run([('C1', 'k__Metazoa;p__Chordata;c__Actinopteri;o__Labriformes;f__Labridae;g__Chromis')], TABLE)
check('two living usages, neither in the input family: review',
      t['Chromis'][0]['decision'] == 'review' and 'ambiguous' in t['Chromis'][0]['reason'])
code, out, t, *_ = run([('C2', 'k__Metazoa;p__Chordata;c__Actinopteri;o__Cichliformes;f__Cichlidae;g__Chromis')], TABLE)
check('the input family picks the cichlid among homonyms: kept', t['Chromis'][0]['decision'] == 'kept')
UNPREFIXED = [('U1', 'Eukaryota;Pinophyta;Pinopsida;Pinales;Cupressaceae;Leichhardtia;Leichhardtia_australis')]
code, out, t, *_ = run(UNPREFIXED, TABLE)
check('no declared kingdom and a differing family: review',
      t['Leichhardtia'][0]['decision'] == 'review' and 'no declared kingdom' in t['Leichhardtia'][0]['reason'])
code, out, t, *_ = run(UNPREFIXED, TABLE, '--kingdom', 'Plantae')
check('unprefixed ranks: the genus is found from the binomial, --kingdom declares it',
      t['Leichhardtia'][0]['kingdom'] == 'Plantae' and t['Leichhardtia'][0]['decision'] != 'skipped')


shutil.rmtree(TMP)
print(f"\n{'PASSED' if failed == 0 else 'FAILED'} {passed}/{passed + failed}")
sys.exit(0 if failed == 0 else 1)
