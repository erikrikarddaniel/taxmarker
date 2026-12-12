#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Offline tests of bin/taxonomybackbonebuild.py and bin/taxonomybackbonecheck.py.

Run: python3 tests/bin/test_taxonomybackbone.py

taxonomybackbone/col_mini.txtree is the Catalogue of Life TextTree of 2026-12-04
(https://download.checklistbank.org/col/monthly/2026-12-04_txtree.zip) cut down to the
genus and species lines of the names below and their ancestors, metadata.yaml the
provenance of that release, and coldp_sample.tsv rows of the same names in a ColDP export
of COL26.10 with the flattened classification. Nothing touches the network.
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
    table, info = TMP / f'{name}.names.tsv.gz', TMP / f'{name}.info.tsv'
    p = subprocess.run([sys.executable, str(BIN / 'taxonomybackbonebuild.py'), str(archive), str(table), str(info)],
                       capture_output=True, text=True)
    return p, table, info


def run(rows, backbone, *extra, info='', ranks='genus'):
    """(exit code, output rows, decision rows by genus, warnings, summary, stderr), checking `ranks`."""
    d = Path(tempfile.mkdtemp(dir=TMP))
    (d / 'in.tsv').write_text(''.join(f'{n}\t{l}\n' for n, l in rows))
    p = subprocess.run([sys.executable, str(BIN / 'taxonomybackbonecheck.py'), '--taxonomy', str(d / 'in.tsv'),
                        '--backbone', str(backbone), '--info', str(info), '--output', str(d / 'out.tsv'),
                        '--genus-table', str(d / 'genera.tsv'), '--warnings', str(d / 'warnings.txt'), '--summary', str(d / 'summary.txt'),
                        '--unresolved-pattern', r'(?i)[ _]spp?[.]?$|Incertae[ _]sedis|^unidentified', '--check-ranks', ranks, *extra],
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
check('the name table has the documented header',
      lines[0].split('\t') == ['name', 'rank', 'kingdom', 'status', 'accepted_name', 'classification', 'id'])
check('an accepted genus carries its placement from the tree',
      'Leichhardtia\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;family:Apocynaceae\t' in lines)
check('a synonym carries its accepted name and the accepted placement',
      'Swartzia\tgenus\tPlantae\tsynonym\tDistichium\tphylum:Bryophyta;class:Bryopsida;order:Distichiales;family:Distichiaceae\t' in lines)
check('a ? genus is provisionally accepted', any(l.startswith('Moolgarda\tgenus\tAnimalia\tprovisionally accepted') for l in lines))
check('every homonym is a row (Leichhardtia: plant, snail, two synonyms)', sum(l.startswith('Leichhardtia\tgenus\t') for l in lines) == 4)
check('a family and an order are rows, placed above themselves only',
      'Polygalaceae\tfamily\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales\t' in lines
      and 'Fabales\torder\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida\t' in lines)
check('a species is its binomial, placed down to its genus',
      'Hoya carnosa\tspecies\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;family:Apocynaceae;genus:Hoya\t' in lines)
check('a species synonym carries its accepted binomial and that placement',
      'Marsdenia australis\tspecies\tPlantae\tsynonym\tLeichhardtia australis\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;'
      'family:Apocynaceae;genus:Leichhardtia\t' in lines)
info = dict(l.split('\t', 1) for l in INFO.read_text().splitlines())
check('the info file has the release',
      info.get('alias') == 'COL26 Base' and info.get('issued') == '2026-12-04' and info.get('doi') == '10.48580/dgzzv'
      and info.get('format') == 'TextTree')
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
      p.returncode == 0 and 'Leichhardtia\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;family:Apocynaceae\t8RZN6'
      in gzip.open(coldp, 'rt').read())
check('a ColDP species synonym carries its accepted binomial, a family its order',
      'Marsdenia australis\tspecies\tPlantae\tsynonym\tLeichhardtia australis\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;'
      'family:Apocynaceae;genus:Leichhardtia\t8S7FX' in gzip.open(coldp, 'rt').read()
      and 'Apocynaceae\tfamily\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Gentianales\t6L2' in gzip.open(coldp, 'rt').read())
with zipfile.ZipFile(TMP / 'coldp.zip', 'w') as z:
    z.write(DATA / 'coldp_sample.tsv', 'NameUsage.tsv')
    z.writestr('Reference.tsv', 'col:ID\tcol:citation\n')
    z.write(DATA / 'metadata.yaml', 'metadata.yaml')
p, zipped, _ = build(TMP / 'coldp.zip', 'coldp_zip')
check('a zipped ColDP export builds from its NameUsage table, beside its other tables',
      p.returncode == 0 and gzip.open(zipped, 'rt').read() == gzip.open(coldp, 'rt').read())
with zipfile.ZipFile(TMP / 'flat.zip', 'w') as z:
    z.write(DATA / 'coldp_sample.tsv', 'dataset-316595.tsv')
    z.write(DATA / 'metadata.yaml', 'metadata.yaml')
p, flat, _ = build(TMP / 'flat.zip', 'flat')
check('a flattened ChecklistBank export, one table named after its dataset, builds',
      p.returncode == 0 and gzip.open(flat, 'rt').read() == gzip.open(coldp, 'rt').read())
bad = TMP / 'bad.txt'
bad.write_text('nothing here\n')
check('an archive without a name fails', build(bad, 'bad')[0].returncode != 0)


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

print('\nCheck at genus: kept, corrected at order, review at family')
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
check('one decision row per distinct lineage', len(t['Leichhardtia']) == 2 and lei['rows'] == '1'
      and t['Leichhardtia'][1]['decision'] == 'corrected')
check('the highest rank that differs is named', lei['differs_at'] == 'phylum')
check('the release comes from the info file', lei['release'] == 'COL26 Base (2026-12-04)')
check('Swartzia, filed as a moss, is corrected to Fabaceae',
      t['Swartzia'][0]['decision'] == 'corrected'
      and dict(out)['S1'] == f'{PLANT};o__Fabales;f__Fabaceae;g__Swartzia;s__Swartzia_simplex')
acer = t['Acer'][0]
check('a family difference within one order (Aceraceae, Sapindaceae) goes to review',
      acer['decision'] == 'review' and acer['differs_at'] == 'family' and dict(out)['C1'] == ROWS[7][1])
check('the summary gives coverage and decisions, and nothing is warned',
      'names at genus found (100.0%' in summary and 'corrected 3' in summary and not warn)

code, out, t, *_ = run([r for r in ROWS if r[0] != 'A1'], TABLE)
check('a backbone placement the input does not use goes to review, unchanged',
      t['Swartzia'][0]['decision'] == 'review' and 'is in the taxonomy' in t['Swartzia'][0]['reason']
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

code, out, t, *_ = run([('R1', 'k__Rhodoplantae;p__Anthophyta;c__Eudicotyledonae;o__Rosales;f__Moraceae;g__Morus')], TABLE)
check("UNITE's own kingdom names declare a CoL kingdom (Rhodoplantae: Plantae)",
      t['Morus'][0]['kingdom'] == 'Plantae' and 'no declared kingdom' not in t['Morus'][0]['reason'])
code, out, t, *_ = run([('Y1', f'{PLANT};o__Fabales;f__Fabaceae;g__Abarema;s__Hoya_carnosa')], TABLE, ranks='all')
check('a binomial that contradicts the genus of its own lineage is listed for review',
      t['Abarema'][0]['decision'] == 'review' and 'does not fit the genus' in t['Abarema'][0]['reason'] and out[0][1].endswith('s__Hoya_carnosa'))

print('\nSkips')
GTDB = [('G1', 'd__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus;s__Bacillus_subtilis')]
code, out, t, warn, summary, _ = run(GTDB, TABLE)
check('GTDB lineages are prokaryotes: skipped, nothing to check',
      code == 0 and out == GTDB and t['Bacillus'][0]['decision'] == 'skipped' and 'nothing to check' in summary and not warn)
code, out, t, warn, summary, _ = run(ROWS + GTDB, TABLE)
check('a GTDB lineage among plants is skipped alone, the plants are still checked',
      t['Bacillus'][0]['decision'] == 'skipped' and t['Leichhardtia'][0]['decision'] == 'corrected' and out[-1] == GTDB[0])
SILVA = [('V1', 'd__Eukaryota;p__Tracheophyta;c__Magnoliopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia;s__Leichhardtia_australis')]
code, out, t, *_ = run(SILVA, TABLE, '--min-coverage', '0')
check('a d__Eukaryota lineage (SILVA) is checked', t['Leichhardtia'][0]['decision'] != 'skipped')
GENUS_LAST = [('W1', 'Eukaryota;Archaeplastida;Pinales;Cupressaceae;Leichhardtia'), ('W2', 'Eukaryota;Archaeplastida;Fabales;Fabaceae;Abarema')]
code, out, t, warn, summary, _ = run(GENUS_LAST, TABLE)
check('lineages whose ranks are unknown: nothing checked, and warned', out == GENUS_LAST and 'are unknown' in warn and not summary)
DEEP = [('D1', 'Viridiplantae;Coniferophyta;Pinopsida;Pinales;Cupressaceae;Leichhardtia;Leichhardtia australis'),
        ('D2', 'Viridiplantae;Anthophyta;Eudicotyledonae;Gentianales;Apocynaceae;Hoya;Hoya carnosa')]
RANKS = ('--ranks', 'kingdom,phylum,class,order,family,genus,species', '--min-coverage', '0')
code, out, t, *_ = run(DEEP, TABLE, *RANKS)
check('positional ranks of one depth are corrected in place', t['Leichhardtia'][0]['decision'] == 'corrected'
      and out[0][1] == 'Viridiplantae;Anthophyta;Eudicotyledonae;Gentianales;Apocynaceae;Leichhardtia;Leichhardtia australis')
SHALLOW = [('D1', 'Viridiplantae;Pinopsida;Pinales;Cupressaceae;Leichhardtia;Leichhardtia australis'), DEEP[1]]
code, out, t, *_ = run(SHALLOW, TABLE, '--ranks', 'kingdom,class,order,family,genus,species', '--min-coverage', '0')
check('a correction that would change the lineage depth is left for review',
      t['Leichhardtia'][0]['decision'] == 'review' and out == SHALLOW)
TRIBE = [('T1', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;t__Callitrideae;g__Leichhardtia;s__Leichhardtia_australis'),
         ('T2', f'{PLANT};o__Gentianales;f__Apocynaceae;g__Hoya;s__Hoya_carnosa')]
code, out, t, *_ = run(TRIBE, TABLE, '--min-coverage', '0')
check('a rank between family and genus is never dropped: review, not rewritten',
      t['Leichhardtia'][0]['decision'] == 'review' and out == TRIBE)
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
check('the skipped row says what it would have been', 'was review' in t['Leichhardtia'][0]['reason'])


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


print('\nCheck at every rank')
POLY = [('P1', f'{PLANT};o__Polygalales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris'), ROWS[0]]
code, out, t, *_ = run(POLY, TABLE, ranks='genus')
check('checking the genus only, Polygala in its family is kept', t['Polygala'][0]['decision'] == 'kept' and out == POLY)
code, out, t, *_ = run(POLY, TABLE, ranks='all')
check('checking every rank, Polygalaceae moves under Fabales', t['Polygala'][0]['decision'] == 'corrected'
      and t['Polygala'][0]['differs_at'] == 'order' and t['Polygala'][0]['anchor_rank'] == 'species')
check('in the input\'s own lineage of Fabales: its phylum and class are kept',
      dict(out)['P1'] == f'{PLANT};o__Fabales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris')
code, out, t, *_ = run(ROWS, TABLE, ranks='all')
check('checking every rank, a family difference within one order (Acer) is corrected',
      t['Acer'][0]['decision'] == 'corrected' and dict(out)['C1'] == f'{PLANT};o__Sapindales;f__Sapindaceae;g__Acer;s__Acer_campestre')
check('Leichhardtia is corrected from its species as from its genus',
      t['Leichhardtia'][0]['decision'] == 'corrected' and t['Leichhardtia'][0]['anchor_rank'] == 'species'
      and dict(out)['L1'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis')
code, out, t, *_ = run(POLY, TABLE, ranks='family,order')
check('a list of ranks anchors on the finest of them', t['Polygala'][0]['anchor_rank'] == 'family'
      and t['Polygala'][0]['decision'] == 'corrected')
code, *_, err = run(POLY, TABLE, ranks='genus,tribe')
check('an unknown rank to check is refused', code != 0 and '--check-ranks' in err)

MARS = [('H1', ROWS[1][1]), ('M2', f'{PLANT};o__Gentianales;f__Apocynaceae;g__Marsdenia;s__Marsdenia_australis')]
code, out, t, *_ = run(MARS, TABLE, ranks='all')
check('a species synonym whose accepted name shares the family is followed, genus and species renamed',
      t['Marsdenia'][0]['decision'] == 'corrected' and t['Marsdenia'][0]['anchor_status'] == 'synonym'
      and dict(out)['M2'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis')
FAR = [('M3', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Marsdenia;s__Marsdenia_australis')]
code, out, t, *_ = run(FAR, TABLE, '--min-coverage', '0', ranks='all')
check('a species synonym whose accepted name shares no family, order or class: review, unchanged',
      t['Marsdenia'][0]['decision'] == 'review' and 'shares no family, order or class' in t['Marsdenia'][0]['reason'] and out == FAR)
STIP = [('T1', f'{PLANT};o__Gentianales;f__Rubiaceae;g__Stipularia'), ROWS[1]]
code, out, t, *_ = run(STIP, TABLE, '--min-coverage', '0', ranks='all')
check('a genus known only as synonyms elsewhere (Stipularia) is never moved there',
      t['Stipularia'][0]['decision'] == 'review' and dict(out)['T1'] == STIP[0][1])
code, out, t, *_ = run([('F1', 'k__Fungi;p__Ascomycota;c__Sordariomycetes;o__Hypocreales;f__Nectriaceae;g__Morus')],
                       TABLE, '--min-coverage', '0', ranks='all')
check('checking every rank, Morus declared a fungus still never leaves its kingdom',
      t['Morus'][0]['decision'] == 'not_found' and 'only in Animalia, Plantae' in t['Morus'][0]['reason'])
GOOD = f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis'
ONE = [('W1', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia;s__Leichhardtia_australis'),
       ('G1', GOOD), ('G2', GOOD), ROWS[1]]
code, out, t, *_ = run(ONE, TABLE, ranks='all')
check('one misplaced lineage among correct ones of the same genus is corrected, not hidden by them',
      dict(out)['W1'] == GOOD and [r for r in t['Leichhardtia'] if r['source_lineage'] == ONE[0][1]][0]['decision'] == 'corrected')
MOVED = [('X1', f'{PLANT};o__Gentianales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris'), ROWS[0], POLY[0]]
code, out, t, *_ = run(MOVED, TABLE, ranks='all')
check("a family filed under an order the backbone does not give, when the backbone's order is in the input, is moved",
      dict(out)['X1'] == f'{PLANT};o__Fabales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris')
UNKNOWN = TMP / 'unknown_order.tsv'
UNKNOWN.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
                   'Lejeunea\tgenus\tPlantae\taccepted\t\tphylum:Marchantiophyta;class:Jungermanniopsida;order:Lejeuneales;family:Lejeuneaceae\t\n'
                   'Lejeunea cavifolia\tspecies\tPlantae\taccepted\t\tphylum:Marchantiophyta;class:Jungermanniopsida;order:Lejeuneales;family:Lejeuneaceae;genus:Lejeunea\t\n')
LIVER = 'k__Viridiplantae;p__Marchantiophyta;c__Jungermanniopsida;o__Jubulales;f__Lejeuneaceae;g__Lejeunea;s__Lejeunea_cavifolia'
LEJ = [('J1', f'{PLANT};o__Asterales;f__Lejeuneaceae;g__Lejeunea;s__Lejeunea_cavifolia'), ('J2', LIVER), ('J3', LIVER)]
code, out, t, *_ = run(LEJ, UNKNOWN, ranks='all')
check("when the backbone's order is not in the input's vocabulary, the family takes the input's usual lineage",
      dict(out)['J1'] == LIVER and dict(out)['J2'] == LIVER)
FRUL = TMP / 'frullania.tsv'
FRUL.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
                'Frullaniaceae\tfamily\tPlantae\taccepted\t\tphylum:Marchantiophyta;class:Jungermanniopsida;order:Frullaniales\t\n')
JUB = [('F1', 'k__Viridiplantae;p__Marchantiophyta;c__Jungermanniopsida;o__Jubulales;f__Frullaniaceae;g__Frulania')]
code, out, t, *_ = run(JUB, FRUL, '--min-coverage', '0', ranks='all')
check("a rank above the genus never takes a backbone name the input lacks (Jubulales stays): review",
      t['Frulania'][0]['decision'] == 'review' and 'Frullaniales is not a order of the input' in t['Frulania'][0]['reason'] and out == JUB)
OWN = TMP / 'own.tsv'
OWN.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
               'Oldgenus\tgenus\tPlantae\tsynonym\tNewgenus\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n'
               'Newgenus\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n'
               'Abarema\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n')
OLD = [('O1', f'{PLANT};o__Fabales;f__Fabaceae;g__Oldgenus;s__Oldgenus_alba'), ('A1', f'{PLANT};o__Fabales;f__Fabaceae;g__Abarema')]
code, out, t, *_ = run(OLD, OWN, ranks='all')
check('a genus synonym followed would leave the species in the old genus: review, unchanged',
      t['Oldgenus'][0]['decision'] == 'review' and 'does not fit the genus Newgenus' in t['Oldgenus'][0]['reason'] and out == OLD)
code, out, t, *_ = run(OLD[1:] + [('O2', f'{PLANT};o__Fabales;f__Fabaceae;g__Oldgenus')], OWN, ranks='all')
check('without a species, the genus synonym is followed', dict(out)['O2'] == f'{PLANT};o__Fabales;f__Fabaceae;g__Newgenus')


print('\nEdge cases')
code, out, t, warn, summary, _ = run([], TABLE)
check('an empty taxonomy gives empty outputs and nothing to check', code == 0 and out == [] and not t and 'nothing to check' in summary)
TWICE = [('L1', ROWS[2][1]), ('L3', f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia'),
         ('Z1', f'{PLANT};o__Fabales;f__Fabaceae;g__Xyzzyella')]
code, out, t, warn, summary, _ = run(TWICE, TABLE, '--min-coverage', '0')
check('a genus filed in two lineages is judged twice but counted once in the coverage',
      len(t['Leichhardtia']) == 2 and '1/2 names at genus found' in summary)
d = Path(tempfile.mkdtemp(dir=TMP))
with gzip.open(d / 'in.tax.gz', 'wt') as fh:
    fh.write(''.join(f'{n}\t{l}\r\n' for n, l in ROWS))
p = subprocess.run([sys.executable, str(BIN / 'taxonomybackbonecheck.py'), '--taxonomy', str(d / 'in.tax.gz'), '--backbone', str(TABLE),
                    '--info', str(INFO), '--output', str(d / 'out.tsv'), '--genus-table', str(d / 'g.tsv'),
                    '--warnings', str(d / 'w.txt'), '--summary', str(d / 's.txt')], capture_output=True, text=True)
names = [l.split('\t', 1)[0] for l in open(d / 'out.tsv').read().splitlines()]
check('a gzipped taxonomy with CRLF line ends keeps every name, in order', p.returncode == 0 and names == [n for n, _ in ROWS])
bad_coldp = TMP / 'bad_coldp.tsv'
bad_coldp.write_text('col:ID\tcol:rank\tcol:status\tcol:scientificName\nX1\tgenus\taccepted\tAbarema\n')
p, *_ = build(bad_coldp, 'bad_coldp')
check('a ColDP export without the flattened classification fails with a clear message',
      p.returncode != 0 and 'flattened classification' in p.stderr)


shutil.rmtree(TMP)
print(f"\n{'PASSED' if failed == 0 else 'FAILED'} {passed}/{passed + failed}")
sys.exit(0 if failed == 0 else 1)
