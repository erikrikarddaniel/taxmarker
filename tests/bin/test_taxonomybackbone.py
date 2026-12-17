#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Offline tests of bin/taxonomybackbonebuild.py and bin/taxonomybackbonecheck.py.

Run: python3 tests/bin/test_taxonomybackbone.py, with gnparser (bioconda::gnparser) on the PATH.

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
                        '--decisions', str(d / 'genera.tsv'), '--warnings', str(d / 'warnings.txt'), '--summary', str(d / 'summary.txt'),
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
      lines[0].split('\t') == ['name', 'rank', 'kingdom', 'status', 'accepted_name', 'classification', 'id', 'extinct'])
EXTINCT = {l.split('\t')[0] for l in lines if l.endswith('\ttrue')}
lines = [l.rsplit('\t', 1)[0] for l in lines]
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
      and info.get('format') == 'TextTree' and info.get('table_version') == '1')
p, plain, _ = build(DATA / 'col_mini.txtree', 'plain')
check('a plain TextTree builds the same table', p.returncode == 0
      and [l.rsplit('\t', 1)[0] for l in gzip.open(plain, 'rt').read().splitlines()] == lines)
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
# The ranks up to the order: most cases are about them, and leave the ranks above as written.
TO_ORDER = 'species,genus,family,order'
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
_, alone_out, alone, *_ = run(ROWS[2:4], TABLE, '--min-coverage', '0')
check('alone, with no Gentianales in the input to move it to, Leichhardtia goes to review, unchanged',
      alone['Leichhardtia'][0]['decision'] == 'review' and alone_out == ROWS[2:4])
ALONE = [('L3', f'{PLANT};o__Pinales;f__Cupressaceae;g__Leichhardtia;s__Leichhardtia_australis')]
_, alone_out, alone, *_ = run(ALONE, TABLE, '--min-coverage', '0', ranks=TO_ORDER)
check('so it does when the ranks above agree with the backbone, all ranks checked',
      alone['Leichhardtia'][0]['decision'] == 'review' and 'Gentianales, not a name of the taxonomy' in alone['Leichhardtia'][0]['reason']
      and alone_out == ALONE)
_, alone_out, alone, *_ = run(ALONE, TABLE, '--min-coverage', '0')
check('and with the genus only checked', alone['Leichhardtia'][0]['decision'] == 'review' and alone_out == ALONE)
CUT = [('C2', f'{PLANT};o__Sapindales;f__Aceraceae;g__Acer;s__Acer_campestre')]
_, cut_out, cut, *_ = run(CUT, TABLE, '--min-coverage', '0', ranks=TO_ORDER)
check('a family the backbone has as a synonym of its own is kept, and said', cut['Acer'][0]['decision'] == 'kept' and cut_out == CUT
      and cut['Acer'][0]['reason'] == 'the backbone agrees; family: Aceraceae, Sapindaceae in the backbone')
CUT = [('C3', f'{PLANT};o__Sapindales;f__Rutaceae;g__Acer;s__Acer_campestre')]
_, cut_out, cut, *_ = run(CUT, TABLE, '--min-coverage', '0', ranks=TO_ORDER)
check('another family of the same order goes to review, unchanged', cut['Acer'][0]['decision'] == 'review' and cut_out == CUT)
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
check('Bacillus under a plant order, its kingdom undetermined (Plantae by its order, Animalia by its genus): review, unchanged',
      t['Bacillus'][0]['decision'] == 'review' and 'several' in t['Bacillus'][0]['reason'] and out == [('P1', f'{PLANT};o__Rosales;f__Rosaceae;g__Bacillus')])
code, out, t, *_ = run([('P2', 'k__Plantae;p__Anthophyta;c__Eudicotyledonae;o__Rosales;f__Rosaceae;g__Bacillus')], TABLE, '--min-coverage', '0')
check('Bacillus declared a plant (k__Plantae) is not found', t['Bacillus'][0]['decision'] == 'not_found')
code, out, t, *_ = run([('X1', 'Bacteria;Bacillota;Bacilli;Caryophanales;Bacillaceae;Bacillus;Bacillus_subtilis')], TABLE)
check('a prokaryote is skipped', t['Bacillus'][0]['decision'] == 'skipped' and 'prokaryote' in t['Bacillus'][0]['reason'])

code, out, t, *_ = run([('R1', 'k__Rhodoplantae;p__Anthophyta;c__Eudicotyledonae;o__Rosales;f__Moraceae;g__Morus')], TABLE)
check("a kingdom name the CoL lacks (Rhodoplantae) declares nothing: the kingdom is the one of Rosales and Moraceae",
      t['Morus'][0]['kingdom'] == 'Plantae' and t['Morus'][0]['kingdom_source'] == 'backbone' and t['Morus'][0]['decision'] == 'kept')
code, out, t, *_ = run([('Y1', f'{PLANT};o__Fabales;f__Fabaceae;g__Abarema;s__Hoya_carnosa')], TABLE, ranks=TO_ORDER)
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
NO_DOMAIN = [('B1', 'p__Bacillota;c__Bacilli;o__Caryophanales;f__Bacillaceae;g__Bacillus')]
code, out, t, *_ = run(NO_DOMAIN, TABLE, '--min-coverage', '0')
check('a prokaryote without its domain, placed among the prokaryotes by the backbone, is skipped',
      t['Bacillus'][0]['decision'] == 'skipped' and t['Bacillus'][0]['kingdom'] == 'Bacillati' and out == NO_DOMAIN)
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
check('the input family picks the cichlid among homonyms; provisional there and a synonym of Tilapia, it goes to review',
      t['Chromis'][0]['backbone_lineage'].endswith('family:Cichlidae;genus:Chromis') and t['Chromis'][0]['decision'] == 'review'
      and 'no accepted usage' in t['Chromis'][0]['reason'])
UNPREFIXED = [('U1', 'Eukaryota;Pinophyta;Pinopsida;Pinales;Cupressaceae;Leichhardtia;Leichhardtia_australis')]
code, out, t, *_ = run(UNPREFIXED, TABLE)
check('no declared kingdom: the backbone places the species, genus and family in Plantae',
      t['Leichhardtia'][0]['kingdom'] == 'Plantae' and t['Leichhardtia'][0]['kingdom_source'] == 'backbone')
check('the backbone family, absent from the input, leaves it for review',
      t['Leichhardtia'][0]['decision'] == 'review' and 'is in the taxonomy' in t['Leichhardtia'][0]['reason'])
code, out, t, *_ = run(UNPREFIXED, TABLE, '--kingdom', 'Plantae')
check('unprefixed ranks: the genus is found from the binomial, --kingdom declares it',
      t['Leichhardtia'][0]['kingdom'] == 'Plantae' and t['Leichhardtia'][0]['kingdom_source'] == 'option'
      and t['Leichhardtia'][0]['decision'] != 'skipped')


print('\nCheck at every rank')
POLY = [('P1', f'{PLANT};o__Polygalales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris'), ROWS[0]]
code, out, t, *_ = run(POLY, TABLE, ranks='genus')
check('checking the genus only, Polygala in its family is kept', t['Polygala'][0]['decision'] == 'kept' and out == POLY)
code, out, t, *_ = run(POLY, TABLE, ranks=TO_ORDER)
check('checking every rank, Polygalaceae moves under Fabales', t['Polygala'][0]['decision'] == 'corrected'
      and t['Polygala'][0]['differs_at'] == 'order' and t['Polygala'][0]['anchor_rank'] == 'species')
check('in the input\'s own lineage of Fabales: its phylum and class are kept',
      dict(out)['P1'] == f'{PLANT};o__Fabales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris')
code, out, t, *_ = run(ROWS, TABLE, ranks=TO_ORDER)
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
code, *_, err = run(POLY, TABLE, ranks='phylum,kingdom')
check('ranks no lineage can be found by alone are refused', code != 0 and 'found by' in err)

print('\nCheck every rank: the class, phylum and kingdom follow the backbone')
TPL = 'k__Plantae;p__Tracheophyta;c__Magnoliopsida'
code, out, t, *_ = run(ROWS[:1], TABLE, ranks='all')
check('Eudicotyledonae, the input\'s own class, becomes the backbone\'s Magnoliopsida, and so up to the kingdom',
      t['Abarema'][0]['decision'] == 'renamed' and t['Abarema'][0]['differs_at'] == 'kingdom'
      and 'class: Eudicotyledonae -> Magnoliopsida' in t['Abarema'][0]['reason']
      and dict(out)['A1'] == f'{TPL};o__Fabales;f__Fabaceae;g__Abarema;s__Abarema_cochliacarpos')
code, out, t, *_ = run([('A2', f'{TPL};o__Fabales;f__Fabaceae;g__Abarema')], TABLE, ranks='all')
check('a lineage written with the backbone\'s names is kept', t['Abarema'][0]['decision'] == 'kept')
code, out, t, *_ = run(ROWS[:1], TABLE, ranks='genus,class')
check('only the upper ranks checked are renamed',
      dict(out)['A1'] == 'k__Viridiplantae;p__Anthophyta;c__Magnoliopsida;o__Fabales;f__Fabaceae;g__Abarema;s__Abarema_cochliacarpos')
NOFAM = [('A3', f'{PLANT};o__Fabales;f__Fabaceae_fam_Incertae_sedis;g__Abarema')]
code, out, t, *_ = run(NOFAM, TABLE, ranks='all')
check('a lineage whose family is a placeholder still takes the backbone\'s upper names',
      t['Abarema'][0]['decision'] == 'renamed'
      and dict(out)['A3'] == f'{TPL};o__Fabales;f__Fabaceae_fam_Incertae_sedis;g__Abarema')
GNET = 'k__Viridiplantae;p__Gnetophyta;c__Gnetopsida;o__Gnetales;f__Gnetaceae;g__Gnetum'
GNETUM = [('G1', f'{GNET};s__Gnetum_indicum'), ('G2', f'{GNET};s__Gnetum_gnemon'), ('G3', f'{GNET};s__Gnetum_gnemon')]
code, out, t, *_ = run(GNETUM, TABLE, ranks='all')
GPI = 'k__Plantae;p__Tracheophyta;c__Pinopsida;o__Gnetales;f__Gnetaceae;g__Gnetum'
check('Gnetum, renamed or not, ends under one class: Gnetum indicum is Gnetum parvifolium, both in Pinopsida',
      dict(out)['G1'] == f'{GPI};s__Gnetum_parvifolium' and dict(out)['G2'] == dict(out)['G3'] == f'{GPI};s__Gnetum_gnemon')
check('the renamed species is corrected at the species, the others only renamed above the order',
      {r['source_lineage'][-14:]: (r['decision'], r['differs_at']) for r in t['Gnetum']}
      == {'Gnetum_indicum': ('corrected', 'species'), '_Gnetum_gnemon': ('renamed', 'kingdom')})
code, out, t, *_ = run(ROWS[6:8], TABLE, '--min-coverage', '0', ranks='all')
check('a family moved within its order is corrected at the family, not at the kingdom renamed with it',
      t['Acer'][0]['decision'] == 'corrected' and t['Acer'][0]['differs_at'] == 'family')
RUT = [('C3', f'{PLANT};o__Sapindales;f__Rutaceae;g__Acer;s__Acer_campestre')]
code, out, t, *_ = run(RUT, TABLE, '--min-coverage', '0', ranks='all')
check('a lineage listed for review still takes the backbone\'s class, phylum and kingdom, and nothing else',
      t['Acer'][0]['decision'] == 'review' and dict(out)['C3'] == f'{TPL};o__Sapindales;f__Rutaceae;g__Acer;s__Acer_campestre')
MISFIT = [('Y1', f'{PLANT};o__Fabales;f__Fabaceae;g__Abarema;s__Hoya_carnosa'), ROWS[0]]
code, out, t, *_ = run(MISFIT, TABLE, ranks='all')
check('a lineage left for review takes the upper names the other lineages of its genus were given',
      t['Abarema'][0]['decision'] == 'review' and dict(out)['Y1'] == f'{TPL};o__Fabales;f__Fabaceae;g__Abarema;s__Hoya_carnosa'
      and 'other lineages of its genus' in t['Abarema'][0]['reason'])
code, out, t, *_ = run(GNETUM, TABLE, ranks=TO_ORDER)
check('up to the order, the renamed Gnetum keeps the class of the others',
      dict(out)['G1'] == f'{GNET};s__Gnetum_parvifolium' and dict(out)['G2'] == GNETUM[1][1])

MARS = [('H1', ROWS[1][1]), ('M2', f'{PLANT};o__Gentianales;f__Apocynaceae;g__Marsdenia;s__Marsdenia_australis')]
code, out, t, *_ = run(MARS, TABLE, ranks=TO_ORDER)
check('a species synonym whose accepted name shares the family is followed, genus and species renamed',
      t['Marsdenia'][0]['decision'] == 'corrected' and t['Marsdenia'][0]['anchor_status'] == 'synonym'
      and dict(out)['M2'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis')
code, out, t, *_ = run(MARS, TABLE, ranks='all')
check('every rank checked, a species synonym is followed as up to the order, the upper ranks renamed',
      t['Marsdenia'][0]['decision'] == 'corrected'
      and dict(out)['M2'] == f'k__Plantae;p__Tracheophyta;c__Magnoliopsida;o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis')
FAR = [('M3', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Marsdenia;s__Marsdenia_australis')]
code, out, t, *_ = run(FAR, TABLE, '--min-coverage', '0', ranks=TO_ORDER)
check('a species synonym whose accepted name shares no family, order or class: review, unchanged',
      t['Marsdenia'][0]['decision'] == 'review' and 'shares no family, order or class' in t['Marsdenia'][0]['reason'] and out == FAR)
STIP = [('T1', f'{PLANT};o__Gentianales;f__Rubiaceae;g__Stipularia'), ROWS[1]]
code, out, t, *_ = run(STIP, TABLE, '--min-coverage', '0', ranks=TO_ORDER)
check('a genus known only as synonyms elsewhere (Stipularia) is never moved there',
      t['Stipularia'][0]['decision'] == 'review' and dict(out)['T1'] == STIP[0][1])
code, out, t, *_ = run([('F1', 'k__Fungi;p__Ascomycota;c__Sordariomycetes;o__Hypocreales;f__Nectriaceae;g__Morus')],
                       TABLE, '--min-coverage', '0', ranks=TO_ORDER)
check('checking every rank, Morus declared a fungus still never leaves its kingdom',
      t['Morus'][0]['decision'] == 'not_found' and 'only in Animalia, Plantae' in t['Morus'][0]['reason'])
GOOD = f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis'
ONE = [('W1', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia;s__Leichhardtia_australis'),
       ('G1', GOOD), ('G2', GOOD), ROWS[1]]
code, out, t, *_ = run(ONE, TABLE, ranks=TO_ORDER)
check('one misplaced lineage among correct ones of the same genus is corrected, not hidden by them',
      dict(out)['W1'] == GOOD and [r for r in t['Leichhardtia'] if r['source_lineage'] == ONE[0][1]][0]['decision'] == 'corrected')
MOVED = [('X1', f'{PLANT};o__Gentianales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris'), ROWS[0], POLY[0]]
code, out, t, *_ = run(MOVED, TABLE, ranks=TO_ORDER)
check("a family filed under an order the backbone does not give, when the backbone's order is in the input, is moved",
      dict(out)['X1'] == f'{PLANT};o__Fabales;f__Polygalaceae;g__Polygala;s__Polygala_vulgaris')
UNKNOWN = TMP / 'unknown_order.tsv'
UNKNOWN.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
                   'Lejeunea\tgenus\tPlantae\taccepted\t\tphylum:Marchantiophyta;class:Jungermanniopsida;order:Lejeuneales;family:Lejeuneaceae\t\n'
                   'Lejeunea cavifolia\tspecies\tPlantae\taccepted\t\tphylum:Marchantiophyta;class:Jungermanniopsida;order:Lejeuneales;family:Lejeuneaceae;genus:Lejeunea\t\n')
LIVER = 'k__Viridiplantae;p__Marchantiophyta;c__Jungermanniopsida;o__Jubulales;f__Lejeuneaceae;g__Lejeunea;s__Lejeunea_cavifolia'
LEJ = [('J1', f'{PLANT};o__Asterales;f__Lejeuneaceae;g__Lejeunea;s__Lejeunea_cavifolia'), ('J2', LIVER), ('J3', LIVER)]
code, out, t, *_ = run(LEJ, UNKNOWN, ranks=TO_ORDER)
check("when the backbone's order is not in the input's vocabulary, the family takes the input's usual lineage",
      dict(out)['J1'] == LIVER and dict(out)['J2'] == LIVER)
FRUL = TMP / 'frullania.tsv'
FRUL.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
                'Frullaniaceae\tfamily\tPlantae\taccepted\t\tphylum:Marchantiophyta;class:Jungermanniopsida;order:Frullaniales\t\n')
JUB = [('F1', 'k__Viridiplantae;p__Marchantiophyta;c__Jungermanniopsida;o__Jubulales;f__Frullaniaceae;g__Frulania')]
code, out, t, *_ = run(JUB, FRUL, '--min-coverage', '0', ranks=TO_ORDER)
check("a rank above the genus never takes a backbone name the input lacks (Jubulales stays): review",
      t['Frulania'][0]['decision'] == 'review' and 'Frullaniales is not an order of the input' in t['Frulania'][0]['reason'] and out == JUB)
OWN = TMP / 'own.tsv'
OWN.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
               'Fabaceae\tfamily\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales\t\n'
               'Oldgenus\tgenus\tPlantae\tsynonym\tNewgenus\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n'
               'Newgenus\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n'
               'Abarema\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n')
OLD = [('O1', f'{PLANT};o__Fabales;f__Fabaceae;g__Oldgenus;s__Oldgenus_alba'), ('A1', f'{PLANT};o__Fabales;f__Fabaceae;g__Abarema')]
code, out, t, *_ = run(OLD, OWN, ranks=TO_ORDER)
check('a genus synonym followed would leave the species in the old genus: review, unchanged',
      t['Oldgenus'][0]['decision'] == 'review' and 'does not fit the genus Newgenus' in t['Oldgenus'][0]['reason'] and out == OLD)
code, out, t, *_ = run(OLD[1:] + [('O2', f'{PLANT};o__Fabales;f__Fabaceae;g__Oldgenus')], OWN, ranks=TO_ORDER)
check('without a species, the genus synonym is followed', dict(out)['O2'] == f'{PLANT};o__Fabales;f__Fabaceae;g__Newgenus')


FUNGI = 'k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__Russulales;f__Russulaceae'
RANUN = f'{PLANT};o__Ranunculales;f__Ranunculaceae'


def one(lineage, *extra, ranks=TO_ORDER, table=None):
    """The decision row and output lineage of a single lineage, at --min-coverage 0."""
    code, out, t, *_ = run([('N1', lineage)], table or TABLE, '--min-coverage', '0', *extra, ranks=ranks)
    return next(iter(t.values()))[0], out[0][1]


print('\nNames read by gnparser')
for written, what in [('s__Mentha_x_piperita', 'an x'), ('s__Mentha_×_piperita', 'a ×'), ('s__Mentha_×piperita', 'a glued ×')]:
    row, _ = one(f'{PLANT};o__Lamiales;f__Lamiaceae;g__Mentha;{written}')
    check(f'a named hybrid written with {what} is the CoL species', row['anchor_rank'] == 'species' and row['decision'] == 'kept')
row, _ = one(f'{PLANT};o__Lamiales;f__Lamiaceae;g__Mentha;s__Mentha_aquatica_×_Mentha_spicata')
check('a hybrid formula is a placeholder: the genus is the anchor', row['anchor_rank'] == 'genus')
for written in ['s__Russula_cf._azurea', 's__Russula_aff._azurea', 's__Russula_sp._OTU_I01', 's__Russula_sp._LV-2018',
                's__Russula_F123', 's__uncultured_fungus', 's__unknown_Russula', 's__NA', 's__environmental_sample']:
    row, out = one(f'{FUNGI};g__Russula;{written}')
    check(f'{written[3:]} is a placeholder species: anchored on the genus, unchanged',
          row['anchor_rank'] == 'genus' and row['decision'] == 'kept' and out.endswith(written))
row, _ = one(f'{FUNGI};g__Russula;s__azurea')
check('an epithet given alone follows its genus', row['anchor_rank'] == 'species' and row['decision'] == 'kept')
row, out = one(f'{RANUN};g__Pulsatilla;s__Pulsatilla_halleri_subsp._halleri')
check('an infraspecific name is checked as its species, and kept as written',
      row['anchor'] == 'Pulsatilla halleri' and row['decision'] == 'kept' and out.endswith('s__Pulsatilla_halleri_subsp._halleri'))
row, _ = one(f'{FUNGI};g__Russula (Schaeff.) Pers.;s__Russula_azurea Bres.')
check('authorship is left out of the genus and the species', row['anchor'] == 'Russula azurea' and row['decision'] == 'kept')
row, _ = one(f'{FUNGI};g__uncultured;s__uncultured_fungus', ranks='genus,species')
check('only placeholders at the checked ranks (uncultured): skipped', row['decision'] == 'skipped' and 'placeholder' in row['reason'])
row, _ = one(f'{PLANT};o__Gentianales;f__apocynaceae;g__Hoya;s__Hoya_carnosa')
check('a name written in lower case (UNITE\'s f__watanabeaceae) is read and compared',
      row['decision'] == 'kept' and row['reason'] == 'the backbone agrees')
row, _ = one(f'{FUNGI};g__unknown;s__unknown_fungus', ranks='genus,species')
check('words such as unknown are placeholders, capitalised or not', row['decision'] == 'skipped')
row, _ = one(f'{FUNGI};g__Russula;s__Lactarius_azurea')
check('a binomial of another genus still goes to review', row['decision'] == 'review' and 'does not fit the genus' in row['reason'])

print('\nKingdom')
row, _ = one(f'{FUNGI};g__Russula;s__Russula_azurea')
check('a CoL kingdom in the lineage (k__Fungi) declares it', row['kingdom'] == 'Fungi' and row['kingdom_source'] == 'lineage')
row, _ = one('k__Viridiplantae;p__Tracheophyta;c__Magnoliopsida;o__Rosales;f__Moraceae;g__Morus')
check('Morus under Moraceae, no CoL kingdom named: Plantae, inferred', row['kingdom'] == 'Plantae' and row['kingdom_source'] == 'backbone'
      and row['backbone_kingdom'] == 'Plantae' and row['decision'] == 'kept')
row, _ = one('k__Metazoa;p__Chordata;c__Aves;o__Suliformes;f__Sulidae;g__Morus')
check('Morus under Sulidae, no CoL kingdom named: Animalia, inferred', row['kingdom'] == 'Animalia' and row['backbone_kingdom'] == 'Animalia')
row, _ = one('Eukaryota;Tracheophyta;Insignificantopsida;Unknownales;Unknownaceae;Morus', '--ranks', 'domain,phylum,class,order,family,genus')
check('a phylum counts: Tracheophyta and Morus agree on Plantae', row['kingdom'] == 'Plantae')
row, out = one('k__Viridiplantae;p__Unknownophyta;c__Unknownopsida;o__Unknownales;f__Unknownaceae;g__Hoya')
check('one rank alone (the genus) does not settle the kingdom: review, unchanged',
      row['kingdom'] == '' and row['decision'] == 'review' and 'only its genus places it' in row['reason'] and out.endswith('g__Hoya'))
row, _ = one('k__Viridiplantae;p__Unknownophyta;c__Unknownopsida;o__Unknownales;f__Unknownaceae;g__Leichhardtia')
check('a genus in two kingdoms, nothing else known: review', row['decision'] == 'review' and 'several' in row['reason'])
row, _ = one('k__Viridiplantae;p__Unknownophyta;c__Unknownopsida;o__Unknownales;f__Unknownaceae;g__Hoya', '--kingdom', 'Plantae')
check('--kingdom settles it: Hoya is anchored in Plantae', row['kingdom'] == 'Plantae' and row['kingdom_source'] == 'option'
      and row['backbone_kingdom'] == 'Plantae' and 'no declared kingdom' not in row['reason'])
row, out = one('k__Fungi;p__Ascomycota;c__Sordariomycetes;o__Hypocreales;f__Nectriaceae;g__Hoya;s__Hoya_carnosa')
check('a declared kingdom is never left: Hoya filed as a fungus is not found', row['decision'] == 'not_found' and 'only in Plantae' in row['reason'])

print('\nSynonyms and homonyms (CurateMake cases)')
row, out = one(f'{FUNGI};g__Russula;s__Russula_olivascens')
check('Russula olivascens is a synonym of Russula alutacea: renamed', row['decision'] == 'corrected' and out.endswith('s__Russula_alutacea'))
row, out = one(f'{PLANT};o__Ericales;f__Primulaceae;g__Anagallis;s__Anagallis_arvensis')
check('Anagallis arvensis is Lysimachia arvensis: genus and species renamed, family kept',
      row['decision'] == 'corrected' and out == f'{PLANT};o__Ericales;f__Primulaceae;g__Lysimachia;s__Lysimachia_arvensis')
row, out = one(f'{RANUN};g__Anemone;s__Anemone_patens')
check('Anemone patens, a synonym of two species (Hoppe, L.): review, unchanged',
      row['decision'] == 'review' and 'ambiguous' in row['reason'] and out.endswith('s__Anemone_patens'))
row, out = one('k__Metazoa;p__Chordata;c__Actinopteri;o__Mugiliformes;f__Mugilidae;g__Moolgarda')
check('Moolgarda, provisionally accepted and a synonym of Crenimugil: no accepted usage, review',
      row['decision'] == 'review' and 'no accepted usage' in row['reason'] and out.endswith('g__Moolgarda'))
row, _ = one('k__Metazoa;p__Chordata;c__Actinopteri;o__Ovalentaria;f__Pomacentridae;g__Chromis')
check('Chromis in Pomacentridae is accepted there, synonyms elsewhere aside: kept', row['decision'] == 'kept' and row['anchor_status'] == 'accepted')
TIES = TMP / 'ties.tsv'
TIES.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
                'Twin\tgenus\tAnimalia\taccepted\t\tphylum:Chordata;class:Teleostei;order:Firstiformes;family:Firstidae\t\n'
                'Twin\tgenus\tAnimalia\taccepted\t\tphylum:Chordata;class:Teleostei;order:Secondiformes;family:Secondidae\t\n'
                'Secondiformes\torder\tAnimalia\taccepted\t\tphylum:Chordata;class:Teleostei\t\n'
                'Plainname\tgenus\tAnimalia\tsynonym\tAcceptedone\tphylum:Chordata;class:Teleostei;order:Firstiformes;family:Firstidae\t\n'
                'Plainname\tgenus\tAnimalia\tambiguous synonym\tAcceptedtwo\tphylum:Chordata;class:Teleostei;order:Secondiformes;family:Secondidae\t\n'
                'Acceptedone\tgenus\tAnimalia\taccepted\t\tphylum:Chordata;class:Teleostei;order:Firstiformes;family:Firstidae\t\n'
                'Firstidae\tfamily\tAnimalia\taccepted\t\tphylum:Chordata;class:Teleostei;order:Firstiformes\t\n'
                'Orphanidae\tfamily\tAnimalia\taccepted\t\tphylum:Chordata;class:Teleostei\t\n'
                'Orphanus\tgenus\tAnimalia\taccepted\t\tphylum:Chordata;class:Teleostei;family:Orphanidae\t\n')
row, _ = one('k__Animalia;p__Chordata;c__Teleostei;o__Secondiformes;f__Unknownidae;g__Twin', table=TIES)
check('two accepted homonyms, the input family unknown: its order picks one', row['backbone_lineage'].endswith('family:Secondidae;genus:Twin'))
row, out = one('k__Animalia;p__Chordata;c__Teleostei;o__Firstiformes;f__Firstidae;g__Plainname', table=TIES)
check('a plain synonym is followed before an ambiguous one', row['anchor_status'] == 'synonym' and out.endswith('g__Acceptedone'))
row, out = one('k__Animalia;p__Chordata;c__Teleostei;o__Someformes;f__Orphanidae;g__Orphanus', table=TIES)
check('a family the backbone leaves without order (incertae sedis): the input order is kept, not compared',
      row['decision'] == 'kept' and out.endswith('o__Someformes;f__Orphanidae;g__Orphanus'))

print('\nNear names')
row, out = one(f'{FUNGI};g__Russula;s__Russula_azureus')
check('Russula azureus has the stem of Russula azurea: the same species, renamed',
      row['match'] == 'stem' and row['decision'] == 'corrected' and out.endswith('s__Russula_azurea'))
row, out = one(f'{FUNGI};g__Russula;s__Russula_azurae')
check('Russula azurae, a letter from Russula azurea: suggested, review, unchanged',
      row['suggestion'] == 'species Russula azurae: Russula azurea?' and row['decision'] == 'review' and out.endswith('s__Russula_azurae'))
row, out = one(f'{FUNGI};g__Russula;s__Russula_brevis')
check('a species two letters or more from any of its genus is not suggested', not row['suggestion'] and row['decision'] == 'kept')
row, out = one(f'{FUNGI};g__Rusula', ranks='genus')
check('Rusula, a letter from Russula of its family: suggested, not rewritten',
      row['suggestion'] == 'genus Rusula: Russula?' and row['decision'] == 'not_found' and out.endswith('g__Rusula'))
row, out = one(f'{FUNGI};g__Rusula;s__Rusula_azurea')
check('checking every rank, the misspelt genus anchors on its family and goes to review',
      row['anchor_rank'] == 'family' and row['decision'] == 'review' and 'Russula?' in row['suggestion'] and out.endswith('s__Rusula_azurea'))
row, _ = one('k__Animalia;p__Chordata;c__Actinopteri;o__Perciformes;f__Russulaceae;g__Rusula', ranks='genus')
check('a near name is looked for in the declared kingdom only', not row['suggestion'])
VAR = [('V1', 'k__Viridiplantae;p__Coniferophyta;c__Pinopsida;o__Pinales;f__Cupressaceae;g__Leichhardtia;s__Leichhardtia_australis_var._glabra'),
       ('H1', ROWS[1][1])]
code, out, t, *_ = run(VAR, TABLE, ranks=TO_ORDER)
check('a corrected lineage keeps its species as written, variety included',
      t['Leichhardtia'][0]['decision'] == 'corrected'
      and dict(out)['V1'] == f'{PLANT};o__Gentianales;f__Apocynaceae;g__Leichhardtia;s__Leichhardtia_australis_var._glabra')
MOOT = TMP / 'moot.tsv'
MOOT.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
                'Fabales\torder\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida\t\n'
                'Fabaceae\tfamily\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales\t\n'
                'Typogenas\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n'
                'Goodgenus\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n'
                'Typogenus alba\tspecies\tPlantae\tsynonym\tGoodgenus alba\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae;genus:Goodgenus\t\n')
row, out = one(f'{PLANT};o__Fabales;f__Fabaceae;g__Typogenus;s__Typogenus_alba', table=MOOT)
check('a near genus is not suggested when the species is found (it gives the genus): corrected',
      not row['suggestion'] and row['decision'] == 'corrected' and out.endswith('g__Goodgenus;s__Goodgenus_alba'))
row, _ = one(f'{PLANT};o__Fabales;f__Fabaceae;g__Typogenus', table=MOOT)
check('without a species, the near genus is suggested', row['suggestion'] == 'genus Typogenus: Typogenas?' and row['decision'] == 'review')
row, _ = one(f'{PLANT};o__Fabales;f__Fabaceae;g__Tipogenes', table=MOOT)
check('a genus two letters from one of its family is not suggested', not row['suggestion'])
import importlib.util
spec = importlib.util.spec_from_file_location('chk', BIN / 'taxonomybackbonecheck.py')
sys.path.insert(0, str(BIN))
chk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chk)
check('one epithet in its genders is the same epithet; another ending is not',
      chk.same_epithet('silvester', 'silvestris') and chk.same_epithet('acre', 'acer') and chk.same_epithet('minor', 'minus')
      and chk.same_epithet('martinii', 'martini') and chk.same_epithet('glaucocarpa', 'glaucocarpos')
      and not chk.same_epithet('caricis', 'caricae') and not chk.same_epithet('peplis', 'peplus')
      and not chk.same_epithet('alba', 'alba'))
check('distance: one substitution, one transposition, one insertion count one',
      chk.distance('azurea', 'azurae', 2) == 1 and chk.distance('russula', 'rusula', 2) == 1 and chk.distance('alba', 'alva', 2) == 1)
check('distance: farther than the limit is limit + 1', chk.distance('brevipes', 'azurea', 2) == 3 and chk.distance('ab', 'abcdef', 1) == 2)
check('near names: one letter only, every one at that distance',
      chk.near_names('Russila', ['Russula', 'Russola', 'Rassula', 'Russila', 'Lactarius']) == ['Russola', 'Russula']
      and chk.near_names('eucalyptina', ['eucalypti']) == [])
d = Path(tempfile.mkdtemp(dir=TMP))
(d / 'in.tsv').write_text(f'N1\t{FUNGI};g__Russula\n')
p = subprocess.run([sys.executable, str(BIN / 'taxonomybackbonecheck.py'), '--taxonomy', str(d / 'in.tsv'), '--backbone', str(TABLE),
                    '--output', str(d / 'o'), '--decisions', str(d / 'g'), '--warnings', str(d / 'w'), '--summary', str(d / 's')],
                   capture_output=True, text=True, env={'PATH': '/usr/bin:/bin'})
check('without gnparser the check stops and says so', p.returncode != 0 and 'gnparser not found' in p.stderr)

print('\nBuild: fossils, misapplied names, letters')
RAW = gzip.open(TABLE, 'rt').read().splitlines()
check('a fossil name is marked extinct (†Phaseolus Hennig, a green alga), its living homonyms not',
      'Phaseolus\tgenus\tPlantae\taccepted\t\tphylum:Chlorophyta;class:Chlorophyceae;order:Receptaculitales;family:Receptaculitaceae\t\ttrue' in RAW
      and 'Phaseolus\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\t' in RAW)
check('a synonym written auct. is a misapplied name (Ophryotrocha scutella auct.)',
      any(l.startswith('Ophryotrocha scutella\tspecies\tAnimalia\tmisapplied\tOphryotrocha scutellus\t') for l in RAW))
check('names are written in plain letters: a Unicode hyphen and Cyrillic look-alikes are folded',
      any(l.startswith('Neoramulariopsis unguis-cati\tspecies\t') for l in RAW)
      and sum(l.startswith('Pyrenopeziza poae\tspecies\t') for l in RAW) == 2
      and all(l.isascii() for l in RAW))
check('a hybrid sign is left out of a genus and a species (× Triticosecale, Mentha × piperita)',
      any(l.startswith('Triticosecale\tgenus\tPlantae\t') for l in RAW) and any(l.startswith('Mentha piperita\tspecies\t') for l in RAW))
crlf = TMP / 'coldp_crlf.tsv'
crlf.write_bytes((DATA / 'coldp_sample.tsv').read_bytes().replace(b'\n', b'\r\n'))
p, crlf_table, _ = build(crlf, 'coldp_crlf')
check('a ColDP export with CRLF line ends builds the same table', p.returncode == 0
      and gzip.open(crlf_table, 'rt').read() == gzip.open(coldp, 'rt').read())

print('\nSecond review: stems, synonyms, fossils, homonyms in one kingdom')
MYCO = 'k__Fungi;p__Ascomycota;c__Dothideomycetes;o__Mycosphaerellales;f__Mycosphaerellaceae'
row, out = one(f'{MYCO};g__Cercospora;s__Cercospora_caricis')
check('Cercospora caricis (of Carex) is not Cercospora caricae (of Carica): suggested, review, unchanged',
      row['decision'] == 'review' and row['suggestion'] == 'species Cercospora caricis: Cercospora caricae?'
      and out.endswith('g__Cercospora;s__Cercospora_caricis'))
EUPH = f'{PLANT};o__Malpighiales;f__Euphorbiaceae;g__Euphorbia'
row, out = one(f'{EUPH};s__Euphorbia_peplum')
check('two species of one stem in the backbone (peplis, peplus): only suggested',
      row['decision'] == 'review' and 'Euphorbia peplis or Euphorbia peplus' in row['suggestion'] and out.endswith('s__Euphorbia_peplum'))
row, _ = one(f'{EUPH};s__Euphorbia_peplis')
check('Euphorbia peplis itself is found', row['anchor'] == 'Euphorbia peplis' and row['match'] == 'exact')
row, out = one(f'{PLANT};o__Asterales;f__Asteraceae;g__Inula;s__Inula_conyza')
check('Inula conyza, of the stem of the synonym Inula conyzae: never renamed through both',
      row['decision'] == 'review' and out.endswith('s__Inula_conyza'))
STEMSYN = TMP / 'stemsyn.tsv'
STEMSYN.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\n'
                   'Fabales\torder\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida\t\n'
                   'Fabaceae\tfamily\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales\t\n'
                   'Oldgenus\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\n'
                   'Oldgenus albus\tspecies\tPlantae\tsynonym\tNewgenus albus\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;'
                   'family:Fabaceae;genus:Newgenus\t\n')
row, out = one(f'{PLANT};o__Fabales;f__Fabaceae;g__Oldgenus;s__Oldgenus_alba', table=STEMSYN)
check('a stem match that lands on a synonym is not followed: review, unchanged',
      row['match'] == 'stem' and row['decision'] == 'review' and 'two inferences' in row['reason'] and out.endswith('s__Oldgenus_alba'))
row, _ = one('k__Plantae;p__Tracheophyta;c__Magnoliopsida;o__Fabales;f__Unknownaceae;g__Phaseolus')
check('a living genus beats its fossil homonym in the same kingdom (Phaseolus L., not †Phaseolus Hennig)',
      'family:Fabaceae' in row['backbone_lineage'] and 'ambiguous' not in row['reason'])
row, _ = one('k__Plantae;p__Rhodophyta;c__Florideophyceae;o__Ceramiales;f__Delesseriaceae;g__Pteridium')
check('Pteridium in Delesseriaceae is the red alga', row['decision'] == 'kept' and 'family:Delesseriaceae' in row['backbone_lineage'])
row, _ = one('k__Plantae;p__Tracheophyta;c__Polypodiopsida;o__Polypodiales;f__Dennstaedtiaceae;g__Pteridium')
check('Pteridium in Dennstaedtiaceae is the bracken', row['decision'] == 'kept' and 'family:Dennstaedtiaceae' in row['backbone_lineage'])
row, out = one('k__Animalia;p__Annelida;c__Polychaeta;o__Eunicida;f__Dorvilleidae;g__Ophryotrocha;s__Ophryotrocha_scutella')
check('a misapplied name is never followed: review, unchanged',
      row['decision'] == 'review' and 'misapplied' in row['reason'] and out.endswith('s__Ophryotrocha_scutella'))
GENT = f'{PLANT};o__Gentianales;f__Gentianaceae;g__Gentiana'
code, out, t, warn, summary, _ = run([('G1', f'{GENT};s__Gentiana_epichysantha'), ('G2', f'{GENT};s__Gentiana_panthaica')],
                                     TABLE, '--min-coverage', '0', ranks=TO_ORDER)
merged = [r for r in t['Gentiana'] if r['source_lineage'].endswith('epichysantha')][0]
check('a synonym followed onto a species the input also has is flagged as a merge',
      merged['decision'] == 'corrected' and merged['merges'] == 'Gentiana panthaica' and 'merges species' in summary
      and dict(out)['G1'].endswith('s__Gentiana_panthaica'))

print('\nSecond review: what the input writes')
row, out = one(f'{FUNGI};g__Russula;s__Russula_olivascens_var._minor')
check('a variety of a species renamed from a synonym is not renamed with it: review, unchanged',
      row['decision'] == 'review' and 'below the species' in row['reason'] and out.endswith('s__Russula_olivascens_var._minor'))
row, out = one(f'{FUNGI};g__Russula;s__Russula olivascens')
check('a binomial written with a space keeps its space when renamed', row['decision'] == 'corrected'
      and out.endswith('s__Russula alutacea') and 'Russula olivascens -> Russula alutacea' in row['reason'])
row, out = one(f'{FUNGI};g__Russula;s__Russula_olivascens Fr.')
check('the authorship of a renamed species goes with the old name', row['decision'] == 'corrected' and out.endswith('s__Russula_alutacea'))
row2, _ = one('k__Animalia;p__Arthropoda;c__Insecta;o__Coleoptera;f__Carabidae;g__Carabus (Megodontus);s__Carabus_(Megodontus)_violaceus')
check('a genus written with its subgenus (Carabus (Megodontus)) is the genus, the species its binomial',
      row2['anchor'] == 'Carabus violaceus' and row2['decision'] == 'kept')
for written in ['g__×Triticosecale', 'g__x_Triticosecale', 'g__× Triticosecale']:
    row, _ = one(f'k__Plantae;p__Tracheophyta;c__Liliopsida;o__Poales;f__Poaceae;{written}')
    check(f'a nothogenus written {written[3:]} is the backbone genus', row['anchor'] == 'Triticosecale' and row['decision'] == 'kept')
row, _ = one(f'{MYCO};g__Neoramulariopsis;s__Neoramulariopsis_unguis-cati')
row2, _ = one(f'{MYCO};g__Neoramulariopsis;s__Neoramulariopsis_unguis‐cati')
check('a hyphenated epithet is found, whichever dash the input writes',
      row['anchor'] == row2['anchor'] == 'Neoramulariopsis unguis-cati' and row['decision'] == row2['decision'] == 'kept')
row, _ = one('k__Fungi;p__Ascomycota;c__Leotiomycetes;o__Helotiales;f__Pezizellaceae;g__Pyrenopeziza;s__Pyrenopeziza_poae')
check('a name the backbone writes with Cyrillic letters (Pyrenopeziza pоаe) is found from Latin letters',
      row['anchor'] == 'Pyrenopeziza poae')
code, out, t, warn, summary, err = run([('N1', f'{FUNGI};g__Russula;s__Russula_azurea')], TABLE, '--kingdom', 'Fungus')
check('a --kingdom the backbone lacks is refused', code != 0 and 'not a kingdom of the backbone' in err)
code, out, t, *_ = run([('N1', f'{FUNGI};g__Russula;s__Russula_azurea')], TABLE, '--kingdom', 'fungi')
check('--kingdom takes the backbone\'s spelling', t['Russula'][0]['kingdom'] == 'Fungi')
SHORT = TMP / 'short.tsv'
SHORT.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\nRussula\tgenus\tFungi\n')
code, *_, err = run([('N1', f'{FUNGI};g__Russula')], SHORT)
check('a truncated backbone row stops the check with its line number', code != 0 and 'line 2' in err)

print('\nSecond review: other references')
PR2 = [('P1', 'Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Ostreococcus;Ostreococcus_lucimarinus'),
       ('P2', 'Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellophyceae_X;Mamiellophyceae_XX;Mamiellophyceae_XX_sp.')]
code, out, t, warn, *_ = run(PR2, TABLE, '--min-coverage', '0', ranks=TO_ORDER)
check('a PR2 lineage: its genus and family found, the kingdom inferred (Plantae), kept',
      t['Ostreococcus'][0]['kingdom'] == 'Plantae' and t['Ostreococcus'][0]['kingdom_source'] == 'backbone'
      and t['Ostreococcus'][0]['decision'] == 'kept')
check("PR2's _X and _XX_sp. names are placeholders or unknown ranks, never looked up",
      all(r['decision'] == 'skipped' for rows in t.values() for r in rows if r['source_lineage'] == PR2[1][1]))
code, out, t, *_ = run(PR2, TABLE, '--min-coverage', '0', ranks='all')
check('every rank checked, the PR2 lineage, whose upper ranks are not known, is kept and nothing renamed',
      t['Ostreococcus'][0]['decision'] == 'kept' and out == PR2)
MIDORI = [('M1', 'Eukaryota_2759;Chordata_7711;Actinopteri_186623;Salmoniformes_8006;Salmonidae_8015;Salmo_8028;Salmo trutta_8032')]
code, out, t, warn, *_ = run(MIDORI, TABLE)
check('MIDORI lineages, names followed by taxon ids: nothing checked, and the warning says why', code == 0 and out == MIDORI
      and 'are unknown' in warn)
row, _ = one('k__Fungi;p__Basidiomycota;c__Agaricomycetes;o__GS21;f__Russulaceae;g__Russula;s__Russula_azurea')
check("UNITE's GS21 is a placeholder: not compared, the lineage kept", row['decision'] == 'kept')
row, out = one('k__Protozoa;p__Oomycota;c__Peronosporea;o__Peronosporales;f__Peronosporaceae;g__Phytophthora')
check('a kingdom the sources disagree on (Phytophthora declared Protozoa, Chromista in the backbone): not found, never moved',
      row['decision'] == 'not_found' and 'only in Chromista' in row['reason'])
d = Path(tempfile.mkdtemp(dir=TMP))
(d / 'in.tsv').write_bytes(b'N1\t' + ROWS[2][1].encode() + b'\r\n\r\nN2\t' + ROWS[1][1].encode() + b'\r\nnotab\r\n')
p = subprocess.run([sys.executable, str(BIN / 'taxonomybackbonecheck.py'), '--taxonomy', str(d / 'in.tsv'), '--backbone', str(TABLE),
                    '--output', str(d / 'o'), '--decisions', str(d / 'g'), '--warnings', str(d / 'w'), '--summary', str(d / 's'),
                    '--min-coverage', '0'], capture_output=True, text=True)
lines_out = (d / 'o').read_bytes().split(b'\n')
check('CRLF input: no line keeps a carriage return, a corrected one included', p.returncode == 0 and b'\r' not in (d / 'o').read_bytes()
      and b'\r' not in (d / 'g').read_bytes() and lines_out[0].endswith(b'g__Leichhardtia;s__Leichhardtia_australis')
      and b'Apocynaceae' in lines_out[0])
check('a blank line and a line without a tab are written back as they came', lines_out[1] == b'' and lines_out[3] == b'notab')

print('\nThird review')
EDGE = TMP / 'edge.tsv'
EDGE.write_text('name\trank\tkingdom\tstatus\taccepted_name\tclassification\tid\textinct\n'
                'Fabales\torder\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida\t\t\n'
                'Fabaceae\tfamily\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales\t\t\n'
                '\n'
                'Genx\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\t\n'
                'Genw\tgenus\tPlantae\tsynonym\tGenx\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\t\n'
                'Genw\tgenus\tPlantae\tmisapplied\tGenz\tphylum:Tracheophyta;class:Magnoliopsida;order:Rosales;family:Rosaceae\t\t\n'
                'Geny\tgenus\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae\t\ttrue\n'
                'Geny\tgenus\tPlantae\tsynonym\tGenz\tphylum:Tracheophyta;class:Magnoliopsida;order:Rosales;family:Rosaceae\t\t\n'
                'Genx martini\tspecies\tPlantae\taccepted\t\tphylum:Tracheophyta;class:Magnoliopsida;order:Fabales;family:Fabaceae;genus:Genx\t\t\n')
row, _ = one(f'{PLANT};o__Fabales;f__Unknownaceae;g__Genw', table=EDGE)
check('a misapplied usage beside a synonym makes no ambiguity: the synonym is the anchor',
      row['anchor_status'] == 'synonym' and 'ambiguous' not in row['reason'])
row, _ = one(f'{PLANT};o__Fabales;f__Fabaceae;g__Geny', table=EDGE)
check('a fossil the lineage places exactly is kept, not beaten by a synonym elsewhere',
      row['decision'] == 'kept' and row['anchor_status'] == 'accepted')
code, out, t, warn, summary, _ = run([('S1', f'{PLANT};o__Fabales;f__Fabaceae;g__Genx;s__Genx_martinii'),
                                      ('S2', f'{PLANT};o__Fabales;f__Fabaceae;g__Genx;s__Genx_martini')],
                                     EDGE, '--min-coverage', '0', ranks=TO_ORDER)
check('two spellings of one name (martinii, martini) are no merge', not any(r['merges'] for r in t['Genx'])
      and 'merges' not in summary and dict(out)['S1'].endswith('s__Genx_martini'))
check('a blank line in the backbone table is skipped', code == 0)
cut = TMP / 'cut.tsv.gz'
cut.write_bytes(TABLE.read_bytes()[:300])
code, *_, err = run([('N1', f'{FUNGI};g__Russula')], cut)
check('a truncated gzipped table stops the check with a message, not a traceback', code != 0 and 'cannot be read' in err
      and 'Traceback' not in err)
SENSU = TMP / 'sensu.txtree'
SENSU.write_text('Plantae [kingdom]\n  Tracheophyta [phylum]\n    Fabales [order]\n      Fabaceae [family]\n'
                 '        Genx L. [genus]\n          =Genv sensu lato [genus]\n          =Genu sensu Smith [genus]\n')
p, t, _ = build(SENSU, 'sensu')
rows = gzip.open(t, 'rt').read()
check('sensu someone is misapplied, sensu lato is not', '\nGenu\tgenus\tPlantae\tmisapplied\t' in rows and '\nGenv\tgenus\tPlantae\tsynonym\t' in rows)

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
                    '--info', str(INFO), '--output', str(d / 'out.tsv'), '--decisions', str(d / 'g.tsv'),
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
