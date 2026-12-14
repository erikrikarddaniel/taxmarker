#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Turn a Catalogue of Life release into the name table TAXONOMYBACKBONE_CHECK reads.

usage: taxonomybackbonebuild.py ARCHIVE TABLE_OUT INFO_OUT

ARCHIVE is a CoL release as ChecklistBank publishes it, zipped or not, or its http(s)
URL, which is downloaded once into downloaded/ (one GET; the pipeline publishes it next
to the table, so neither is fetched or built again):
  * TextTree (`<date>_txtree.zip` of https://download.checklistbank.org/col/monthly/):
    an indented tree, `Name Authorship [rank]` per line, a synonym prefixed `=` and
    placed under its accepted name, a provisionally accepted name prefixed `?`, an
    extinct one `†`. It has no identifiers, so the `id` column stays empty.
  * ColDP with the flattened classification (a ChecklistBank export with
    "classification": true): one NameUsage TSV with `col:` columns.
TABLE_OUT is the gzipped name table (columns BACKBONE_COLUMNS and BACKBONE_OPTIONAL): one
row per usage of a class, order, family, genus or species name (the binomial, in plain
letters), with its kingdom, status (a synonym whose authorship says `auct.` or `sensu`
someone is `misapplied`), accepted name for a synonym, its accepted placement as
`phylum:..;class:..;...`, and `true` in `extinct` for a fossil name (`†`).
INFO_OUT holds the release's provenance (from the archive's metadata.yaml), one
`key<TAB>value` per line.

TextTree does not tell an ambiguous synonym from a plain one. CoL calls a synonym
ambiguous when it points at several accepted names, and TextTree then lists it under
each of them: the same name and authorship under two parents is written as an
ambiguous synonym. That takes a first pass over the tree.
"""
import gzip
import io
import re
import os
import shutil
import sys
import urllib.request
import zipfile
from taxmarker_common import BACKBONE_COLUMNS, BACKBONE_NAMED, BACKBONE_OPTIONAL, BACKBONE_RANKS, fold, is_any_synonym, opener

LINE = re.compile(r'^( *)([=?†×]*)(.*?)\s*\[([^\]]+)\]\s*$')
# Raised whenever the table built from the same release changes, so that a cached table of
# an older version is built again (isBuilt in subworkflows/local/taxonomy_backbone).
TABLE_VERSION = 1
SPECIES_RANKS = {'species', 'subspecies', 'variety', 'subvariety', 'form', 'subform', 'infraspecific name'}
# A synonym whose authorship says the name was used for another taxon (`auct.`, `sensu`
# someone, not sensu lato or stricto): a misapplied name, which the check never follows.
MISAPPLIED = re.compile(r'(^|[\s\[(])(auct\.|sensu\b(?!\s+(lato|stricto)\b))')
COLUMNS = BACKBONE_COLUMNS + BACKBONE_OPTIONAL
METADATA_KEYS = ('title', 'alias', 'version', 'issued', 'doi', 'license', 'key')


def open_members(path):
    """(data file handle, metadata.yaml text or '') of a zipped or plain release."""
    if zipfile.is_zipfile(path):
        archive = zipfile.ZipFile(path)
        names = archive.namelist()
        meta = next((n for n in names if n.endswith('metadata.yaml')), None)
        # The TextTree, or the NameUsage table of a ColDP archive beside its other tables
        # (references, distributions...), or the one table of a flattened export.
        data = [n for n in names if n.endswith('.txtree') or os.path.basename(n).lower() in ('nameusage.tsv', 'nameusage.txt')]
        tables = [n for n in names if n.endswith(('.tsv', '.txt')) and n != meta]
        data = data or (tables if len(tables) == 1 else [])
        if len(data) != 1:
            sys.exit(f'{path}: expected one TextTree or ColDP NameUsage file in the archive, found {data or "none"}.')
        meta_text = archive.read(meta).decode('utf-8') if meta else ''
        return io.TextIOWrapper(archive.open(data[0]), encoding='utf-8'), meta_text
    return opener(path), ''


def split_name(text, rank):
    """(name, authorship) of a TextTree line: the binomial for a species or below (a
    hybrid sign, spaced or not, or a subgenus in parentheses is left out), else the first
    word; the name in plain letters (fold)."""
    words = [w.lstrip('×') for w in fold(text).split(' ') if w and w != '×']
    words = [w for w in words if w]
    if rank not in SPECIES_RANKS or len(words) < 2:
        return words[0] if words else '', ' '.join(words[1:])
    if words[1].startswith('(') and len(words) > 2:
        words = [words[0]] + words[2:]
    return f'{words[0]} {words[1]}', ' '.join(words[2:])


def txtree_usages(fh):
    """(name, rank, authorship, accepted ancestors, synonym of, marks) per named usage of a
    TextTree; the marks are its `=`, `?` and `†` prefixes."""
    stack = []  # (indent, rank, name, synonym?)
    for line in fh:
        m = LINE.match(line.rstrip('\r\n'))
        if not m:
            continue
        indent, marks, text, rank = len(m.group(1)), m.group(2), m.group(3), m.group(4).lower()
        while stack and stack[-1][0] >= indent:
            stack.pop()
        name, authorship = split_name(text, rank)
        synonym = '=' in marks
        if rank in BACKBONE_NAMED and name:
            parent = stack[-1][2] if synonym and stack else ''
            yield name, rank, authorship, [s for s in stack if not s[3]], (parent if synonym else None), marks
        stack.append((indent, rank, name, synonym))


def txtree_rows(open_tree):
    """Rows of a TextTree; `open_tree()` opens it again for each of the two passes."""
    # The same synonym (rank, name and authorship) under several accepted names is
    # ambiguous. Hashes keep the 2 million synonyms of a release in little memory.
    first, ambiguous = {}, set()
    with open_tree() as fh:
        for name, rank, authorship, _, parent, _ in txtree_usages(fh):
            if parent is not None:
                key = hash((rank, name, authorship))
                if first.setdefault(key, hash(parent)) != hash(parent):
                    ambiguous.add(key)
    del first
    with open_tree() as fh:
        for name, rank, authorship, accepted, parent, marks in txtree_usages(fh):
            coarser = BACKBONE_RANKS[:BACKBONE_RANKS.index(rank)]
            placement = {r: n for _, r, n, _ in accepted if r in coarser}
            if parent is not None:
                status = ('misapplied' if MISAPPLIED.search(authorship) else
                          'ambiguous synonym' if hash((rank, name, authorship)) in ambiguous else 'synonym')
            else:
                status, parent = ('provisionally accepted' if '?' in marks else 'accepted'), ''
            yield [name, rank, placement.get('kingdom', ''), status, parent,
                   ';'.join(f'{r}:{placement[r]}' for r in coarser[1:] if r in placement), '', 'true' if '†' in marks else '']


def coldp_rows(fh, header):
    """Rows of a ColDP NameUsage file with the flattened classification, whose columns
    give a synonym's accepted placement, its own rank's column its accepted name."""
    missing = [c for c in ('col:rank', 'col:status', 'col:scientificName', 'col:kingdom', 'col:family') if c not in header]
    if missing:
        sys.exit('The ColDP file lacks ' + ', '.join(missing) + ': use an export with the flattened classification, '
                 'or the TextTree archive.')
    for line in fh:
        row = dict(zip(header, line.rstrip('\r\n').split('\t')))
        rank = row.get('col:rank')
        if rank not in BACKBONE_NAMED:
            continue
        status = row['col:status']
        coarser = BACKBONE_RANKS[1:BACKBONE_RANKS.index(rank)]
        name = split_name(row['col:scientificName'], rank)[0]
        yield [name, rank, row['col:kingdom'], status, fold(row.get('col:' + rank, '')) if is_any_synonym(status) else '',
               ';'.join(f'{r}:{fold(row["col:" + r])}' for r in coarser if row.get('col:' + r)), row.get('col:ID', ''),
               'true' if row.get('col:extinct', '').lower() in ('true', '1') else '']


def metadata(text):
    """Top-level scalar keys of metadata.yaml, without a YAML library."""
    out = {}
    for line in text.splitlines():
        m = re.match(r'^([a-z]+):\s*(.*)$', line)
        if m and m.group(1) in METADATA_KEYS and m.group(2) and not m.group(2).startswith(('|', '>')):
            out[m.group(1)] = m.group(2).strip().strip('"\'')
    return out


def download(url):
    """Fetch `url` into downloaded/<its name> and return that path."""
    os.makedirs('downloaded', exist_ok=True)
    target = os.path.join('downloaded', os.path.basename(url.split('?', 1)[0]) or 'archive.zip')
    request = urllib.request.Request(url, headers={'User-Agent': 'nf-core-taxmarker (+https://github.com/nf-core/taxmarker)'})
    try:
        with urllib.request.urlopen(request, timeout=300) as response, open(target + '.part', 'wb') as out:
            shutil.copyfileobj(response, out, 1 << 20)
    except OSError as err:
        sys.exit(f'Could not download {url}: {err}')
    with open(target + '.part', 'rb') as fh:
        html = fh.read(64).lstrip().lower().startswith((b'<!doctype', b'<html'))
    if html:
        os.remove(target + '.part')
        sys.exit(f'{url} answered with an HTML page, not an archive (a server error or a bot challenge).')
    os.replace(target + '.part', target)
    return target


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__.split('\n\n')[1])
    archive, table_out, info_out = sys.argv[1:4]
    if archive.startswith(('http://', 'https://')):
        archive = download(archive)
    fh, meta_text = open_members(archive)
    with fh:
        first = fh.readline()
    coldp = first.startswith('col:') or '\tcol:' in first
    # mtime 0 and no file name in the gzip header: the same release gives the same bytes.
    usages = 0
    with open(table_out, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as packed, \
            io.TextIOWrapper(packed, encoding='utf-8') as out:
        print(*COLUMNS, sep='\t', file=out)
        if coldp:
            fh = open_members(archive)[0]
            with fh:
                rows = coldp_rows(fh, fh.readline().rstrip('\r\n').split('\t'))
                for row in rows:
                    print(*row, sep='\t', file=out)
                    usages += 1
        else:
            for row in txtree_rows(lambda: open_members(archive)[0]):
                print(*row, sep='\t', file=out)
                usages += 1
    if not usages:
        sys.exit(f'{archive}: no name found; is it a CoL TextTree or ColDP release?')
    meta = metadata(meta_text)
    with open(info_out, 'w') as out:
        for key in METADATA_KEYS:
            if key in meta:
                print(key, meta[key], sep='\t', file=out)
        print('format', 'ColDP' if coldp else 'TextTree', sep='\t', file=out)
        print('usages', usages, sep='\t', file=out)
        print('table_version', TABLE_VERSION, sep='\t', file=out)


if __name__ == '__main__':
    main()
