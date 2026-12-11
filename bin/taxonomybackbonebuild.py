#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Turn a Catalogue of Life release into the genus table TAXONOMYBACKBONE reads.

usage: taxonomybackbonebuild.py ARCHIVE TABLE_OUT INFO_OUT [CITATION]

ARCHIVE is a CoL release as ChecklistBank publishes it, zipped or not, or its http(s)
URL, which is downloaded once into downloaded/ (one GET; the pipeline publishes it next
to the genus table, so neither is fetched or built again):
  * TextTree (`<date>_txtree.zip` of https://download.checklistbank.org/col/monthly/):
    an indented tree, `Name Authorship [rank]` per line, a synonym prefixed `=` and
    placed under its accepted name, a provisionally accepted name prefixed `?`, an
    extinct one `†`. It has no identifiers, so the `id` column stays empty.
  * ColDP with the flattened classification (a ChecklistBank export with
    "classification": true): one NameUsage TSV with `col:` columns.
TABLE_OUT is the gzipped genus table (columns BACKBONE_COLUMNS): one row per usage of a
genus name, its kingdom, status, accepted name for a synonym, and its accepted placement
as `phylum:..;class:..;order:..;family:..`. INFO_OUT holds the release's provenance
(from the archive's metadata.yaml) and CITATION, one `key<TAB>value` per line.

TextTree does not tell an ambiguous synonym from a plain one. CoL calls a synonym
ambiguous when it points at several accepted names, and TextTree then lists it under
each of them: the same name and authorship under two parents is written as an
ambiguous synonym.
"""
import collections
import gzip
import io
import re
import os
import shutil
import sys
import urllib.request
import zipfile
from taxmarker_common import BACKBONE_COLUMNS

MAJOR = ('kingdom', 'phylum', 'class', 'order', 'family')
LINE = re.compile(r'^( *)([=?†×]*)(.*?)\s*\[([^\]]+)\]\s*$')
METADATA_KEYS = ('title', 'alias', 'version', 'issued', 'doi', 'license', 'key')


def open_members(path):
    """(data file handle, metadata.yaml text or '') of a zipped or plain release."""
    if zipfile.is_zipfile(path):
        archive = zipfile.ZipFile(path)
        names = archive.namelist()
        meta = next((n for n in names if n.endswith('metadata.yaml')), None)
        data = [n for n in names if n.endswith(('.txtree', '.tsv', '.txt')) and n != meta]
        if len(data) != 1:
            sys.exit(f'{path}: expected one TextTree or ColDP NameUsage file in the archive, found {data or "none"}.')
        meta_text = archive.read(meta).decode('utf-8') if meta else ''
        return io.TextIOWrapper(archive.open(data[0]), encoding='utf-8'), meta_text
    return (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)), ''


def txtree_rows(fh):
    """Genus rows of a TextTree. Each line's ancestors give its classification."""
    stack = []  # (indent, rank, name, synonym?)
    rows = []
    for line in fh:
        m = LINE.match(line.rstrip('\n'))
        if not m:
            continue
        indent, marks, text, rank = len(m.group(1)), m.group(2), m.group(3), m.group(4).lower()
        while stack and stack[-1][0] >= indent:
            stack.pop()
        name, _, authorship = text.partition(' ')
        synonym = '=' in marks
        if rank == 'genus':
            accepted = [s for s in stack if not s[3]]
            placement = {r: n for _, r, n, _ in accepted if r in MAJOR}
            if synonym:
                parent = stack[-1] if stack else None
                status, accepted_name = 'synonym', (parent[2] if parent else '')
            else:
                status, accepted_name = ('provisionally accepted' if '?' in marks else 'accepted'), ''
            rows.append([name, placement.get('kingdom', ''), status, accepted_name,
                         ';'.join(f'{r}:{placement[r]}' for r in MAJOR[1:] if r in placement), '', authorship])
        stack.append((indent, rank, name.split(' ')[0], synonym))
    # The same synonym (name and authorship) under several accepted names is ambiguous.
    parents = collections.defaultdict(set)
    for row in rows:
        if row[2] == 'synonym':
            parents[(row[0], row[6])].add(row[3])
    for row in rows:
        if row[2] == 'synonym' and len(parents[(row[0], row[6])]) > 1:
            row[2] = 'ambiguous synonym'
    return [row[:6] for row in rows]


def coldp_rows(fh, header):
    """Genus rows of a ColDP NameUsage file with the flattened classification. A synonym's
    `col:genus` is its accepted genus, and its parentID the accepted usage's id."""
    missing = [c for c in ('col:rank', 'col:status', 'col:scientificName', 'col:kingdom', 'col:family') if c not in header]
    if missing:
        sys.exit('The ColDP file lacks ' + ', '.join(missing) + ': use an export with the flattened classification, '
                 'or the TextTree archive.')
    for line in fh:
        row = dict(zip(header, line.rstrip('\n').split('\t')))
        if row.get('col:rank') != 'genus':
            continue
        status = row['col:status']
        synonym = 'synonym' in status or 'misapplied' in status
        yield [row['col:scientificName'], row.get('col:kingdom', ''), status, row.get('col:genus', '') if synonym else '',
               ';'.join(f'{r}:{row["col:" + r]}' for r in MAJOR[1:] if row.get('col:' + r)),
               row.get('col:parentID', '') if status == 'synonym' else row.get('col:ID', '')]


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
        if fh.read(64).lstrip().lower().startswith((b'<!doctype', b'<html')):
            sys.exit(f'{url} answered with an HTML page, not an archive (a server error or a bot challenge).')
    os.replace(target + '.part', target)
    return target


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__.split('\n\n')[1])
    archive, table_out, info_out = sys.argv[1:4]
    citation = sys.argv[4] if len(sys.argv) == 5 else ''
    if archive.startswith(('http://', 'https://')):
        archive = download(archive)
    fh, meta_text = open_members(archive)
    with fh:
        first = fh.readline()
        if first.startswith('col:') or '\tcol:' in first:
            rows = list(coldp_rows(fh, first.rstrip('\n').split('\t')))
            source = 'ColDP'
        else:
            rows = txtree_rows(_chain(first, fh))
            source = 'TextTree'
    if not rows:
        sys.exit(f'{archive}: no genus found; is it a CoL TextTree or ColDP release?')
    # mtime 0 and no file name in the gzip header: the same release gives the same bytes.
    with open(table_out, 'wb') as raw, gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as packed, \
            io.TextIOWrapper(packed, encoding='utf-8') as out:
        print(*BACKBONE_COLUMNS, sep='\t', file=out)
        for row in rows:
            print(*row, sep='\t', file=out)
    meta = metadata(meta_text)
    with open(info_out, 'w') as out:
        for key in METADATA_KEYS:
            if key in meta:
                print(key, meta[key], sep='\t', file=out)
        print('format', source, sep='\t', file=out)
        print('genus_usages', len(rows), sep='\t', file=out)
        if citation:
            print('citation', citation, sep='\t', file=out)


def _chain(first, fh):
    yield first
    yield from fh


if __name__ == '__main__':
    main()
