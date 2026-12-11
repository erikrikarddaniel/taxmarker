#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Check the genus lineages of a prepared taxonomy against a taxonomic backbone.

Each genus is looked up in the backbone (the Catalogue of Life through the ChecklistBank
API, or a local table). Only the placement of the genus is judged, at family rank, and a
corrected genus is given the lineage the INPUT itself uses for the backbone's family: the
higher ranks are never rewritten into the backbone's vocabulary.

Inputs and outputs:
  --taxonomy     prepared taxonomy, `name<TAB>rank1;rank2;...` (ranks prefixed `k__`, `f__`,
                 `g__` ..., or positional, see --ranks)
  --backbone     none | col | auto | <path to a backbone table>
  --output       the taxonomy with corrected lineages: same rows, same names, same order
  --genus-table  one row per genus and source lineage, with the decision and its reason
  --warnings     one line per warning

Decisions (column `decision` of the genus table):
  kept       the backbone places the genus in the family the input gives (or the input's
             family is a placeholder, so there is nothing to compare)
  corrected  the backbone's single, accepted usage of the genus in the declared kingdom is
             in another family, and that family occurs in the input: the ranks down to the
             family are replaced by the input's most common lineage of that family
  review     the family differs but a correction is not safe: no declared kingdom, several
             living usages, a usage that is not accepted, no family in the backbone, or a
             backbone family the input does not use
  not_found  no genus of that name in the backbone, or only in other kingdoms
  skipped    not checked: GTDB input, placeholder genus, prokaryote, unknown genus rank,
             failed request, or coverage below --min-coverage

Backbone table (for nodes without internet; one row per usage, several rows per genus
for homonyms), tab-separated with a header:
  genus  kingdom  status  accepted_name  classification  id
where status is a CoL status (accepted, provisionally accepted, synonym, ambiguous
synonym, misapplied), accepted_name is set for a synonym, and classification is the
accepted placement above the genus as `rank:name` pairs joined by `;`, e.g.
`phylum:Tracheophyta;class:Magnoliopsida;order:Gentianales;family:Apocynaceae`.
--write-table writes that format from what the CoL returned.

CoL mode: one `nameusage/search?type=EXACT` call per genus on a pinned release
(--col-release, a ChecklistBank dataset key), standard library only. Only genus names
leave the machine. With --cache, the raw JSON responses are kept as
<cache>/<release>/<genus>.json (and dataset.json, the release's provenance), read before
any call and written after, so a rerun is offline. ChecklistBank answers 429 past a burst
of about 30 requests at more than about 2 per second, so the calls are paced
(--max-rps) and a 429 pauses every worker. `col` fails when the backbone cannot be
reached or a request fails; `auto` warns and skips what it could not check.

The CoL usage selection is ported from CurateMake's col_taxonomic_matcher.py (EXACT
search on a pinned release, kingdom filter, family then order preference that never lets
a synonym beat a living usage, accepted before plain synonym, ambiguous picks flagged).
"""
import argparse
import collections
import json
import os
import re
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

COL_API = 'https://api.checklistbank.org'
# COL26.10, issued 2026-10-14, DOI 10.48580/dgzh4. A key, not "3LR", so that reruns ask
# the same snapshot and the cache stays valid.
DEFAULT_RELEASE = '316595'
DEFAULT_UNRESOLVED = r'(?i)[ _]spp?[.]?$|Incertae[ _]sedis|^unidentified'
USER_AGENT = 'nf-core-taxmarker-taxonomybackbone/0.1 (+https://github.com/nf-core/taxmarker/issues/78)'

PREFIX = re.compile(r'^([A-Za-z]{1,3})__(.*)$')
PREFIX_RANK = {'k': 'kingdom', 'd': 'domain', 'p': 'phylum', 'c': 'class', 'o': 'order',
               'f': 'family', 'g': 'genus', 's': 'species'}

# Source kingdom names (any rank, case-insensitive) -> CoL kingdom. Only names that
# designate one CoL kingdom are listed: Eukaryota or Opisthokonta declare nothing.
KINGDOMS = {
    'plantae': 'Plantae', 'viridiplantae': 'Plantae', 'archaeplastida': 'Plantae',
    'chloroplastida': 'Plantae', 'streptophyta': 'Plantae',
    'fungi': 'Fungi',
    'animalia': 'Animalia', 'metazoa': 'Animalia',
    'chromista': 'Chromista', 'stramenopiles': 'Chromista', 'stramenopila': 'Chromista',
    'alveolata': 'Chromista', 'rhizaria': 'Chromista',
    'protozoa': 'Protozoa', 'amoebozoa': 'Protozoa',
}
PROKARYOTES = {'bacteria', 'archaea', 'prokaryota'}
MAJOR = ('kingdom', 'phylum', 'class', 'order', 'family')


DATASET_FIELDS = ('key', 'alias', 'title', 'version', 'issued', 'doi', 'origin')


def _subset(data, fields):
    return None if data is None else {k: data.get(k) for k in fields}


class BackboneUnreachable(Exception):
    pass


# ---------------------------------------------------------------- lineage parsing

class Lineage:
    """The ranks of one lineage, with the positions of kingdom, order, family and genus."""

    def __init__(self, text, ranks=None, unresolved=None):
        self.raw = text.split(';') if text else []
        self.names = [PREFIX.sub(r'\2', r.strip()) for r in self.raw]
        prefixes = [PREFIX.match(r.strip()) for r in self.raw]
        self.prefixed = any(prefixes)
        self.pos = {}
        if self.prefixed:
            for i, m in enumerate(prefixes):
                rank = PREFIX_RANK.get(m.group(1).lower()) if m else None
                if rank and rank not in self.pos:
                    self.pos[rank] = i
            self.gtdb = bool(prefixes[0]) and prefixes[0].group(1) == 'd'
        else:
            self.gtdb = False
            if ranks:
                for i, rank in enumerate(ranks[:len(self.raw)]):
                    self.pos.setdefault(rank, i)
            elif len(self.names) >= 2 and _first_token(self.names[-1]) == self.names[-2]:
                # No rank names: a trailing binomial gives the genus away, and the family
                # and order are taken as the two ranks above it.
                g = len(self.names) - 2
                self.pos['genus'] = g
                if g >= 1:
                    self.pos['family'] = g - 1
                if g >= 2:
                    self.pos['order'] = g - 2
        self.unresolved = unresolved

    def get(self, rank):
        i = self.pos.get(rank)
        if i is None or i >= len(self.names):
            return None
        name = self.names[i].strip()
        if not name or (self.unresolved and self.unresolved.search(name)):
            return None
        return name

    def above_genus(self):
        g = self.pos.get('genus')
        return ';'.join(self.raw[:g]) if g is not None else None

    def through_family(self):
        f = self.pos.get('family')
        return self.raw[:f + 1] if f is not None else None

    def kingdom(self, override=None):
        """(CoL kingdom, prokaryote?) declared by the lineage."""
        if override:
            return override, override.lower() in PROKARYOTES
        order = [self.pos[r] for r in ('kingdom', 'domain') if r in self.pos]
        order += [i for i in range(len(self.names)) if i not in order]
        for i in order:
            n = self.names[i].strip().lower()
            if n in PROKARYOTES:
                return None, True
            if n in KINGDOMS:
                return KINGDOMS[n], False
        return None, False


def _first_token(name):
    return re.split(r'[ _]', name.strip(), maxsplit=1)[0]


# ---------------------------------------------------------------- backbones

class ColBackbone:
    """ChecklistBank `nameusage/search` (EXACT) on a pinned CoL release, with a cache of
    the raw JSON responses: <cache>/<release>/<genus>.json and dataset.json."""

    def __init__(self, release, cache=None, api=COL_API, workers=8, max_rps=1.5, timeout=30):
        self.release, self.api, self.workers, self.timeout = str(release), api.rstrip('/'), workers, timeout
        self.cache = os.path.join(cache, self.release) if cache else None
        if self.cache:
            os.makedirs(self.cache, exist_ok=True)
        self.interval = 1.0 / max_rps
        self.lock = threading.Lock()
        self.last = self.pause_until = 0.0
        self.stats = collections.Counter()
        # Only the provenance of the release is kept: the full metadata is ~100 kB.
        self.meta = self._cached('dataset', lambda: _subset(self._get(f'dataset/{self.release}', {}), DATASET_FIELDS))
        if self.meta is None:
            raise BackboneUnreachable(f'CoL release {self.release} could not be fetched from {self.api}')
        self.label = f"{self.meta.get('alias') or 'CoL'} ({self.meta.get('key', self.release)})"

    def _path(self, key):
        return os.path.join(self.cache, re.sub(r'[^A-Za-z0-9._-]', '_', key) + '.json')

    def _cached(self, key, fetch):
        if self.cache and os.path.exists(self._path(key)):
            with open(self._path(key)) as fh:
                data = json.load(fh)
            with self.lock:
                self.stats['cache_hits'] += 1
            return data
        data = fetch()
        if data is not None and self.cache:
            tmp = self._path(key) + f'.tmp{threading.get_ident()}'
            with open(tmp, 'w') as fh:
                json.dump(data, fh, separators=(',', ':'))
            os.replace(tmp, self._path(key))
        return data

    def _turn(self):
        """Wait for this thread's slot: requests are spaced by the rate, and a 429 pauses
        every thread, since the limit is per client and not per connection."""
        with self.lock:
            slot = max(time.time(), self.last + self.interval, self.pause_until)
            self.last = slot
        time.sleep(max(0.0, slot - time.time()))

    def _get(self, path, params):
        url = f'{self.api}/{path}' + ('?' + urllib.parse.urlencode(params) if params else '')
        request = urllib.request.Request(url, headers={'User-Agent': USER_AGENT, 'Accept': 'application/json'})
        for attempt in range(8):
            self._turn()
            try:
                with urllib.request.urlopen(request, timeout=self.timeout) as response:
                    status, body, retry = response.status, response.read(), None
            except urllib.error.HTTPError as err:
                status, body, retry = err.code, b'', err.headers.get('Retry-After')
            except (urllib.error.URLError, OSError):
                with self.lock:
                    self.stats['api_calls'] += 1
                    self.stats['connection_errors'] += 1
                if attempt >= 1:
                    return None
                time.sleep(2)
                continue
            with self.lock:
                self.stats['api_calls'] += 1
                if self.stats['api_calls'] % 500 == 0:
                    print(f'taxonomybackbone: {self.stats["api_calls"]} CoL calls', file=sys.stderr, flush=True)
            if status == 200:
                return json.loads(body)
            with self.lock:
                self.stats[f'http_{status}'] += 1
            if status == 429 or status >= 500:
                # ChecklistBank answers 429 without Retry-After once a client goes past a
                # burst of about 30 requests at more than about 2 per second.
                pause = float(retry) if retry and retry.isdigit() else min(5 * 2 ** attempt, 60)
                with self.lock:
                    self.pause_until = max(self.pause_until, time.time() + pause)
                continue
            return None
        return None

    def lookup(self, genera):
        """{genus: list of CoL results, or None when the request failed}."""
        def one(genus):
            data = self._cached(genus, lambda: self._get(
                f'dataset/{self.release}/nameusage/search',
                {'q': genus, 'type': 'EXACT', 'content': 'SCIENTIFIC_NAME', 'limit': 50}))
            return genus, (None if data is None else data.get('result') or [])
        with ThreadPoolExecutor(max_workers=max(1, min(self.workers, 32))) as pool:
            return dict(pool.map(one, sorted(genera)))


class TableBackbone:
    """A local backbone table, shaped into CoL search results so one matcher serves both."""

    COLUMNS = ('genus', 'kingdom', 'status', 'accepted_name', 'classification', 'id')

    def __init__(self, path):
        self.label = os.path.basename(path)
        self.stats = collections.Counter()
        self.rows = collections.defaultdict(list)
        with open(path) as fh:
            header = fh.readline().rstrip('\n').split('\t')
            missing = [c for c in self.COLUMNS if c not in header]
            if missing:
                sys.exit(f'Backbone table {path} lacks the column(s): {", ".join(missing)}')
            for line in fh:
                if not line.strip() or line.startswith('#'):
                    continue
                row = dict(zip(header, line.rstrip('\n').split('\t')))
                self.rows[row['genus']].append(self._result(row))

    @staticmethod
    def _result(row):
        classification = [{'rank': 'kingdom', 'name': row['kingdom']}] if row['kingdom'] else []
        for pair in filter(None, row['classification'].split(';')):
            rank, _, name = pair.partition(':')
            classification.append({'rank': rank.strip(), 'name': name.strip()})
        usage = {'id': row['id'], 'status': row['status'],
                 'name': {'scientificName': row['genus'], 'rank': 'genus'}}
        if row['accepted_name']:
            usage['accepted'] = {'name': {'scientificName': row['accepted_name'], 'rank': 'genus'}}
        return {'usage': usage, 'classification': classification}

    def lookup(self, genera):
        return {g: self.rows.get(g, []) for g in genera}


def table_rows(genus, results):
    """Backbone-table rows for the genus-rank usages of one CoL response (--write-table)."""
    for r in genus_usages(genus, results):
        u = r.get('usage', {})
        cls = [c for c in r.get('classification', []) if c.get('rank') in MAJOR[1:]]
        yield [genus, rank_name(r, 'kingdom') or '', u.get('status', ''), resolved_name(r) if is_any_synonym(u.get('status')) else '',
               ';'.join(f"{c['rank']}:{c['name']}" for c in cls), accepted_id(u) or '']


# ---------------------------------------------------------------- usage selection

def is_any_synonym(status):
    st = (status or '').lower()
    return 'synonym' in st or 'misapplied' in st


def resolved_name(r):
    usage = r.get('usage', {}) or {}
    name = (usage.get('accepted') or {}).get('name') if is_any_synonym(usage.get('status')) else usage.get('name')
    return (name or {}).get('scientificName') if isinstance(name, dict) else None


def accepted_id(usage):
    if usage.get('status') == 'synonym':
        return (usage.get('accepted') or {}).get('id') or usage.get('id')
    return usage.get('id')


def rank_name(r, rank):
    for c in r.get('classification', []) or []:
        if c.get('rank') == rank:
            return c.get('name')
    return None


def genus_usages(genus, results):
    """Rank guard: the usages whose own name is this genus at genus rank. A subgenus that
    carries the name (CoL answers Bacillus with "Phasma (Bacillus)") is not the genus."""
    out = []
    for r in results or []:
        name = (r.get('usage', {}) or {}).get('name') or {}
        if (name.get('rank') or '').lower() == 'genus' and (name.get('scientificName') or '').lower() == genus.lower():
            out.append(r)
    return out


def live(r):
    return not is_any_synonym((r.get('usage', {}) or {}).get('status'))


def narrow(cand, rank, value):
    """Soft preference for the usages placed at `value`, which never lets a synonym beat
    a living usage: a source lineage can be wrong wholesale (UNITE's Leichhardtia sits in
    Cupressaceae, where only a synonym of Callitris is)."""
    if not value:
        return cand
    kept = [r for r in cand if (rank_name(r, rank) or '').lower() == value.lower()]
    if not kept or (any(live(r) for r in cand) and not any(live(r) for r in kept)):
        return cand
    return kept


def pick(cand, family, order):
    """The usage to judge the genus by, and a note when that choice is a guess."""
    cand = narrow(narrow(cand, 'family', family), 'order', order)
    accepted = [r for r in cand if r['usage'].get('status') == 'accepted']
    plain = [r for r in cand if r['usage'].get('status') == 'synonym']
    chosen = accepted[0] if accepted else (plain[0] if plain else cand[0])
    living = [r for r in cand if live(r)]
    if len(living) == 1:
        if living[0]['usage'].get('status') == 'accepted':
            return chosen, None
    signatures = {(resolved_name(r), rank_name(r, 'family')) for r in cand}
    if len(signatures) > 1:
        shown = ', '.join(sorted(f"{n or '?'} ({f or 'no family'})" for n, f in signatures)[:4])
        if not accepted:
            statuses = ', '.join(sorted({r['usage'].get('status') or '?' for r in cand}))
            return chosen, f'ambiguous: no accepted usage among {len(cand)} ({statuses}): {shown}'
        return chosen, f'ambiguous: {len(living)} living usages: {shown}'
    if chosen['usage'].get('status') == 'synonym' and not resolved_name(chosen):
        return chosen, 'unresolved synonym'
    return chosen, None


def backbone_lineage(r):
    return ';'.join(f'{k}:{rank_name(r, k)}' for k in MAJOR if rank_name(r, k))


def rank_name_of(lineage, i):
    """The name at MAJOR[i] in a backbone_lineage string."""
    pairs = dict(p.split(':', 1) for p in lineage.split(';') if ':' in p)
    return pairs.get(MAJOR[i])


def judge(genus, kingdom, family, order, results):
    """Decision for one genus and source lineage: (decision, reason, chosen usage)."""
    usages = genus_usages(genus, results)
    if not usages:
        return 'not_found', 'no genus of that name', None
    if kingdom:
        inside = [r for r in usages if (rank_name(r, 'kingdom') or '').lower() == kingdom.lower()]
        if not inside:
            others = sorted({rank_name(r, 'kingdom') or '?' for r in usages})
            return 'not_found', f'not in {kingdom}; only in {", ".join(others)}', None
        usages = inside
    chosen, note = pick(usages, family, order)
    found = rank_name(chosen, 'family')
    status = chosen['usage'].get('status')
    syn = f' ({status} of {resolved_name(chosen)})' if is_any_synonym(status) else ''
    if not family:
        return 'kept', 'input family is a placeholder or missing; not compared', chosen
    if found and found.lower() == family.lower():
        return 'kept', 'family agrees' + syn + (f'; {note}' if note else ''), chosen
    reason = f'input family {family}, backbone {found or "none"}'
    if not kingdom:
        return 'review', reason + '; no declared kingdom', chosen
    if note:
        return 'review', f'{reason}; {note}', chosen
    if status != 'accepted':
        return 'review', f'{reason}; backbone usage is {status}', chosen
    if not found:
        return 'review', reason + '; backbone usage has no family', chosen
    agree = [r for r in usages if (rank_name(r, 'family') or '').lower() == family.lower()]
    if agree:
        r = agree[0]
        reason += f"; input family matches only a {r['usage'].get('status')} usage (-> {resolved_name(r)})"
    return 'corrected', reason, chosen


# ---------------------------------------------------------------- main

COLUMNS = ['genus', 'kingdom', 'source_lineage', 'backbone_kingdom', 'backbone_lineage', 'new_lineage',
           'decision', 'differs_at', 'reason', 'col_usage_id', 'release', 'rows']


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--taxonomy', required=True)
    p.add_argument('--backbone', required=True, help='none, col, auto, or the path of a backbone table')
    p.add_argument('--output', required=True)
    p.add_argument('--genus-table', required=True)
    p.add_argument('--warnings', required=True)
    p.add_argument('--upstream', default='', help='GTDB skips the check: GTDB is its own backbone')
    p.add_argument('--col-release', default=DEFAULT_RELEASE, help='ChecklistBank dataset key of the CoL release')
    p.add_argument('--col-api', default=COL_API)
    p.add_argument('--cache', help='directory of raw CoL JSON responses, read before and written after each call')
    p.add_argument('--min-coverage', type=float, default=0.5,
                   help='skip the check when fewer than this share of the checked genera is found')
    p.add_argument('--kingdom', help='CoL kingdom of every genus, when the lineages do not declare one')
    p.add_argument('--ranks', help='comma-separated rank names of unprefixed lineages, e.g. kingdom,phylum,class,order,family,genus,species')
    p.add_argument('--unresolved-pattern', default=DEFAULT_UNRESOLVED,
                   help='names matching this are placeholders (as --unresolved_rank_pattern)')
    p.add_argument('--workers', type=int, default=8)
    p.add_argument('--max-rps', type=float, default=1.5,
                   help='CoL requests per second; ChecklistBank sends 429 above about 2')
    p.add_argument('--write-table', help='also write the usages found as a backbone table')
    a = p.parse_args(argv)

    unresolved = re.compile(a.unresolved_pattern) if a.unresolved_pattern else None
    ranks = [r.strip().lower() for r in a.ranks.split(',')] if a.ranks else None
    rows = []
    with open(a.taxonomy) as fh:
        for line in fh:
            if line.strip():
                name, _, text = line.rstrip('\n').partition('\t')
                rows.append((name, text))
    parsed = [Lineage(text, ranks, unresolved) for _, text in rows]
    warnings = []
    mode = a.backbone

    def finish(new_lineages, table):
        with open(a.output, 'w') as fh:
            for (name, text), new in zip(rows, new_lineages):
                print(name + '\t' + (new or text), file=fh)
        with open(a.genus_table, 'w') as fh:
            print(*COLUMNS, sep='\t', file=fh)
            for row in table:
                print(*[row.get(c, '') for c in COLUMNS], sep='\t', file=fh)
        with open(a.warnings, 'w') as fh:
            for w in warnings:
                print(w, file=fh)

    # One entry per genus and source lineage above it: a genus filed in two places is
    # judged twice, against the same backbone answer.
    groups = collections.OrderedDict()
    for i, lin in enumerate(parsed):
        g = lin.pos.get('genus')
        genus = lin.names[g].strip() if g is not None and g < len(lin.names) else None
        key = (genus, lin.above_genus()) if genus else (None, rows[i][1])
        groups.setdefault(key, []).append(i)

    def skip_all(reason, release=''):
        table = []
        for (genus, above), idx in groups.items():
            k, _ = parsed[idx[0]].kingdom(a.kingdom)
            table.append(dict(genus=genus or '', kingdom=k or '', source_lineage=above or '', decision='skipped',
                              reason=reason, release=release, rows=len(idx)))
        return table

    if mode == 'none':
        warnings.append('Taxonomy backbone check disabled (--backbone none).')
        return finish([None] * len(rows), skip_all('--backbone none'))
    if (a.upstream or '').upper() == 'GTDB' or any(lin.gtdb for lin in parsed):
        warnings.append('Taxonomy backbone check skipped: GTDB input is its own backbone.')
        return finish([None] * len(rows), skip_all('GTDB input'))

    try:
        if mode in ('col', 'auto'):
            backbone = ColBackbone(a.col_release, a.cache, a.col_api, a.workers, a.max_rps)
        elif os.path.isfile(mode):
            backbone = TableBackbone(mode)
        else:
            sys.exit(f'--backbone must be none, col, auto or an existing table file, not {mode!r}')
    except BackboneUnreachable as err:
        if mode == 'col':
            sys.exit(f'{err}. Use --backbone auto to go on without the check, or a backbone table.')
        warnings.append(f'Taxonomy backbone check skipped: {err}.')
        return finish([None] * len(rows), skip_all('backbone unreachable'))

    # Which groups are checked at all.
    todo = {}
    table = []
    for key, idx in groups.items():
        genus, above = key
        lin = parsed[idx[0]]
        kingdom, prokaryote = lin.kingdom(a.kingdom)
        row = dict(genus=genus or '', kingdom=kingdom or '', source_lineage=above or '',
                   release=backbone.label, rows=len(idx))
        if genus is None:
            row.update(decision='skipped', reason='genus rank unknown (prefix the ranks or give --ranks)')
        elif unresolved and unresolved.search(genus) or not genus:
            row.update(decision='skipped', reason='placeholder genus')
        elif prokaryote:
            row.update(decision='skipped', reason='prokaryote: the CoL is not the backbone for it')
        else:
            todo[key] = (lin, kingdom)
        table.append(row)

    t0 = time.time()
    answers = backbone.lookup({genus for genus, _ in todo})
    elapsed = time.time() - t0
    failed = sorted(g for g, res in answers.items() if res is None)
    if failed:
        msg = f'{len(failed)} backbone request(s) failed, for: {", ".join(failed[:20])}{" ..." if len(failed) > 20 else ""}'
        if mode == 'col':
            sys.exit(msg)
        warnings.append(msg + '; those genera were not checked.')

    for row, key in zip(table, groups):
        if key not in todo:
            continue
        genus, _ = key
        lin, kingdom = todo[key]
        if answers.get(genus) is None:
            row.update(decision='skipped', reason='backbone request failed')
            continue
        decision, reason, chosen = judge(genus, kingdom, lin.get('family'), lin.get('order'), answers[genus])
        row.update(decision=decision, reason=reason)
        if chosen is not None:
            row.update(backbone_kingdom=rank_name(chosen, 'kingdom') or '', backbone_lineage=backbone_lineage(chosen),
                       col_usage_id=accepted_id(chosen['usage']) or '', target=rank_name(chosen, 'family'))

    if a.write_table:
        with open(a.write_table, 'w') as fh:
            print(*TableBackbone.COLUMNS, sep='\t', file=fh)
            for genus in sorted(g for g, res in answers.items() if res):
                for r in table_rows(genus, answers[genus]):
                    print(*r, sep='\t', file=fh)

    # Coverage over the genera actually looked up.
    checked = [r for r in table if r.get('decision') in ('kept', 'corrected', 'review', 'not_found')]
    found = [r for r in checked if r['decision'] != 'not_found']
    coverage = len(found) / len(checked) if checked else 0.0
    by_kingdom = collections.defaultdict(lambda: [0, 0])
    for r in checked:
        by_kingdom[r['kingdom'] or 'undeclared'][1] += 1
        by_kingdom[r['kingdom'] or 'undeclared'][0] += r['decision'] != 'not_found'
    summary = '; '.join(f'{k} {f}/{n}' for k, (f, n) in sorted(by_kingdom.items()))
    if checked and coverage < a.min_coverage:
        warnings.append(f'Taxonomy backbone check skipped: {coverage:.1%} of {len(checked)} genera found in '
                        f'{backbone.label}, below --min-coverage {a.min_coverage:.0%} ({summary}).')
        for r in checked:
            r.update(decision='skipped', reason=f'coverage {coverage:.1%} below {a.min_coverage:.0%}; was {r["decision"]}: {r["reason"]}')
        return _done(finish, rows, table, backbone, elapsed, coverage, a, [None] * len(rows))

    # The input's own lineage of each family, voted by the genera the backbone confirms
    # there (any row of that family when none is confirmed).
    votes, fallback = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter)
    decided = {key: row for row, key in zip(table, groups)}
    for key, idx in groups.items():
        for i in idx:
            prefix, fam = parsed[i].through_family(), parsed[i].get('family')
            if prefix and fam:
                fallback[fam.lower()][tuple(prefix)] += 1
                if decided[key].get('decision') == 'kept':
                    votes[fam.lower()][tuple(prefix)] += 1
    # How deep the disagreement goes. Orders are compared by name only when the
    # backbone's order is one the input uses, since the vocabularies differ above it.
    orders = {lin.get('order').lower() for lin in parsed if lin.get('order')}
    for row, (key, idx) in zip(table, groups.items()):
        if row.get('decision') in ('corrected', 'review') and row.get('backbone_lineage') and key in todo:
            source, other = todo[key][0].get('order'), rank_name_of(row['backbone_lineage'], 3)
            if not source or not other or other.lower() not in orders:
                row['differs_at'] = 'family, order unknown'
            else:
                row['differs_at'] = 'family' if source.lower() == other.lower() else 'order'
    new_lineages = [None] * len(rows)
    for row, (key, idx) in zip(table, groups.items()):
        if row.get('decision') != 'corrected':
            continue
        target = row.pop('target').lower()
        pool = votes.get(target) or fallback.get(target)
        if not pool:
            row.update(decision='review', reason=row['reason'] + f'; {rank_name_of(row["backbone_lineage"], 4)} is not a family of the input')
            continue
        prefix = list(pool.most_common(1)[0][0])
        row['new_lineage'] = ';'.join(prefix)
        for i in idx:
            g = parsed[i].pos['genus']
            new_lineages[i] = ';'.join(prefix + parsed[i].raw[g:])
    for row in table:
        row.pop('target', None)
    n = collections.Counter(r['decision'] for r in table)
    warnings.append(f'Taxonomy backbone {backbone.label}: {len(found)}/{len(checked)} genera found ({coverage:.1%}; {summary}); '
                    + ', '.join(f'{k} {v}' for k, v in sorted(n.items())) + '.')
    return _done(finish, rows, table, backbone, elapsed, coverage, a, new_lineages)


def _done(finish, rows, table, backbone, elapsed, coverage, a, new_lineages):
    finish(new_lineages, table)
    stats = dict(backbone.stats)
    stats.update(lookup_seconds=round(elapsed, 2), coverage=round(coverage, 4))
    print('taxonomybackbone: ' + json.dumps(stats, sort_keys=True), file=sys.stderr)


if __name__ == '__main__':
    main()
