#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Check the genus lineages of a prepared taxonomy against a taxonomic backbone.

Each genus is looked up in a genus table written by taxonomybackbonebuild.py (columns
BACKBONE_COLUMNS, plain or gzipped). Only the placement of the genus is judged, and only
in the input's own vocabulary: the ranks above the genus are never rewritten into the
backbone's names (UNITE's Anthophyta never becomes CoL's Tracheophyta).

Decisions (column `decision` of the genus table):
  kept       the backbone places the genus in the family the input gives, or one of the
             two has no family, so there is nothing to compare
  corrected  the backbone's single accepted usage of the genus in the declared kingdom is
             in a family the input files under another ORDER (or higher rank) than the
             genus: the ranks down to the family are replaced by the input's own most
             common lineage of that family. Genus and species are kept. Leichhardtia,
             filed by UNITE under Pinales/Cupressaceae, gets UNITE's Gentianales/Apocynaceae.
  review     not rewritten: the family differs within the same order (a family concept
             that changed, e.g. Aceraceae and Sapindaceae), the backbone family is not one
             of the input's, no declared kingdom, several living usages, or a usage that
             is not accepted
  not_found  no genus of that name, or only in other kingdoms (a cross-kingdom homonym is
             never moved: Morus declared a fungus does not become the mulberry)
  skipped    not checked: GTDB input (its own backbone), placeholder genus, prokaryote,
             genus rank unknown, no backbone, or coverage below --min-coverage

The usage of a genus is chosen as CurateMake's CoL matcher does: the declared kingdom
first, then the input's family and order as a preference that never lets a synonym beat
a living usage, accepted before plain synonym, and a pick between several living usages
flagged rather than made silently.

Ranks: `k__`/`d__`, `p__`, `c__`, `o__`, `f__`, `g__`, `s__` prefixes name them. In a lineage
without prefixes, --ranks names them by position; without it, a trailing binomial gives
the genus away, with the family and order the two ranks above it. The declared kingdom is
the first rank whose name designates one CoL kingdom (Viridiplantae, Metazoa, Fungi...),
or --kingdom.
"""
import argparse
import collections
import os
import re
import sys
from taxmarker_common import BACKBONE_COLUMNS, BACKBONE_RANKS, RANK_PREFIX, is_any_synonym, opener, rank_name

PREFIX_RANK = {'k': 'kingdom', 'd': 'domain', 'p': 'phylum', 'c': 'class', 'o': 'order',
               'f': 'family', 'g': 'genus', 's': 'species'}
# Source names (any rank, any case) -> CoL kingdom. Only names that designate one CoL
# kingdom: Eukaryota or Opisthokonta declare nothing.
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
COLUMNS = ['genus', 'kingdom', 'source_lineage', 'backbone_kingdom', 'backbone_lineage', 'new_lineage',
           'decision', 'differs_at', 'reason', 'backbone_id', 'release', 'rows']


class Lineage:
    """The ranks of one lineage, with the positions of the ranks it names."""

    def __init__(self, text, ranks=None, unresolved=None):
        self.raw = text.split(';') if text else []
        self.names = [rank_name(r) for r in self.raw]
        prefixes = [RANK_PREFIX.match(r.strip()) for r in self.raw]
        self.pos = {}
        self.gtdb = bool(prefixes) and bool(prefixes[0]) and prefixes[0].group(0)[0] == 'd'
        if any(prefixes):
            for i, m in enumerate(prefixes):
                rank = PREFIX_RANK.get(m.group(0)[:-2].lower()) if m else None
                if rank:
                    self.pos.setdefault(rank, i)
        elif ranks:
            for i, rank in enumerate(ranks[:len(self.raw)]):
                self.pos.setdefault(rank, i)
        elif len(self.names) >= 2 and re.split(r'[ _]', self.names[-1].strip(), maxsplit=1)[0] == self.names[-2]:
            g = len(self.names) - 2
            self.pos.update({r: i for r, i in (('genus', g), ('family', g - 1), ('order', g - 2)) if i >= 0})
        self.unresolved = unresolved

    def get(self, rank):
        """The name at `rank`, or None when absent or a placeholder."""
        i = self.pos.get(rank)
        if i is None or i >= len(self.names):
            return None
        name = self.names[i].strip()
        return None if not name or (self.unresolved and self.unresolved.search(name)) else name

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
        first = [self.pos[r] for r in ('kingdom', 'domain') if r in self.pos]
        for i in first + [i for i in range(len(self.names)) if i not in first]:
            name = self.names[i].strip().lower()
            if name in PROKARYOTES:
                return None, True
            if name in KINGDOMS:
                return KINGDOMS[name], False
        return None, False


def read_backbone(path, wanted):
    """{genus: [usage]} for the genera in `wanted`; a usage is a table row with its ranks."""
    usages = collections.defaultdict(list)
    with opener(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        missing = [c for c in BACKBONE_COLUMNS if c not in header]
        if missing:
            sys.exit(f'Backbone table {path} lacks the column(s): {", ".join(missing)}')
        for line in fh:
            row = dict(zip(header, line.rstrip('\n').split('\t')))
            if row['genus'] in wanted:
                row['ranks'] = {'kingdom': row['kingdom'],
                                **dict(p.split(':', 1) for p in row['classification'].split(';') if ':' in p)}
                usages[row['genus']].append(row)
    return usages


def live(u):
    return not is_any_synonym(u['status'])


def resolved_name(u):
    return u['accepted_name'] if is_any_synonym(u['status']) else u['genus']


def at(u, rank):
    return u['ranks'].get(rank) or None


def narrow(cand, rank, value):
    """Soft preference for the usages placed at `value`. It never lets a synonym beat a
    living usage: UNITE files Leichhardtia in Cupressaceae, where CoL has only a synonym
    of Callitris, and the accepted Apocynaceae genus must still win."""
    if not value:
        return cand
    kept = [u for u in cand if (at(u, rank) or '').lower() == value.lower()]
    if not kept or (any(map(live, cand)) and not any(map(live, kept))):
        return cand
    return kept


def pick(cand, family, order):
    """The usage to judge the genus by, and a note when that choice is a guess."""
    cand = narrow(narrow(cand, 'family', family), 'order', order)
    accepted = [u for u in cand if u['status'] == 'accepted']
    plain = [u for u in cand if u['status'] == 'synonym']
    chosen = accepted[0] if accepted else (plain[0] if plain else cand[0])
    living = [u for u in cand if live(u)]
    if len(living) == 1 and living[0]['status'] == 'accepted':
        return chosen, None
    signatures = {(resolved_name(u), at(u, 'family')) for u in cand}
    if len(signatures) > 1:
        shown = ', '.join(sorted(f"{n or '?'} ({f or 'no family'})" for n, f in signatures)[:4])
        if not accepted:
            statuses = ', '.join(sorted({u['status'] for u in cand}))
            return chosen, f'ambiguous: no accepted usage among {len(cand)} ({statuses}): {shown}'
        return chosen, f'ambiguous: {len(living)} living usages: {shown}'
    return chosen, None


def judge(kingdom, family, order, usages):
    """(decision, reason, chosen usage) before the input's vocabulary is consulted; a
    `corrected` here still has to pass the order test in main()."""
    if not usages:
        return 'not_found', 'no genus of that name', None
    if kingdom:
        inside = [u for u in usages if (at(u, 'kingdom') or '').lower() == kingdom.lower()]
        if not inside:
            others = sorted({at(u, 'kingdom') or '?' for u in usages})
            return 'not_found', f'not in {kingdom}; only in {", ".join(others)}', None
        usages = inside
    chosen, note = pick(usages, family, order)
    found = at(chosen, 'family')
    syn = f" ({chosen['status']} of {resolved_name(chosen)})" if is_any_synonym(chosen['status']) else ''
    if not family:
        return 'kept', 'input family is a placeholder or missing; not compared', chosen
    if found and found.lower() == family.lower():
        return 'kept', 'family agrees' + syn + (f'; {note}' if note else ''), chosen
    if not found and not note:
        return 'kept', 'backbone gives no family; not compared' + syn, chosen
    reason = f'input family {family}, backbone {found or "none"}'
    if not kingdom:
        return 'review', reason + '; no declared kingdom', chosen
    if note:
        return 'review', f'{reason}; {note}', chosen
    if chosen['status'] != 'accepted':
        return 'review', f"{reason}; backbone usage is {chosen['status']}", chosen
    if not found:
        return 'review', reason + '; backbone usage has no family', chosen
    agree = [u for u in usages if (at(u, 'family') or '').lower() == family.lower()]
    if agree:
        reason += f"; input family matches only a {agree[0]['status']} usage (-> {resolved_name(agree[0])})"
    return 'corrected', reason, chosen


def release_label(table, info):
    """`alias (issued)` from the build's info file, else the table's file name."""
    meta = {}
    if info and os.path.exists(info):
        with open(info) as fh:
            meta = dict(line.rstrip('\n').split('\t', 1) for line in fh if '\t' in line)
    if meta.get('alias') or meta.get('issued'):
        return ' '.join(filter(None, [meta.get('alias'), f"({meta['issued']})" if meta.get('issued') else None]))
    return os.path.basename(table)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--taxonomy', required=True, help='prepared taxonomy, name<TAB>rank1;rank2;...')
    p.add_argument('--backbone', default='', help='genus table; empty when none could be built')
    p.add_argument('--info', default='', help='info file of the build, for the release column')
    p.add_argument('--output', required=True, help='the taxonomy with corrected lineages: same rows, same order')
    p.add_argument('--genus-table', required=True, help='one row per genus and source lineage')
    p.add_argument('--warnings', required=True, help='what needs the user\'s attention, such as a skipped check')
    p.add_argument('--summary', required=True, help='the coverage and decision counts, or why nothing was checked')
    p.add_argument('--upstream', default='', help='GTDB skips the check')
    p.add_argument('--min-coverage', type=float, default=0.8,
                   help='skip the check when a smaller share of the checked genera is found')
    p.add_argument('--kingdom', help='CoL kingdom of every genus, when the lineages declare none')
    p.add_argument('--ranks', help='comma-separated rank names of unprefixed lineages')
    p.add_argument('--unresolved-pattern', default='', help='placeholder names, as --unresolved_rank_pattern')
    a = p.parse_args(argv)

    unresolved = re.compile(a.unresolved_pattern) if a.unresolved_pattern else None
    ranks = [r.strip().lower() for r in a.ranks.split(',')] if a.ranks else None
    rows = []
    with opener(a.taxonomy) as fh:
        for line in fh:
            if line.strip():
                name, _, text = line.rstrip('\n').partition('\t')
                rows.append((name, text))
    parsed = [Lineage(text, ranks, unresolved) for _, text in rows]
    warnings = []
    summary_lines = []
    release = release_label(a.backbone, a.info) if a.backbone else ''

    # One entry per genus and source lineage above it: a genus filed in two places is
    # judged twice.
    groups = collections.OrderedDict()
    for i, lin in enumerate(parsed):
        g = lin.pos.get('genus')
        genus = lin.names[g].strip() if g is not None and g < len(lin.names) else None
        groups.setdefault((genus, lin.above_genus()) if genus else (None, rows[i][1]), []).append(i)
    table = []
    for (genus, above), idx in groups.items():
        kingdom, prokaryote = parsed[idx[0]].kingdom(a.kingdom)
        row = dict(genus=genus or '', kingdom=kingdom or '', source_lineage=above or '', release=release, rows=len(idx))
        if genus is None:
            row.update(decision='skipped', reason='genus rank unknown (prefix the ranks or give --ranks)')
        elif not genus or (unresolved and unresolved.search(genus)):
            row.update(decision='skipped', reason='placeholder genus')
        elif prokaryote:
            row.update(decision='skipped', reason='prokaryote: the CoL is not its backbone')
        table.append(row)

    def finish(new_lineages):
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
        with open(a.summary, 'w') as fh:
            for s in summary_lines:
                print(s, file=fh)

    def skip_all(reason, message, warn=True):
        (warnings if warn else summary_lines).append(message)
        for row in table:
            if 'decision' not in row:
                row.update(decision='skipped', reason=reason)
        finish([None] * len(rows))

    if (a.upstream or '').upper() == 'GTDB' or any(lin.gtdb for lin in parsed):
        return skip_all('GTDB input', 'Taxonomy backbone check skipped: GTDB input is its own backbone.', warn=False)
    if not a.backbone:
        if all('decision' in row for row in table):
            return skip_all('no backbone', 'Taxonomy backbone check: nothing to check (only prokaryote or placeholder '
                            'genera), so no backbone was needed.', warn=False)
        return skip_all('no backbone', 'Taxonomy backbone check skipped: no backbone table could be built '
                        '(download or build failed); see the TAXONOMYBACKBONE_BUILD task.')

    todo = {key: row for key, row in zip(groups, table) if 'decision' not in row}
    backbone = read_backbone(a.backbone, {genus for genus, _ in todo})
    for (genus, above), row in todo.items():
        lin = parsed[groups[(genus, above)][0]]
        decision, reason, chosen = judge(row['kingdom'] or None, lin.get('family'), lin.get('order'), backbone.get(genus, []))
        row.update(decision=decision, reason=reason)
        if chosen is not None:
            row.update(backbone_kingdom=at(chosen, 'kingdom') or '', backbone_id=chosen['id'], target=at(chosen, 'family'),
                       backbone_order=at(chosen, 'order'),
                       backbone_lineage=';'.join(f'{k}:{at(chosen, k)}' for k in BACKBONE_RANKS if at(chosen, k)))

    checked = [r for r in table if r['decision'] in ('kept', 'corrected', 'review', 'not_found')]
    found = [r for r in checked if r['decision'] != 'not_found']
    coverage = len(found) / len(checked) if checked else 0.0
    by_kingdom = collections.defaultdict(lambda: [0, 0])
    for r in checked:
        by_kingdom[r['kingdom'] or 'undeclared'][1] += 1
        by_kingdom[r['kingdom'] or 'undeclared'][0] += r['decision'] != 'not_found'
    summary = '; '.join(f'{k} {f}/{n}' for k, (f, n) in sorted(by_kingdom.items()))
    if checked and coverage < a.min_coverage:
        for r in checked:
            r.update(decision='skipped', reason=f'coverage {coverage:.1%} below {a.min_coverage:.0%}; was {r["decision"]}: {r["reason"]}')
        warnings.append(f'Taxonomy backbone check skipped: {coverage:.1%} of {len(checked)} genera found in {release}, '
                        f'below --taxonomy_backbone_min_coverage {a.min_coverage:.0%} ({summary}).')
        return finish([None] * len(rows))

    # The input's own lineage of each family, voted by the genera the backbone confirms
    # there, or by any genus of the family when none is confirmed.
    votes, fallback = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter)
    for row, idx in zip(table, groups.values()):
        for i in idx:
            prefix, family = parsed[i].through_family(), parsed[i].get('family')
            if prefix and family:
                fallback[family.lower()][tuple(prefix)] += 1
                if row['decision'] == 'kept':
                    votes[family.lower()][tuple(prefix)] += 1
    new_lineages = [None] * len(rows)
    for row, idx in zip(table, groups.values()):
        target = row.pop('target', None)
        backbone_order = row.pop('backbone_order', None)
        if row['decision'] != 'corrected':
            continue
        pool = votes.get(target.lower()) or fallback.get(target.lower())
        if not pool:
            row.update(decision='review', reason=row['reason'] + f'; {target} is not a family of the input')
            continue
        prefix = list(pool.most_common(1)[0][0])
        source = parsed[idx[0]].through_family()
        # The highest rank where the input's lineage of the backbone family differs from
        # the genus's own, named by the prefix when there is one.
        first = next((i for i, (x, y) in enumerate(zip(prefix, source)) if x != y), len(prefix) - 1)
        names = {i: r for r, i in parsed[idx[0]].pos.items()}
        row['differs_at'] = names.get(first, f'rank {first + 1}')
        if first == len(prefix) - 1:
            row.update(decision='review', reason=row['reason'] + '; same order in the input, a family concept, not rewritten')
            continue
        # The input may itself file the backbone family elsewhere than the backbone does
        # (UNITE has Hydrophyllaceae outside Boraginales): when the backbone puts the
        # family in the genus's own order, that is a family concept too.
        source_order = parsed[idx[0]].get('order')
        if source_order and backbone_order and source_order.lower() == backbone_order.lower():
            row.update(decision='review', reason=row['reason'] + f'; the backbone keeps it in {backbone_order}, not rewritten')
            continue
        row['new_lineage'] = ';'.join(prefix)
        for i in idx:
            g = parsed[i].pos['genus']
            new_lineages[i] = ';'.join(prefix + parsed[i].raw[g:])
    n = collections.Counter(r['decision'] for r in table)
    summary_lines.append(f'Taxonomy backbone {release}: {len(found)}/{len(checked)} genera found ({coverage:.1%}; {summary}); '
                    + ', '.join(f'{k} {v}' for k, v in sorted(n.items())) + '.')
    finish(new_lineages)


if __name__ == '__main__':
    main()
