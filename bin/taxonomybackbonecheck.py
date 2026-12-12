#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Check the lineages of a prepared taxonomy against a taxonomic backbone.

Each lineage is anchored on its finest name the backbone knows in its declared kingdom,
among the ranks of --check-ranks (species, genus, family, order), as CurateMake's matcher
does. A synonym is followed to its accepted name only when the accepted placement shares
the lineage's family, order or class. The lineage is then rewritten from the backbone's
placement of the anchor, in the input's own vocabulary: the ranks down to the finest
taxon the input also has, and agrees on, come from the input's own lineage of that taxon,
and only the ranks below it take the backbone's names. A lineage is `kept`, `corrected`,
listed for `review` (no declared kingdom, an ambiguous or unsupported usage, a change
confined to an unchecked rank, a name the input lacks at an unchecked rank, another
depth), `not_found` or `skipped` (prokaryote, placeholder, rank unknown, no backbone,
coverage below --min-coverage).

Ranks are named by their `k__`-style prefixes, by --ranks, or, without either, by a
trailing binomial (species and genus, with the family and order the two ranks above it).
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
    'straminipila': 'Chromista', 'alveolata': 'Chromista', 'rhizaria': 'Chromista',
    'rhodoplantae': 'Plantae', 'glaucocystoplantae': 'Plantae',
    'protozoa': 'Protozoa', 'amoebozoa': 'Protozoa', 'euglenozoa': 'Protozoa', 'parabasalia': 'Protozoa',
    'heterolobosa': 'Protozoa', 'ichthyosporia': 'Protozoa', 'nucleariae': 'Protozoa',
}
PROKARYOTES = {'bacteria', 'archaea', 'prokaryota'}
CHECKABLE = ('species', 'genus', 'family', 'order')
UNKNOWN_RANK = 'rank unknown (prefix the ranks, or give --ranks)'
COLUMNS = ['genus', 'kingdom', 'source_lineage', 'anchor_rank', 'anchor', 'anchor_status', 'backbone_kingdom',
           'backbone_lineage', 'new_lineage', 'decision', 'differs_at', 'reason', 'backbone_id', 'release', 'rows']


def coarser(rank):
    return BACKBONE_RANKS[:BACKBONE_RANKS.index(rank)]


class Lineage:
    """The ranks of one lineage, with the positions of the ranks it names."""

    def __init__(self, text, ranks=None, unresolved=None):
        self.raw = text.split(';') if text else []
        self.names = [rank_name(r) for r in self.raw]
        prefixes = [RANK_PREFIX.match(r.strip()) for r in self.raw]
        self.pos = {}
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
            self.pos.update({r: i for r, i in (('species', g + 1), ('genus', g), ('family', g - 1), ('order', g - 2)) if i >= 0})
        self.unresolved = unresolved

    def get(self, rank):
        """The name at `rank`, or None when absent or a placeholder."""
        i = self.pos.get(rank)
        if i is None or i >= len(self.names):
            return None
        name = self.names[i].strip()
        return None if not name or (self.unresolved and self.unresolved.search(name)) else name

    def key(self, rank):
        """The name to look up at `rank`: a species as its binomial, and only when it
        agrees with the genus."""
        name = self.get(rank)
        if rank != 'species' or not name:
            return name
        words = name.replace('_', ' ').split()
        genus = self.get('genus')
        if len(words) == 1 and genus:
            words = [genus] + words
        return ' '.join(words[:2]) if len(words) >= 2 and (not genus or words[0] == genus) else None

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
    """{(rank, name): [usage]} for the names in `wanted`; a usage is a table row with its ranks."""
    usages = collections.defaultdict(list)
    with opener(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        missing = [c for c in BACKBONE_COLUMNS if c not in header]
        if missing:
            sys.exit(f'Backbone table {path} lacks the column(s): {", ".join(missing)}')
        for line in fh:
            row = dict(zip(header, line.rstrip('\n').split('\t')))
            if (row['rank'], row['name']) in wanted:
                row['ranks'] = {'kingdom': row['kingdom'],
                                **dict(p.split(':', 1) for p in row['classification'].split(';') if ':' in p)}
                usages[(row['rank'], row['name'])].append(row)
    return usages


def live(u):
    return not is_any_synonym(u['status'])


def resolved_name(u):
    return u['accepted_name'] if is_any_synonym(u['status']) else u['name']


def at(u, rank):
    return u['ranks'].get(rank) or None


def same(a, b):
    return bool(a) and bool(b) and a.lower() == b.lower()


def narrow(cand, rank, value):
    """Soft preference for the usages placed at `value`. It never lets a synonym beat a
    living usage: UNITE files Leichhardtia in Cupressaceae, where CoL has only a synonym
    of Callitris, and the accepted Apocynaceae genus must still win."""
    if not value:
        return cand
    kept = [u for u in cand if same(at(u, rank), value)]
    if not kept or (any(map(live, cand)) and not any(map(live, kept))):
        return cand
    return kept


def pick(cand, lin, rank):
    """The usage to anchor on, and a note when that choice is a guess."""
    for r in ('family', 'order'):
        if r in coarser(rank):
            cand = narrow(cand, r, lin.get(r))
    accepted = [u for u in cand if u['status'] == 'accepted']
    living = [u for u in cand if live(u)]
    plain = [u for u in cand if u['status'] == 'synonym']
    chosen = (accepted or living or plain or cand)[0]
    if len(living) == 1 and living[0]['status'] == 'accepted':
        return chosen, None
    parent = coarser(rank)[-1]
    signatures = {(resolved_name(u), at(u, parent)) for u in cand}
    if len(signatures) > 1:
        shown = ', '.join(sorted(f"{n or '?'} ({f or 'no ' + parent})" for n, f in signatures)[:4])
        if not accepted:
            statuses = ', '.join(sorted({u['status'] for u in cand}))
            return chosen, f'ambiguous: no accepted usage among {len(cand)} ({statuses}): {shown}'
        return chosen, f'ambiguous: {len(living)} living usages: {shown}'
    return chosen, None


def anchor(lin, kingdom, ranks, backbone):
    """(rank, usage, note, misses) of the finest name of `ranks` the backbone knows in the
    declared kingdom; a homonym in another kingdom is never taken."""
    misses = []
    for rank in ranks:
        name = lin.key(rank)
        if not name:
            continue
        usages = backbone.get((rank, name), [])
        inside = [u for u in usages if same(at(u, 'kingdom'), kingdom)] if kingdom else usages
        if inside:
            return rank, *pick(inside, lin, rank), misses
        others = sorted({at(u, 'kingdom') or '?' for u in usages})
        misses.append(f'{rank} {name} ' + (f'not in {kingdom}; only in {", ".join(others)}' if usages else 'not found'))
    return None, None, None, misses


def release_label(table, info):
    """`alias (issued)` from the build's info file, else the table's file name."""
    meta = {}
    if info and os.path.exists(info):
        with open(info) as fh:
            meta = dict(line.rstrip('\n').split('\t', 1) for line in fh if '\t' in line)
    if meta.get('alias') or meta.get('issued'):
        return ' '.join(filter(None, [meta.get('alias'), f"({meta['issued']})" if meta.get('issued') else None]))
    return os.path.basename(table)


def styled(raw, name, rank):
    """`name` written as `raw` writes its rank: the same prefix, `_` in a binomial if used."""
    m = RANK_PREFIX.match(raw.strip())
    if rank == 'species' and '_' in raw:
        name = name.replace(' ', '_')
    return (m.group(0) if m else '') + name


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--taxonomy', required=True, help='prepared taxonomy, name<TAB>rank1;rank2;...')
    p.add_argument('--backbone', default='', help='name table; empty when none could be built')
    p.add_argument('--info', default='', help='info file of the build, for the release column')
    p.add_argument('--output', required=True, help='the taxonomy with corrected lineages: same rows, same order')
    p.add_argument('--genus-table', required=True, help='one row per distinct lineage, with its decision')
    p.add_argument('--warnings', required=True, help='what needs the user\'s attention, such as a skipped check')
    p.add_argument('--summary', required=True, help='the coverage and decision counts, or why nothing was checked')
    p.add_argument('--check-ranks', default='all', help='ranks looked up and checked: all, or some of ' + ','.join(CHECKABLE))
    p.add_argument('--min-coverage', type=float, default=0.8,
                   help='skip the check when a smaller share of the checked names is found')
    p.add_argument('--kingdom', help='CoL kingdom of every lineage, when the lineages declare none')
    p.add_argument('--ranks', help='comma-separated rank names of unprefixed lineages')
    p.add_argument('--unresolved-pattern', default='', help='placeholder names, as --unresolved_rank_pattern')
    a = p.parse_args(argv)

    checked_ranks = CHECKABLE if a.check_ranks == 'all' else tuple(r for r in CHECKABLE if r in a.check_ranks.split(','))
    if not checked_ranks or a.check_ranks != 'all' and len(checked_ranks) != len(a.check_ranks.split(',')):
        sys.exit(f'--check-ranks {a.check_ranks}: give all, or some of {", ".join(CHECKABLE)}.')
    unresolved = re.compile(a.unresolved_pattern) if a.unresolved_pattern else None
    ranks = [r.strip().lower() for r in a.ranks.split(',')] if a.ranks else None
    rows = []
    with opener(a.taxonomy) as fh:
        for line in fh:
            if line.strip():
                name, _, text = line.rstrip('\n').partition('\t')
                rows.append((name, text))
    warnings = []
    summary_lines = []
    release = release_label(a.backbone, a.info) if a.backbone else ''

    # One entry per distinct lineage.
    groups = collections.OrderedDict()
    for i, (_, text) in enumerate(rows):
        groups.setdefault(text, []).append(i)
    lins = {text: Lineage(text, ranks, unresolved) for text in groups}
    table = []
    for text, idx in groups.items():
        lin = lins[text]
        kingdom, prokaryote = lin.kingdom(a.kingdom)
        row = dict(genus=lin.names[lin.pos['genus']].strip() if 'genus' in lin.pos else '', kingdom=kingdom or '', source_lineage=text, release=release, rows=len(idx))
        if not any(r in lin.pos for r in checked_ranks):
            row.update(decision='skipped', reason=UNKNOWN_RANK)
        elif not any(lin.key(r) for r in checked_ranks):
            row.update(decision='skipped', reason='placeholder names only')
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

    def skip_all(reason, warning):
        warnings.append(warning)
        for row in table:
            if 'decision' not in row:
                row.update(decision='skipped', reason=reason)
        finish([None] * len(rows))

    if all('decision' in row for row in table):
        unknown = sum(row['reason'] == UNKNOWN_RANK for row in table)
        if unknown:
            warnings.append(f'Taxonomy backbone check: nothing checked, the ranks of {unknown} lineage(s) are '
                            'unknown. Prefix the ranks (k__ ... g__), or give --ranks through ext.args.')
        else:
            summary_lines.append('Taxonomy backbone check: nothing to check (only prokaryote or placeholder names).')
        return finish([None] * len(rows))
    if not a.backbone:
        return skip_all('no backbone', 'Taxonomy backbone check skipped: no backbone table could be built '
                        '(download or build failed); see the TAXONOMYBACKBONE_BUILD task.')

    todo = {text: row for text, row in zip(groups, table) if 'decision' not in row}
    backbone = read_backbone(a.backbone, {(r, lins[t].key(r)) for t in todo for r in checked_ranks if lins[t].key(r)})

    # Coverage counts names at the coverage rank (the genus when it is checked), each in its
    # declared kingdom, not the lineages they come in.
    cov_rank = 'genus' if 'genus' in checked_ranks else checked_ranks[0]
    names, found = set(), set()
    for text in todo:
        lin, kingdom = lins[text], todo[text]['kingdom']
        name = lin.key(cov_rank)
        if name:
            names.add((kingdom, name))
            if any(not kingdom or same(at(u, 'kingdom'), kingdom) for u in backbone.get((cov_rank, name), [])):
                found.add((kingdom, name))
    coverage = len(found) / len(names) if names else 1.0
    by_kingdom = collections.defaultdict(lambda: [0, 0])
    for kingdom, name in names:
        by_kingdom[kingdom or 'undeclared'][1] += 1
        by_kingdom[kingdom or 'undeclared'][0] += (kingdom, name) in found
    summary = '; '.join(f'{k} {f}/{n}' for k, (f, n) in sorted(by_kingdom.items()))
    # The anchor of each lineage, and the backbone's placement of it.
    placed = {}
    for text, row in todo.items():
        lin = lins[text]
        if 'species' in checked_ranks and lin.get('species') and lin.get('genus') and not lin.key('species'):
            row.update(decision='review', reason=f"the species {lin.get('species')} does not fit the genus {lin.get('genus')}")
            continue
        rank, chosen, note, misses = anchor(lin, row['kingdom'] or None, checked_ranks, backbone)
        if chosen is None:
            row.update(decision='not_found', reason='; '.join(misses))
            continue
        col = {r: at(chosen, r) for r in coarser(rank) if at(chosen, r)}
        col[rank] = resolved_name(chosen)
        row.update(anchor_rank=rank, anchor=chosen['name'], anchor_status=chosen['status'],
                   backbone_kingdom=at(chosen, 'kingdom') or '', backbone_id=chosen['id'],
                   backbone_lineage=';'.join(f'{r}:{col[r]}' for r in BACKBONE_RANKS if r in col),
                   reason='; '.join(misses + ([] if row['kingdom'] else ['no declared kingdom']) + ([note] if note else [])))
        if not live(chosen) and not any(same(col.get(r), lin.get(r)) for r in ('family', 'order', 'class')):
            row.update(decision='review', reason=f"{chosen['status']} of {col[rank]}, whose placement "
                       f"({row['backbone_lineage']}) shares no family, order or class with the lineage")
            continue
        placed[text] = (rank, chosen, note, col)

    # The input's own lineage of each taxon, voted by the lineages that agree with the
    # backbone on their anchor's parent, or by all of them when none does.
    votes = collections.defaultdict(lambda: (collections.Counter(), collections.Counter()))
    owner = {}
    for text, idx in groups.items():
        lin = lins[text]
        agrees = False
        if text in placed:
            parent = coarser(placed[text][0])[-1]
            agrees = same(lin.get(parent), placed[text][3].get(parent))
        for r, i in lin.pos.items():
            name = lin.get(r)
            if name and r in BACKBONE_RANKS:
                prefix = tuple(lin.raw[:i + 1])
                owner.setdefault(prefix, lin)
                everyone, agreeing = votes[(r, name.lower())]
                everyone[prefix] += len(idx)
                if agrees:
                    agreeing[prefix] += len(idx)

    def source_lineage(rank, name):
        everyone, agreeing = votes.get((rank, name.lower()), (None, None))
        pool = agreeing or everyone
        return pool.most_common(1)[0][0] if pool else None

    new_lineages = [None] * len(rows)
    for (text, idx), row in zip(groups.items(), table):
        if text not in placed:
            continue
        lin = lins[text]
        rank, chosen, note, col = placed[text]
        parent = coarser(rank)[-1]
        if not col.get(parent) or not lin.get(parent):
            row.update(decision='kept', reason=row['reason'] or f'{parent} missing or a placeholder in the backbone or the '
                       'lineage; not compared')
            continue
        # Each taxon of the placement the input has is placed by the input as the backbone
        # does, or not, when its rank is checked; the rewrite starts from the finest taxon
        # above every disagreement, so the input's own lineage is kept down to it.
        chain = [r for r in BACKBONE_RANKS[:BACKBONE_RANKS.index(rank) + 1] if col.get(r)]
        own = {r: (tuple(lin.raw[:lin.pos[r] + 1]) if r == rank else source_lineage(r, col[r])) for r in chain}
        # The rewrite may keep the input's lineage down to `cut` (exclusive): above a taxon the
        # input places elsewhere, or down to the backbone's taxon the lineage lacks.
        cut = len(BACKBONE_RANKS)
        for r in chain:
            if r == rank and not same(col[rank], lin.key(rank)):
                cut = min(cut, BACKBONE_RANKS.index(r))
                continue
            up = next((c for c in reversed(coarser(r)) if col.get(c)), None)
            if own[r] is None or r not in checked_ranks:
                continue
            if r != rank and lin.get(r) and not same(lin.get(r), col[r]):
                cut = min(cut, BACKBONE_RANKS.index(r) + 1)
                continue
            if up is None:
                continue
            # The lineage's own parent when it has the taxon, else the input's usual one.
            theirs = (lin if r == rank or same(lin.get(r), col[r]) else owner[own[r]]).get(up)
            if same(theirs, col[up]):
                continue
            if r == rank or source_lineage(up, col[up]) is not None:
                cut = min(cut, BACKBONE_RANKS.index(r))
            elif same(lin.get(r), col[r]) and tuple(lin.raw[:lin.pos[r] + 1]) != own[r]:
                # The backbone's parent is not in the input's vocabulary: the taxon then takes
                # the lineage the input usually gives it.
                cut = min(cut, BACKBONE_RANKS.index(r) + 1)
        usable = [r for r in chain if own[r] is not None and BACKBONE_RANKS.index(r) < cut]
        if not usable:
            row.update(decision='review', reason='; '.join(filter(None, [row['reason'], f'no rank of the backbone placement '
                       f'({row["backbone_lineage"]}) above the disagreement is in the taxonomy'])))
            continue
        star = usable[-1]
        prefix = own[star]
        new = list(prefix)
        problem = None
        if lin.pos.get(star) != len(new) - 1:
            problem = 'ranks between those the backbone gives, or a lineage of another depth, not rewritten'
        for r in BACKBONE_RANKS[BACKBONE_RANKS.index(star) + 1:BACKBONE_RANKS.index(rank) + 1]:
            if problem:
                break
            if r not in lin.pos:
                continue
            if lin.pos[r] != len(new) or not col.get(r):
                problem = (f'the backbone gives no {r}' if not col.get(r) else
                           'ranks between those the backbone gives, or a lineage of another depth, not rewritten')
                break
            raw = lin.raw[lin.pos[r]]
            new.append(raw if same(rank_name(raw).replace('_', ' '), col[r]) else styled(raw, col[r], r))
        if not problem:
            new += lin.raw[len(new):]
            if len(new) != len(lin.raw):
                problem = 'ranks between those the backbone gives, or a lineage of another depth, not rewritten'
        if problem:
            row.update(decision='review', reason='; '.join(filter(None, [row['reason'], problem])))
            continue
        changed = [r for r in BACKBONE_RANKS if r in lin.pos and not same(rank_name(new[lin.pos[r]]), lin.names[lin.pos[r]].strip())]
        if not changed:
            row.update(decision='kept', reason=row['reason'] or 'the backbone agrees')
            continue
        new_lin = Lineage(';'.join(new), ranks, unresolved)
        reasons = []
        if chosen['status'] != 'accepted' and live(chosen):
            reasons.append(f"backbone usage is {chosen['status']}")
        if len(changed) == 1 and changed[0] not in checked_ranks:
            reasons.append(f'only the {changed[0]} differs, and {changed[0]} is not checked: a {changed[0]} concept, not rewritten')
        for r in changed:
            if same(lin.get(r), col.get(r)):
                reasons.append(f'the backbone keeps it in {col[r]}, not rewritten')
            elif BACKBONE_RANKS.index(r) > BACKBONE_RANKS.index(star) and (r not in checked_ranks or r not in ('genus', 'species')) \
                    and not source_lineage(r, col[r]):
                # Only names follow the backbone's nomenclature; a rank above the genus keeps
                # the input's vocabulary.
                reasons.append(f'{col[r]} is not a {r} of the input')
        species = new_lin.key('species') if 'species' in lin.pos and lin.get('species') else 'ok'
        if species is None:
            reasons.append(f"the species {lin.get('species')} does not fit the genus {new_lin.get('genus')}")
        row['differs_at'] = changed[0]
        if reasons or note or not row['kingdom']:
            row.update(decision='review', reason='; '.join(filter(None, [row['reason']] + reasons)))
            continue
        row.update(decision='corrected', new_lineage=';'.join(new),
                   reason='; '.join(filter(None, [row['reason']] + [f'{r}: {lin.get(r) or "none"} -> {rank_name(new[lin.pos[r]])}'
                                                                     for r in changed])))
        for i in idx:
            new_lineages[i] = ';'.join(new)
    if names and coverage < a.min_coverage:
        for row in todo.values():
            row.update(decision='skipped', new_lineage='', reason=f'coverage {coverage:.1%} below {a.min_coverage:.0%}; '
                       f"was {row['decision']}: {row['reason']}")
        warnings.append(f'Taxonomy backbone check skipped: {coverage:.1%} of {len(names)} names at {cov_rank} found in '
                        f'{release}, below --taxonomy_backbone_min_coverage {a.min_coverage:.0%} ({summary}).')
        return finish([None] * len(rows))
    n = collections.Counter(r['decision'] for r in table)
    summary_lines.append(f'Taxonomy backbone {release}: {len(found)}/{len(names)} names at {cov_rank} found '
                         f'({coverage:.1%}; {summary}); ' + ', '.join(f'{k} {v}' for k, v in sorted(n.items())) + '.')
    finish(new_lineages)


if __name__ == '__main__':
    main()
