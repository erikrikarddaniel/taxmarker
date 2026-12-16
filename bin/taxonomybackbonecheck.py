#!/usr/bin/env python3
# Written by Auguste Gardette and released under the MIT license, as part of nf-core/taxmarker.
"""Check the lineages of a prepared taxonomy against a taxonomic backbone.

Names are read by gnparser (Global Names) as the Catalogue of Life reads them: authorship,
underscores and a hybrid sign are left out of the canonical name, and an approximate or
compared name (`sp.`, `aff.`, `cf.`, a strain or OTU code), a hybrid formula, a virus or what
is not a scientific name (`uncultured fungus`, `NA`) is a placeholder, as is a name matching
--unresolved-pattern.

Each lineage is anchored on its finest name the backbone knows in its kingdom, among the
ranks of --check-ranks (species, genus, family, order, class), as CurateMake's matcher does. The
kingdom is the CoL kingdom the lineage names, or --kingdom, or else the one the backbone
places most of the lineage's ranks in, when at least two ranks agree on it and no other
kingdom has as many; a homonym in another kingdom is never taken. A species the backbone
lacks matches a species of its genus with the same stem, as gnparser stems it, when the two
endings are one epithet in another gender or a genitive with one i or two (ENDINGS); another
species of that stem, or a species or genus one letter from one of its genus or family, is
only suggested, for review. A synonym is followed to its
accepted name only when the accepted placement shares the lineage's family, order or
class. The lineage is then rewritten from the backbone's placement of the anchor, in the
input's own vocabulary: the ranks down to the finest taxon the input also has, and agrees
on, come from the input's own lineage of that taxon, and only the ranks below it take the
backbone's names; the checked class, phylum and kingdom then take the backbone's names,
even ones the input does not use. A lineage is `kept`, `corrected`, listed for `review` (an undetermined
kingdom, an ambiguous or unsupported usage, a suggested spelling, a change confined to an
unchecked rank, a name the input lacks at an unchecked rank, another depth), `renamed` (only
the class, phylum or kingdom take the backbone's names), `not_found`
or `skipped` (prokaryote, placeholder, rank unknown, no backbone, coverage below
--min-coverage).

Ranks are named by their `k__`-style prefixes, by --ranks, or, without either, by a
trailing binomial (species and genus, with the family and order the two ranks above it).
"""
import argparse
import collections
import functools
import json
import os
import re
import subprocess
import sys
import zlib
from taxmarker_common import BACKBONE_COLUMNS, BACKBONE_NAMED, BACKBONE_RANKS, PROKARYOTES, RANK_PREFIX, fold, is_any_synonym, opener, rank_name

PREFIX_RANK = {'k': 'kingdom', 'd': 'domain', 'p': 'phylum', 'c': 'class', 'o': 'order',
               'f': 'family', 'g': 'genus', 's': 'species'}
CHECKABLE = ('species', 'genus', 'family', 'order', 'class', 'phylum', 'kingdom')
# Ranks whose names follow the backbone's, written even when the taxonomy has no such name
# (Magnoliopsida for Eudicotyledonae), so that one taxon never sits under two of them.
UPPER = ('class', 'phylum', 'kingdom')
# Ranks whose names gnparser reads; a kingdom or domain is compared as written.
PARSED = ('phylum', 'class', 'order', 'family', 'genus', 'species')
# Words that make a name a placeholder, as CurateMake's normalisation has them; gnparser
# would read most of them as a name once capitalised.
NOT_NAMES = {'na', 'n/a', 'none', 'null', 'unknown', 'unidentified', 'unclassified', 'uncultured', 'environmental',
             'metagenome', 'unassigned', 'undetermined', 'unspecified', 'mixture'}
UNKNOWN_RANK = 'rank unknown (prefix the ranks, or give --ranks)'
PROKARYOTE = 'prokaryote: the CoL is not its backbone'
SUBGENUS = re.compile(r'^([A-Z][a-z]+) \([A-Z][a-z]+\)$')
COLUMNS = ['genus', 'kingdom', 'kingdom_source', 'source_lineage', 'anchor_rank', 'anchor', 'anchor_status', 'match',
           'backbone_kingdom', 'backbone_lineage', 'new_lineage', 'decision', 'differs_at', 'reason', 'suggestion',
           'merges', 'backbone_id', 'release', 'rows']
# Endings of one Latin or Greek epithet in its genders (alba, albus, album; sinensis,
# sinense; ruber, rubra; silvester, silvestris; glaucocarpos, glaucocarpa; minor, minus),
# and of a genitive written with one i or two (martini, martinii). Other endings make another name: caricis (of Carex) and
# caricae (of Carica) are two fungi, peplis and peplus two spurges.
ENDINGS = (('us', 'a', 'um'), ('is', 'e'), ('er', 'ra', 'rum', 'era', 'erum'), ('er', 'ris', 're'), ('os', 'on', 'a'),
           ('or', 'us'), ('ii', 'i'))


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
        self.canon, self.stems = {}, {}
        # Whether the species is written below its binomial (a subspecies, a variety).
        self.infraspecific = False

    def written(self, rank):
        """The name at `rank` as written, or None when absent or a placeholder."""
        i = self.pos.get(rank)
        if i is None or i >= len(self.names):
            return None
        name = self.names[i].strip()
        if not name or (self.unresolved and self.unresolved.search(name)):
            return None
        return None if name.replace('_', ' ').split()[0].lower() in NOT_NAMES else name

    def to_parse(self, rank):
        """What gnparser reads for `rank`: a species epithet given alone follows its genus."""
        name = self.written(rank)
        if not name:
            return None
        name = ' '.join(name.replace('_', ' ').split())
        # A genus written with its subgenus (BOLD's Carabus (Megodontus)) is the genus.
        name = SUBGENUS.sub(r'\1', name) if rank != 'species' else name
        genus = self.written('genus')
        if rank == 'species' and ' ' not in name and genus:
            name = ' '.join(genus.replace('_', ' ').split() + [name])
        return fold(name)

    def texts(self):
        """Every string gnparser reads for the lineage: a name written in lower case
        (UNITE's f__watanabeaceae) is read capitalised too, as the comparison ignores case."""
        for text in map(self.to_parse, PARSED):
            if text:
                yield text
                if text[0].islower():
                    yield text[0].upper() + text[1:]

    def read(self, parsed):
        """Take the canonical names and stems gnparser gave for the strings of texts()."""
        for rank in PARSED:
            text = self.to_parse(rank)
            if text:
                record = parsed.get(text)
                if text[0].islower() and not (record or {}).get('parsed'):
                    record = parsed.get(text[0].upper() + text[1:])
                name, stem = canonical(record, rank)
                self.canon[rank], self.stems[rank] = (fold(name), fold(stem)) if name else (None, None)
                if rank == 'species' and name:
                    self.infraspecific = record.get('cardinality', 0) > 2

    def get(self, rank):
        """The name at `rank` (canonical for the ranks gnparser reads), or None when absent
        or a placeholder."""
        return self.canon.get(rank) if rank in PARSED else self.written(rank)

    def key(self, rank):
        """The name to look up at `rank`: a species as its binomial, and only when it
        agrees with the genus."""
        name = self.get(rank)
        if rank != 'species' or not name:
            return name
        genus = self.get('genus')
        return name if not genus or name.split(' ', 1)[0] == genus else None

    def prokaryote(self):
        return any(n.strip().lower() in PROKARYOTES for n in self.names)

    def named_kingdom(self, kingdoms):
        """The CoL kingdom the lineage names, its kingdom or domain rank first; `kingdoms`
        maps the backbone's kingdoms, lowercased, to their spelling."""
        first = [self.pos[r] for r in ('kingdom', 'domain') if r in self.pos]
        for i in first + [i for i in range(len(self.names)) if i not in first]:
            name = rank_name(self.names[i]).lower()
            if name in kingdoms:
                return kingdoms[name]
        return None


def gnparse(texts, jobs=1):
    """{text: gnparser's record} for each text."""
    texts = sorted(set(texts))
    if not texts:
        return {}
    try:
        p = subprocess.run(['gnparser', '--format', 'compact', '--jobs', str(jobs)], input='\n'.join(texts) + '\n',
                           capture_output=True, text=True)
    except FileNotFoundError:
        sys.exit('gnparser not found: the check reads names with gnparser (bioconda::gnparser).')
    records = [json.loads(line) for line in p.stdout.splitlines() if line.strip()]
    if p.returncode or len(records) != len(texts):
        sys.exit(f'gnparser failed on {len(texts)} names: {p.stderr.strip()[-500:]}')
    return dict(zip(texts, records))


def canonical(record, rank):
    """(canonical name, stem) of a gnparser record at `rank`, or (None, None) for a
    placeholder: an approximate (`sp.`, `aff.`) or compared (`cf.`) name, a hybrid
    formula, a virus, an unparsed tail (a strain code), or no name of that rank."""
    if not record or not record.get('parsed') or record.get('surrogate') or record.get('virus') \
            or record.get('hybrid') == 'HYBRID_FORMULA' or record.get('tail'):
        return None, None
    words, stems = record['canonical']['simple'].split(), record['canonical']['stemmed'].split()
    cardinality = record.get('cardinality', 0)
    if rank == 'species':
        return (' '.join(words[:2]), ' '.join(stems[:2])) if cardinality >= 2 else (None, None)
    return (words[0], stems[0]) if cardinality == 1 else (None, None)


def distance(a, b, limit):
    """Edit distance of a and b, an adjacent transposition counting one, or limit + 1
    once it is larger than limit."""
    if abs(len(a) - len(b)) > limit:
        return limit + 1
    before, prev = None, list(range(len(b) + 1))
    for i in range(1, len(a) + 1):
        cur = [i] + [0] * len(b)
        for j in range(1, len(b) + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
            if i > 1 and j > 1 and a[i - 1] == b[j - 2] and a[i - 2] == b[j - 1]:
                cur[j] = min(cur[j], before[j - 2] + 1)
        if min(cur) > limit:
            return limit + 1
        before, prev = prev, cur
    return min(prev[-1], limit + 1)


def same_epithet(a, b):
    """Whether two epithets of one stem are the same name in another gender (ENDINGS)."""
    return any(x != y and a.endswith(x) and b.endswith(y) and a[:len(a) - len(x)] == b[:len(b) - len(y)]
               for group in ENDINGS for x in group for y in group)


def usage(header, parts):
    row = dict(zip(header, parts))
    row.setdefault('extinct', '')
    row['ranks'] = {'kingdom': row['kingdom'], **dict(p.split(':', 1) for p in row['classification'].split(';') if ':' in p)}
    return row


def read_backbone(path, wanted, phyla_wanted=(), genera=(), families=()):
    """What the check needs of the backbone table, read in one pass: the usages
    {(rank, name): [usage]} of the names in `wanted`, a usage being a table row with its
    ranks; the backbone's kingdoms {lowercased: spelling}; the kingdoms of the phyla in
    `phyla_wanted`; and, for near names, the species lines of `genera` and the genus lines
    of the families in `families`."""
    usages, phyla = collections.defaultdict(list), collections.defaultdict(set)
    species_of, genera_of = collections.defaultdict(list), collections.defaultdict(list)
    kingdoms = {}
    try:
        with opener(path) as fh:
            header = fh.readline().rstrip('\r\n').split('\t')
            missing = [c for c in BACKBONE_COLUMNS if c not in header]
            if missing:
                sys.exit(f'Backbone table {path} lacks the column(s): {", ".join(missing)}')
            n, r, k, c = (header.index(x) for x in ('name', 'rank', 'kingdom', 'classification'))
            for number, line in enumerate(fh, 2):
                if not line.strip():
                    continue
                parts = line.rstrip('\r\n').split('\t')
                if len(parts) < len(BACKBONE_COLUMNS):
                    sys.exit(f'Backbone table {path}, line {number}: {len(parts)} columns instead of {len(header)}; '
                             'is the file truncated?')
                name, rank, kingdom, classification = parts[n], parts[r], parts[k], parts[c]
                if kingdom and kingdom.lower() not in kingdoms:
                    kingdoms[kingdom.lower()] = kingdom
                if phyla_wanted and classification.startswith('phylum:'):
                    phylum = classification[7:].split(';', 1)[0]
                    if phylum in phyla_wanted:
                        phyla[phylum].add(kingdom)
                if (rank, name) in wanted:
                    usages[(rank, name)].append(usage(header, parts))
                # Kept as lines, split when used: a few hundred thousand of them.
                if rank == 'species' and genera and name.split(' ', 1)[0] in genera:
                    species_of[name.split(' ', 1)[0]].append(line.rstrip('\r\n'))
                elif rank == 'genus' and families:
                    family = next((p[7:] for p in classification.split(';') if p.startswith('family:')), None)
                    if family in families:
                        genera_of[family].append(line.rstrip('\r\n'))
    except (EOFError, OSError, zlib.error) as err:
        sys.exit(f'Backbone table {path} cannot be read ({err}); is it missing or truncated?')
    return usages, kingdoms, phyla, header, species_of, genera_of


def live(u):
    return not is_any_synonym(u['status'])


def resolved_name(u):
    return u['accepted_name'] if is_any_synonym(u['status']) else u['name']


def at(u, rank):
    return u['ranks'].get(rank) or None


def same(a, b):
    return bool(a) and bool(b) and a.lower() == b.lower()


def in_kingdom(u, kingdom):
    """Whether usage `u` is in `kingdom`; any usage is, when the kingdom is undetermined."""
    return not kingdom or same(at(u, 'kingdom'), kingdom)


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
    """The usage to anchor on, and a note when that choice is a guess. A misapplied name
    counts only when nothing else does, and among the usages the lineage's family and order
    leave, a living name beats a fossil one (Phaseolus L. the bean, not †Phaseolus Hennig
    the alga)."""
    cand = [u for u in cand if u['status'] != 'misapplied'] or cand
    for r in ('family', 'order'):
        if r in coarser(rank):
            cand = narrow(cand, r, lin.get(r))
    cand = [u for u in cand if not u.get('extinct')] or cand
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


def anchor(lin, kingdom, ranks, backbone, stems=None):
    """(rank, usage, note, misses, match) of the finest name of `ranks` the backbone knows
    in the kingdom, exactly or, for a species, by its stem (`stems`: {(kingdom, name):
    backbone name}); a homonym in another kingdom is never taken."""
    misses = []
    for rank in ranks:
        name = lin.key(rank)
        if not name:
            continue
        usages = backbone.get((rank, name), [])
        inside = [u for u in usages if in_kingdom(u, kingdom)]
        if inside:
            return rank, *pick(inside, lin, rank), misses, 'exact'
        if rank == 'species' and (stems or {}).get((kingdom or '', name)):
            stemmed = [u for u in backbone.get((rank, stems[(kingdom or '', name)]), []) if in_kingdom(u, kingdom)]
            if stemmed:
                return rank, *pick(stemmed, lin, rank), misses, 'stem'
        others = sorted({at(u, 'kingdom') or '?' for u in usages})
        misses.append(f'{rank} {name} ' + (f'not in {kingdom}; only in {", ".join(others)}' if usages else 'not found'))
    return None, None, None, misses, None


def infer_kingdom(lin, backbone, phyla):
    """(kingdom, how) of a lineage that names none: the CoL kingdom the backbone places most
    of its ranks in (their living usages, else any), when at least two ranks agree on it
    and no other kingdom has as many; else (None, why)."""
    ranks = collections.defaultdict(list)
    for rank in PARSED:
        name = lin.key(rank)
        if not name:
            continue
        if rank == 'phylum':
            found = phyla.get(name, set())
        else:
            usages = backbone.get((rank, name), [])
            found = {u['kingdom'] for u in ([u for u in usages if live(u)] or usages)}
        for k in found:
            if k:
                ranks[k].append(rank)
    if not ranks:
        return None, 'no declared kingdom, and no rank of the lineage is in the backbone'
    order = sorted(ranks.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    shown = '; '.join(f'{k}: {", ".join(r)}' for k, r in order)
    if len(order) > 1 and len(order[1][1]) == len(order[0][1]):
        return None, f'no declared kingdom, and its ranks place it in several ({shown})'
    if len(order[0][1]) < 2:
        return None, f'no declared kingdom, and only its {order[0][1][0]} places it ({shown})'
    return order[0][0], f'kingdom inferred ({shown})'


def near_names(name, pool):
    """The names of `pool` one letter from `name` (an insertion, a deletion, a substitution
    or two neighbours swapped): two letters already separate distinct epithets, such as
    eucalyptina and eucalypti."""
    return sorted({other for other in pool if distance(name.lower(), other.lower(), 1) == 1})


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
    if rank == 'species' and '_' in rank_name(raw):
        name = name.replace(' ', '_')
    return (m.group(0) if m else '') + name


def read_taxonomy(path):
    """The taxonomy's lines as (name, lineage); a line that is not a name and a lineage
    (blank, or without a tab) is (line, None), and is written back as it came."""
    lines = []
    with opener(path) as fh:
        for line in fh:
            line = line.rstrip('\r\n')
            name, tab, text = line.partition('\t')
            lines.append((name, text) if tab and line.strip() else (line, None))
    return lines


def parse_check_ranks(value):
    """The ranks of --check-ranks, finest first."""
    checked = CHECKABLE if value == 'all' else tuple(r for r in CHECKABLE if r in value.split(','))
    if not checked or value != 'all' and len(checked) != len(value.split(',')):
        sys.exit(f'--check-ranks {value}: give all, or some of {", ".join(CHECKABLE)}.')
    if not anchors(checked):
        sys.exit(f'--check-ranks {value}: give at least one of {", ".join(BACKBONE_NAMED)}, the ranks a lineage is found by.')
    return checked


def anchors(checked):
    """The checked ranks a lineage can be found by: those whose names the table holds."""
    return tuple(r for r in checked if r in BACKBONE_NAMED)


def skip_rows(groups, lins, checked, kingdom_option, release):
    """One decision row per distinct lineage, already `skipped` when nothing in it can be
    checked: ranks unknown, only placeholders, or a prokaryote."""
    prokaryote_option = bool(kingdom_option) and kingdom_option.lower() in PROKARYOTES
    table = []
    for text, idx in groups.items():
        lin = lins[text]
        row = dict(genus=lin.names[lin.pos['genus']].strip() if 'genus' in lin.pos else '', source_lineage=text,
                   release=release, rows=len(idx))
        if not any(r in lin.pos for r in anchors(checked)):
            row.update(decision='skipped', reason=UNKNOWN_RANK)
        elif not any(lin.key(r) for r in anchors(checked)):
            row.update(decision='skipped', reason='placeholder names only')
        elif prokaryote_option or (not kingdom_option and lin.prokaryote()):
            row.update(decision='skipped', reason=PROKARYOTE)
        table.append(row)
    return table


def set_kingdoms(todo, lins, option, kingdoms, backbone, phyla):
    """The kingdom of each lineage, and where it comes from: --kingdom, the CoL kingdom the
    lineage names, or the backbone's placement of its ranks (infer_kingdom)."""
    for text, row in todo.items():
        lin = lins[text]
        named = None if option else lin.named_kingdom(kingdoms)
        if option:
            row.update(kingdom=option, kingdom_source='option')
        elif named:
            row.update(kingdom=named, kingdom_source='lineage')
        else:
            kingdom, how = infer_kingdom(lin, backbone, phyla)
            row.update(kingdom=kingdom or '', kingdom_source='backbone' if kingdom else '', how=how)


def near_matches(todo, lins, keys, checked, backbone, header, species_of, genera_of, jobs):
    """Names the backbone lacks in their kingdom. A species with the stem of one species of
    its genus, by another ending of the same epithet (same_epithet), is that species:
    {(kingdom, name): backbone name}. A species of another ending, or a species or genus
    one letter from one of its genus or family, is only suggested: {lineage: [text]}."""
    name_at, kingdom_at = header.index('name'), header.index('kingdom')

    @functools.lru_cache(maxsize=None)
    def names_in(rank, parent, kingdom):
        """The backbone's species of genus `parent`, or genera of family `parent`, in `kingdom`."""
        lines = (species_of if rank == 'species' else genera_of).get(parent, ())
        return tuple(sorted({p[name_at] for p in (line.split('\t') for line in lines)
                             if not kingdom or same(p[kingdom_at], kingdom)}))

    def lacks(rank, name, kingdom):
        return not any(in_kingdom(u, kingdom) for u in backbone.get((rank, name), []))

    lost = {t: row for t, row in todo.items() if 'species' in checked and 'species' in keys[t]
            and lacks('species', keys[t]['species'], row['kingdom'])}
    pool = {t: names_in('species', keys[t]['species'].split(' ', 1)[0], row['kingdom']) for t, row in lost.items()}
    pool_stems = gnparse({c for names in pool.values() for c in names}, jobs)
    stems, suggestions = {}, collections.defaultdict(list)
    for text, row in todo.items():
        lin, kingdom = lins[text], row['kingdom']
        if text in lost:
            name = keys[text]['species']
            genus, epithet = name.split(' ', 1)
            same_stem = [c for c in pool[text] if fold(canonical(pool_stems.get(c), 'species')[1] or '') == lin.stems['species']]
            if len(same_stem) == 1 and same_epithet(epithet.lower(), same_stem[0].split(' ', 1)[1].lower()):
                stems[(kingdom, name)] = same_stem[0]
                if not backbone.get(('species', same_stem[0])):
                    backbone[('species', same_stem[0])] = [usage(header, p) for p in (line.split('\t') for line in species_of[genus])
                                                           if p[name_at] == same_stem[0]]
            else:
                near = same_stem or [f'{genus} {e}' for e in near_names(epithet, [c.split(' ', 1)[1] for c in pool[text] if ' ' in c])]
                if near:
                    suggestions[text].append(f"species {name}: {' or '.join(near)}?")
        genus = keys[text].get('genus')
        if 'genus' in checked and genus and lacks('genus', genus, kingdom) and lin.get('family'):
            near = near_names(genus, names_in('genus', lin.get('family'), kingdom))
            if near:
                suggestions[text].append(f"genus {genus}: {' or '.join(near)}?")
    return stems, suggestions


def measure_coverage(todo, lins, rank, backbone):
    """(names, found): the names at `rank`, each with its lineage's kingdom, and those the
    backbone knows there; a name counts once, however many lineages have it."""
    names, found = set(), set()
    for text, row in todo.items():
        name = lins[text].key(rank)
        if name:
            names.add((row['kingdom'], name))
            if any(in_kingdom(u, row['kingdom']) for u in backbone.get((rank, name), [])):
                found.add((row['kingdom'], name))
    return names, found


def place(todo, lins, checked, backbone, stems, suggestions):
    """The anchor of each lineage and the backbone's placement of it, {lineage: (rank,
    usage, note, placement)}; the decision of a lineage that cannot be placed."""
    placed = {}
    for text, row in todo.items():
        lin = lins[text]
        if 'species' in checked and lin.get('species') and lin.get('genus') and not lin.key('species'):
            row.update(decision='review', reason=f"the species {lin.get('species')} does not fit the genus {lin.get('genus')}")
            continue
        rank, chosen, note, misses, match = anchor(lin, row['kingdom'] or None, anchors(checked), backbone, stems)
        # A near genus is moot when the species is found: its placement gives the genus.
        shown = [s for s in suggestions.get(text, []) if rank != 'species' or not s.startswith('genus ')]
        if shown:
            row['suggestion'] = '; '.join(shown)
        if chosen is None:
            row.update(decision='not_found', reason='; '.join(misses + ([row['how']] if not row['kingdom'] else [])))
            continue
        col = {r: at(chosen, r) for r in coarser(rank) if at(chosen, r)}
        col[rank] = resolved_name(chosen)
        row.update(anchor_rank=rank, anchor=chosen['name'], anchor_status=chosen['status'], match=match,
                   backbone_kingdom=at(chosen, 'kingdom') or '', backbone_id=chosen['id'],
                   backbone_lineage=';'.join(f'{r}:{col[r]}' for r in BACKBONE_RANKS if r in col),
                   reason='; '.join(misses + ([] if row['kingdom'] else [row['how']]) + ([note] if note else [])
                                    + ([f'{lin.key(rank)} has the stem of {chosen["name"]}'] if match == 'stem' else [])))
        if chosen['status'] == 'misapplied':
            row.update(decision='review', reason=f"{chosen['name']} is a misapplied name ({col[rank]}), never followed")
        elif match == 'stem' and not live(chosen):
            row.update(decision='review', reason=f"{lin.key(rank)} has the stem of {chosen['name']}, a {chosen['status']} of "
                       f'{col[rank]}: two inferences, not followed')
        elif not live(chosen) and not any(same(col.get(r), lin.get(r)) for r in ('family', 'order', 'class')):
            row.update(decision='review', reason=f"{chosen['status']} of {col[rank]}, whose placement "
                       f"({row['backbone_lineage']}) shares no family, order or class with the lineage")
        else:
            placed[text] = (rank, chosen, note, col)
    return placed


class InputLineages:
    """The input's own lineage of each taxon, voted by the lineages that agree with the
    backbone on their anchor's parent, or by all of them when none does."""

    def __init__(self, groups, lins, placed):
        self.votes = collections.defaultdict(lambda: (collections.Counter(), collections.Counter()))
        self.owner = {}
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
                    self.owner.setdefault(prefix, lin)
                    everyone, agreeing = self.votes[(r, name.lower())]
                    everyone[prefix] += len(idx)
                    if agrees:
                        agreeing[prefix] += len(idx)

    def of(self, rank, name):
        """The input's usual lineage down to `name` at `rank`, or None when it has no such taxon."""
        everyone, agreeing = self.votes.get((rank, name.lower()), (None, None))
        voters = agreeing or everyone
        return voters.most_common(1)[0][0] if voters else None


def cut_otherwise(backbone, kingdom, rank, name, col):
    """Whether the lineage's `name` at `rank` is a synonym of the backbone's taxon there
    (Brassicales for Capparales)."""
    return any(same(resolved_name(u), col[rank])
               for u in backbone.get((rank, name), []) if in_kingdom(u, kingdom))


def upper_named(raw, col, checked, ranks, unresolved):
    """The lineage `raw` (a list of ranks) with the backbone's names at the checked ranks
    above the order, whatever lineage the rest came from."""
    new, pos = list(raw), Lineage(';'.join(raw), ranks, unresolved).pos
    for r in UPPER:
        if r in checked and r in pos and col.get(r) and not same(rank_name(new[pos[r]]).strip(), col[r]):
            new[pos[r]] = styled(new[pos[r]], col[r], r)
    return new


def rewrite(row, lin, placement, inputs, backbone, checked, ranks, unresolved):
    """The lineage rewritten from the backbone's placement, in the input's own vocabulary,
    or None; `row` takes the decision and its reason."""
    rank, chosen, note, col = placement
    parent = coarser(rank)[-1]

    def review(*why):
        """Listed for review, the lineage unchanged but for the backbone's names above the
        order, unless the usage or the kingdom is a guess."""
        row.update(decision='review', reason='; '.join(filter(None, [row['reason'], *why])))
        new = upper_named(lin.raw, col, checked, ranks, unresolved) if not note and row['kingdom'] else lin.raw
        if new == lin.raw:
            return None
        row['new_lineage'] = ';'.join(new)
        return row['new_lineage']

    if not col.get(parent) or not lin.get(parent):
        reason = row['reason'] or f'{parent} missing or a placeholder in the backbone or the lineage; not compared'
        new = upper_named(lin.raw, col, checked, ranks, unresolved)
        if note or new == lin.raw:
            row.update(decision='review' if note else 'kept', reason=reason)
            return None
        renamed = [r for r in UPPER[::-1] if r in lin.pos and new[lin.pos[r]] != lin.raw[lin.pos[r]]]
        row.update(decision='renamed', new_lineage=';'.join(new), differs_at=renamed[0],
                   reason='; '.join([reason] + [f'{r}: {lin.get(r)} -> {rank_name(new[lin.pos[r]])}' for r in renamed]))
        return ';'.join(new)
    # Each taxon of the placement the input has is placed by the input as the backbone
    # does, or not, when its rank is checked; the rewrite starts from the finest taxon
    # above every disagreement, so the input's own lineage is kept down to it.
    chain = [r for r in BACKBONE_RANKS[:BACKBONE_RANKS.index(rank) + 1] if col.get(r)]
    own = {r: (tuple(lin.raw[:lin.pos[r] + 1]) if r == rank else inputs.of(r, col[r])) for r in chain}
    # The rewrite may keep the input's lineage down to `cut` (exclusive): above a taxon the
    # input places elsewhere, or down to the backbone's taxon the lineage lacks.
    cut = len(BACKBONE_RANKS)
    for r in chain:
        if r == rank and not same(col[rank], lin.key(rank)):
            cut = min(cut, BACKBONE_RANKS.index(r))
            continue
        up = next((c for c in reversed(coarser(r)) if col.get(c)), None)
        if own[r] is None or r not in checked or r in UPPER:
            continue
        if r != rank and lin.get(r) and not same(lin.get(r), col[r]):
            cut = min(cut, BACKBONE_RANKS.index(r) + 1)
            continue
        if up is None:
            continue
        # The lineage's own parent when it has the taxon, else the input's usual one.
        theirs = (lin if r == rank or same(lin.get(r), col[r]) else inputs.owner[own[r]]).get(up)
        if same(theirs, col[up]):
            continue
        if r == rank or inputs.of(up, col[up]) is not None:
            cut = min(cut, BACKBONE_RANKS.index(r))
        elif same(lin.get(r), col[r]) and tuple(lin.raw[:lin.pos[r] + 1]) != own[r]:
            # The backbone's parent is not in the input's vocabulary: the taxon then takes
            # the lineage the input usually gives it.
            cut = min(cut, BACKBONE_RANKS.index(r) + 1)
    usable = [r for r in chain if own[r] is not None and BACKBONE_RANKS.index(r) < cut]
    if not usable:
        return review(f'no rank of the backbone placement ({row["backbone_lineage"]}) above the disagreement is in the taxonomy')
    star = usable[-1]
    new = list(own[star])
    depth = 'ranks between those the backbone gives, or a lineage of another depth, not rewritten'
    problem = depth if lin.pos.get(star) != len(new) - 1 else None
    for r in BACKBONE_RANKS[BACKBONE_RANKS.index(star) + 1:BACKBONE_RANKS.index(rank) + 1]:
        if problem:
            break
        if r not in lin.pos:
            continue
        if lin.pos[r] != len(new) or not col.get(r):
            problem = depth if col.get(r) else f'the backbone gives no {r}'
            break
        raw = lin.raw[lin.pos[r]]
        # A name the backbone agrees with is kept as written, authorship or variety included.
        new.append(raw if same(lin.get(r) if r in PARSED else rank_name(raw).replace('_', ' '), col[r]) else styled(raw, col[r], r))
    if not problem:
        new += lin.raw[len(new):]
        if len(new) != len(lin.raw):
            problem = depth
    if problem:
        return review(problem)
    moved = new
    new = upper_named(new, col, checked, ranks, unresolved)
    changed = [r for r in BACKBONE_RANKS if r in lin.pos and not same(rank_name(new[lin.pos[r]]), lin.names[lin.pos[r]].strip())]
    # The ranks that only took the backbone's name, the lineage staying where it was.
    renamed = {r for r in changed if same(rank_name(moved[lin.pos[r]]), lin.names[lin.pos[r]].strip())}
    if all(r in UPPER for r in changed):
        # Unless the backbone places it under a taxon the taxonomy lacks, and so cannot be moved
        # to, other than a synonym of the lineage's own taxon (cut_otherwise).
        lacking = [r for r in CHECKABLE if r not in UPPER and lin.get(r) and col.get(r) and not same(lin.get(r), col[r]) and not inputs.of(r, col[r])]
        other = [r for r in lacking if cut_otherwise(backbone, row['kingdom'], r, lin.key(r), col)]
        elsewhere = [f'{r}: {lin.get(r)}, the backbone has {col[r]}, not a name of the taxonomy' for r in lacking if r not in other]
        if elsewhere:
            return review(*elsewhere)
    if not changed:
        # The backbone agrees, unless its usage was a guess among several.
        agrees = 'the backbone agrees' + ''.join(f'; {r}: {lin.get(r)}, {col[r]} in the backbone' for r in other)
        row.update(decision='review' if note else 'kept', reason=row['reason'] or agrees)
        return None
    new_lin = Lineage(';'.join(new), ranks, unresolved)
    # Its names are the input's, already read, or the backbone's, already canonical.
    new_lin.canon = {r: lin.canon.get(r) if new[i] == lin.raw[i] else rank_name(new[i]).replace('_', ' ')
                     for r, i in lin.pos.items() if r in PARSED}
    reasons = []
    if chosen['status'] != 'accepted' and live(chosen):
        reasons.append(f"backbone usage is {chosen['status']}")
    if len(changed) == 1 and changed[0] not in checked:
        reasons.append(f'only the {changed[0]} differs, and {changed[0]} is not checked: a {changed[0]} concept, not rewritten')
    for r in changed:
        if same(lin.get(r), col.get(r)):
            reasons.append(f'the backbone keeps it in {col[r]}, not rewritten')
        elif BACKBONE_RANKS.index(r) > BACKBONE_RANKS.index(star) and (r not in checked or r not in ('genus', 'species')) \
                and r not in UPPER and not inputs.of(r, col[r]):
            # Only names follow the backbone's nomenclature; a rank above the genus keeps
            # the input's vocabulary.
            reasons.append(f"{col[r]} is not {'an' if r == 'order' else 'a'} {r} of the input")
    if 'species' in changed and lin.infraspecific:
        reasons.append(f"{rank_name(lin.raw[lin.pos['species']])} names a taxon below the species, which is not renamed "
                       'with it')
    if 'species' in lin.pos and lin.get('species') and new_lin.key('species') is None:
        reasons.append(f"the species {lin.get('species')} does not fit the genus {new_lin.get('genus')}")
    if row.get('suggestion'):
        reasons.append('a near name is suggested')
    row['differs_at'] = next((r for r in changed if r not in renamed), changed[0])
    if reasons or note or not row['kingdom']:
        return review(*reasons)
    row.update(decision='renamed' if renamed == set(changed) else 'corrected', new_lineage=';'.join(new),
               reason='; '.join(filter(None, [row['reason']] + [f'{r}: {lin.get(r) or "none"} -> {new_lin.get(r)}'
                                                                 for r in changed])))
    if 'species' in changed:
        row['new_species'] = new_lin.get('species')
    return ';'.join(new)


def align_upper(groups, lins, table, new_by_text, checked, ranks, unresolved):
    """One genus, one class, phylum and kingdom: a lineage the check left as it was (an
    ambiguous species, a stem match) takes the backbone's names that the other lineages of its
    genus, written alike above it, were all given."""
    def upper(raw):
        pos = Lineage(';'.join(raw), ranks, unresolved).pos
        return tuple((r, pos[r]) for r in UPPER if r in checked and r in pos)

    def key(text):
        lin = lins[text]
        return (lin.get('genus') or '').lower(), tuple(lin.raw[i] for _, i in upper(lin.raw))

    given = collections.defaultdict(set)
    for text in groups:
        if new_by_text.get(text):
            new = new_by_text[text].split(';')
            given[key(text)].add(tuple(new[i] for _, i in upper(new)))
    for text, row in zip(groups, table):
        names = given.get(key(text), set())
        if new_by_text.get(text) or row.get('decision') not in ('review', 'not_found') or not key(text)[0] or len(names) != 1:
            continue
        new = list(lins[text].raw)
        for (_, i), name in zip(upper(new), next(iter(names))):
            new[i] = name
        if new != lins[text].raw:
            new_by_text[text] = row['new_lineage'] = ';'.join(new)
            row['reason'] = '; '.join(filter(None, [row['reason'], 'the class, phylum and kingdom of the other lineages of its genus']))


def flag_merges(todo, lins):
    """Mark each lineage corrected through a synonym whose new species another species of
    the input also ends as: following the synonym merges two species of the input into one.
    A spelling of the same name (a stem match) is no merge. Returns how many species of the
    backbone the input's species merge into."""
    sources = collections.defaultdict(set)
    for text, row in todo.items():
        species = lins[text].get('species')
        if species and row.get('decision') in ('kept', 'renamed', 'corrected', 'review'):
            final = row.get('new_species') if row.get('decision') == 'corrected' and row.get('new_species') else species
            sources[final.lower()].add(species)
    merged = set()
    for text, row in todo.items():
        if row.get('decision') == 'corrected' and row.get('new_species') and row.get('match') != 'stem':
            others = sorted(sources[row['new_species'].lower()] - {lins[text].get('species')})
            if others:
                row['merges'] = ', '.join(others)
                merged.add(row['new_species'].lower())
    return len(merged)


def write_outputs(a, lines, new_lineages, table, warnings, summary_lines):
    with open(a.output, 'w') as fh:
        for (name, text), new in zip(lines, new_lineages):
            print(name if text is None else name + '\t' + (new or text), file=fh)
    with open(a.decisions, 'w') as fh:
        print(*COLUMNS, sep='\t', file=fh)
        for row in table:
            print(*[row.get(c, '') for c in COLUMNS], sep='\t', file=fh)
    with open(a.warnings, 'w') as fh:
        for w in warnings:
            print(w, file=fh)
    with open(a.summary, 'w') as fh:
        for s in summary_lines:
            print(s, file=fh)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--taxonomy', required=True, help='prepared taxonomy, name<TAB>rank1;rank2;...')
    p.add_argument('--backbone', default='', help='name table; empty when none could be built')
    p.add_argument('--info', default='', help='info file of the build, for the release column')
    p.add_argument('--output', required=True, help='the taxonomy with corrected lineages: same rows, same order')
    p.add_argument('--decisions', required=True, help='one row per distinct lineage, with its decision')
    p.add_argument('--warnings', required=True, help='what needs the user\'s attention, such as a skipped check')
    p.add_argument('--summary', required=True, help='the coverage and decision counts, or why nothing was checked')
    p.add_argument('--check-ranks', default='all', help='ranks looked up and checked: all, or some of ' + ','.join(CHECKABLE))
    p.add_argument('--min-coverage', type=float, default=0.8,
                   help='skip the check when a smaller share of the checked names is found')
    p.add_argument('--kingdom', help='CoL kingdom of every lineage, when the lineages declare none')
    p.add_argument('--ranks', help='comma-separated rank names of unprefixed lineages')
    p.add_argument('--unresolved-pattern', default='', help='placeholder names, as --unresolved_rank_pattern')
    p.add_argument('--jobs', type=int, default=1, help='threads gnparser reads the names with')
    a = p.parse_args(argv)

    checked = parse_check_ranks(a.check_ranks)
    unresolved = re.compile(a.unresolved_pattern) if a.unresolved_pattern else None
    ranks = [r.strip().lower() for r in a.ranks.split(',')] if a.ranks else None
    lines = read_taxonomy(a.taxonomy)
    warnings, summary_lines = [], []
    release = release_label(a.backbone, a.info) if a.backbone else ''

    # One entry per distinct lineage.
    groups = collections.OrderedDict()
    for i, (_, text) in enumerate(lines):
        if text is not None:
            groups.setdefault(text, []).append(i)
    lins = {text: Lineage(text, ranks, unresolved) for text in groups}
    parsed = gnparse([t for lin in lins.values() for t in lin.texts()], a.jobs)
    for lin in lins.values():
        lin.read(parsed)
    table = skip_rows(groups, lins, checked, a.kingdom, release)
    unchanged = [None] * len(lines)

    def skip_all(reason, warning):
        warnings.append(warning)
        for row in table:
            if 'decision' not in row:
                row.update(decision='skipped', reason=reason)
        write_outputs(a, lines, unchanged, table, warnings, summary_lines)

    if all('decision' in row for row in table):
        unknown = sum(row['reason'] == UNKNOWN_RANK for row in table)
        if unknown:
            warnings.append(f'Taxonomy backbone check: nothing checked, the ranks of {unknown} lineage(s) are '
                            'unknown. Prefix the ranks (k__ ... g__).')
        else:
            summary_lines.append('Taxonomy backbone check: nothing to check (only prokaryote or placeholder names).')
        return write_outputs(a, lines, unchanged, table, warnings, summary_lines)
    if not a.backbone:
        return skip_all('no backbone', 'Taxonomy backbone check skipped: no backbone table could be built '
                        '(download or build failed); see the TAXONOMYBACKBONE_BUILD task.')

    todo = {text: row for text, row in zip(groups, table) if 'decision' not in row}
    # Every name of the lineages, to anchor them and to infer their kingdom; the species of
    # their genera and the genera of their families, for near names.
    keys = {}
    for text in todo:
        keys[text] = {r: name for r in PARSED for name in [lins[text].key(r)] if name}
    backbone, kingdoms, phyla, header, species_of, genera_of = read_backbone(
        a.backbone, {(r, n) for k in keys.values() for r, n in k.items() if r != 'phylum'},
        {k['phylum'] for k in keys.values() if 'phylum' in k},
        {k['species'].split(' ', 1)[0] for k in keys.values() if 'species' in k} if 'species' in checked else (),
        {lins[t].get('family') for t in todo if lins[t].get('family')} if 'genus' in checked else ())
    option = None
    if a.kingdom:
        option = kingdoms.get(a.kingdom.lower())
        if not option:
            sys.exit(f'--kingdom {a.kingdom}: not a kingdom of the backbone ({", ".join(sorted(kingdoms.values()))}).')
    set_kingdoms(todo, lins, option, kingdoms, backbone, phyla)
    # A lineage the backbone places among the prokaryotes, without naming its domain.
    for text in [t for t, row in todo.items() if row['kingdom'].lower() in PROKARYOTES]:
        todo.pop(text).update(decision='skipped', reason=PROKARYOTE)
    stems, suggestions = near_matches(todo, lins, keys, checked, backbone, header, species_of, genera_of, a.jobs)

    cov_rank = 'genus' if 'genus' in checked else checked[0]
    names, found = measure_coverage(todo, lins, cov_rank, backbone)
    coverage = len(found) / len(names) if names else 1.0
    by_kingdom = collections.defaultdict(lambda: [0, 0])
    for kingdom, name in names:
        by_kingdom[kingdom or 'undetermined'][1] += 1
        by_kingdom[kingdom or 'undetermined'][0] += (kingdom, name) in found
    summary = '; '.join(f'{k} {f}/{n}' for k, (f, n) in sorted(by_kingdom.items()))

    placed = place(todo, lins, checked, backbone, stems, suggestions)
    inputs = InputLineages(groups, lins, placed)
    new_by_text = {text: rewrite(todo[text], lins[text], placed[text], inputs, backbone, checked, ranks, unresolved)
                   for text in groups if text in placed}
    align_upper(groups, lins, table, new_by_text, checked, ranks, unresolved)
    new_lineages = [None] * len(lines)
    for text, idx in groups.items():
        for i in idx:
            new_lineages[i] = new_by_text.get(text)
    # A suggested spelling is for the user to judge, whatever else was decided.
    for row in todo.values():
        if row.get('suggestion') and row.get('decision') in ('kept', 'renamed'):
            row.update(decision='review', reason='; '.join(filter(None, [row['reason'], 'a near name is suggested'])))
    merged = flag_merges(todo, lins)
    if names and coverage < a.min_coverage:
        for row in todo.values():
            row.update(decision='skipped', new_lineage='', merges='', reason=f'coverage {coverage:.1%} below '
                       f"{a.min_coverage:.0%}; was {row['decision']}: {row['reason']}")
        warnings.append(f'Taxonomy backbone check skipped: {coverage:.1%} of {len(names)} names at {cov_rank} found in '
                        f'{release}, below --taxonomy_backbone_min_coverage {a.min_coverage:.0%} ({summary}).')
        return write_outputs(a, lines, unchanged, table, warnings, summary_lines)
    n = collections.Counter(r['decision'] for r in table)
    summary_lines.append(f'Taxonomy backbone {release}: {len(found)}/{len(names)} names at {cov_rank} found '
                         f'({coverage:.1%}; {summary}); ' + ', '.join(f'{k} {v}' for k, v in sorted(n.items())) + '.')
    if merged:
        summary_lines.append(f'Taxonomy backbone: following synonyms merges species of the taxonomy into {merged} species '
                             'of the backbone (the merges column of the decisions).')
    write_outputs(a, lines, new_lineages, table, warnings, summary_lines)


if __name__ == '__main__':
    main()
