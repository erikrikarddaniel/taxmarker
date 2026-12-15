# Taxonomy backbone

A wrong genus lineage spoils every later step: the genus is compared with the wrong relatives, and its sequences are flagged, or hide real mislabels, for a reason that has nothing to do with the sequences.
UNITE files the six sequences of _Leichhardtia_, an Apocynaceae genus, under the conifers (Pinales, Cupressaceae), and the 18 of _Swartzia_, a legume, under the mosses (Dicranales, Ditrichaceae).
The pipeline therefore checks each lineage against a taxonomic backbone right after the input preparation ([nf-core/taxmarker#78](https://github.com/nf-core/taxmarker/issues/78)).

By default, the check only reports: every decision is listed in `taxonomybackbone/`, and the run goes on with the input's own lineages.
With `--taxonomy_backbone_apply`, the lineages the backbone places elsewhere are rewritten, and all later steps use them.
Rewriting is the remedy when the input has wrong lineages, or synonyms: two names of one species, or a genus under two lineages, split one taxon in two, and SATIVA then reports its sequences as mislabels.

## Choosing the backbone

`--taxonomy_backbone` takes:

| Value            | Backbone                                                                                                                                                               | If it cannot be downloaded or built |
| ---------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------- |
| `auto` (default) | The pinned Catalogue of Life release of `conf/taxonomy_backbones.config` (`col`, now COL26 Base of 2026-12-04)                                                         | The check is skipped with a warning |
| `col`            | The same release                                                                                                                                                       | The pipeline stops                  |
| `col=2026-12-04` | A release of the catalogue, by date                                                                                                                                    | The pipeline stops                  |
| `none`           | No check                                                                                                                                                               |                                     |
| a name table     | A table written by an earlier run (`<id>.names.tsv.gz`) or in the format below, used as it is                                                                          | The pipeline stops                  |
| a CoL archive    | A Catalogue of Life TextTree archive (`<date>_txtree.zip` from <https://download.checklistbank.org/col/monthly/>), or a ColDP export with the flattened classification | The pipeline stops                  |

The releases are pinned, not `latest_txtree.zip`, whose content changes every month: a rerun of the same command uses the same backbone.
A newer release is a new entry of the catalogue.

### Downloading once

A release is downloaded (53 MB) by the build step itself, and its name table (36 MB), an info file with its provenance, and the archive are published to `--taxonomy_backbone_cache`, by default `<outdir>/taxonomybackbone`.
The next run with the same cache finds the name table there, and neither downloads nor builds anything; if only the archive is there, or the table was built by an older version of the pipeline whose table differs (`table_version` in the info file), it is built again without a download.
Set `--taxonomy_backbone_cache` to a directory shared between runs, for example in a [custom configuration](../usage.md#custom-configuration), to download each release once for all of them.
No backbone is needed, and nothing is downloaded, when every lineage is a prokaryote's (GTDB's among them), or with `--upstream GTDB`.

### Without internet

Run the pipeline once where there is internet, or download the archive by hand, and give the name table or the archive to `--taxonomy_backbone`, or copy them to `--taxonomy_backbone_cache`.

## What is checked

Ranks are read from their prefixes (`k__` or `d__`, `p__`, `c__`, `o__`, `f__`, `g__`, `s__`), or, without prefixes, the genus is the rank before a binomial, with the family and the order the two ranks above it.
When neither tells the ranks (a lineage without prefixes that ends at the genus, or MIDORI's names followed by taxon ids), nothing is checked and a warning says so.
Names are read by [gnparser](https://github.com/gnames/gnparser), the Global Names parser, as the Catalogue of Life reads them.
Authorship (`Russula (Schaeff.) Pers.`), underscores, a subgenus (`Carabus (Megodontus)`) and a hybrid sign (`Mentha_x_piperita`, `×Triticosecale`) are left out, and an infraspecific name is checked as its species and kept as written.
Diacritics, other dashes and the Cyrillic look-alikes a few Catalogue of Life names carry are made plain letters on both sides, so that _Neoramulariopsis unguis-cati_ is found however its dash is written.
An approximate or compared name (`sp.`, `aff.`, `cf.`, a strain or OTU code), a hybrid formula and what is not a scientific name (`uncultured fungus`, `NA`, UNITE's `GS21`) are placeholders, like the names matching `--unresolved_rank_pattern`, and are not checked.

The kingdom of a lineage is the Catalogue of Life kingdom it names (`k__Fungi`, `k__Plantae`).
A lineage that names none, such as UNITE's `k__Viridiplantae`, takes the kingdom the backbone places most of its ranks in, when at least two of them (phylum, class, order, family, genus, species) agree on it and no other kingdom has as many.
Otherwise its kingdom is undetermined, and the lineage is listed for review.
The `kingdom_source` column says which: `lineage` or `backbone` (or `option`, for a kingdom given to the check with `--kingdom` in `ext.args`).
A kingdom the sources disagree on is not reconciled: _Phytophthora_ declared in Protozoa is `not_found`, since the Catalogue of Life has it in Chromista.

`--taxonomy_backbone_ranks` names the ranks checked: `all` (default: every rank from the species to the kingdom), or some of them, such as `genus`.
Each lineage is anchored on its finest name of these ranks that the backbone knows in its kingdom, as CurateMake does; the phylum and kingdom are only compared, as the backbone table does not list their names.
Among the usages of that name, the family and then the order the taxonomy gives are preferred, a living name always beats a synonym and a fossil one (_Phaseolus_ L., not †_Phaseolus_ Hennig), and an accepted name a provisional one.
A name that the backbone only knows in another kingdom is never moved there: _Morus_ declared a fungus does not become the mulberry or the gannet.
A synonym is followed to its accepted name only when the accepted placement shares the lineage's family, order or class; otherwise it is listed for review.
With every rank checked, _Marsdenia australis_ in Apocynaceae becomes _Leichhardtia australis_, but _Stipularia_, known only as a synonym in Caryophyllaceae and Ranunculaceae, is never moved from Rubiaceae.
A name with several usages and none accepted, such as _Moolgarda_, provisionally accepted and a synonym of _Crenimugil_, is listed for review even when the lineage agrees with one of them.
A misapplied name (`auct.`, `sensu`) is never followed.
Following synonyms can merge two species of the taxonomy into one (_Gentiana epichysantha_ becomes _Gentiana panthaica_, which the taxonomy also has): the lineage is corrected, the `merges` column names the other species, and the summary counts them, since SATIVA then judges their sequences as one species.

A species the backbone lacks is matched to a species of its genus with the same stem, as gnparser stems the epithet, when the two endings are the same epithet in another gender (-us, -a, -um; -is, -e; -er, -ra, -rum; -er, -ris, -re; -os, -on, -a; -or, -us) or a genitive written with one i or two.
_Russula azureus_ is _Russula azurea_, _Paraboea martinii_ is _Paraboea martini_, and the lineage takes the backbone's spelling (`match` column: `stem`).
Other endings make other names, and are only suggested: _Cercospora caricis_ (of _Carex_) is not _Cercospora caricae_ (of _Carica_), and _Euphorbia peplis_ and _Euphorbia peplus_ are two spurges.
A stem match is never followed to a synonym, which would chain two inferences.
A species or genus one letter from a species of its genus or a genus of its family (_Russula azurae_, _Caiophora_) is only suggested, in the `suggestion` column, and the lineage is listed for review: two names one letter apart can be two taxa, and two letters already separate distinct epithets such as _eucalyptina_ and _eucalypti_.
No suggestion is made for a genus when its species is found, since the species gives the genus.

The lineage is then rewritten from the backbone's placement of the anchor, in the taxonomy's own vocabulary.
Going up that placement, each checked rank is compared with the lineage itself: a taxon it files elsewhere, or a backbone taxon it lacks, is a disagreement; above it, the finest taxon the taxonomy also has keeps the taxonomy's own lineage, and only the ranks below it take the backbone's names.
At the family and order, only names the taxonomy already uses are written: a backbone family or order it lacks sends the lineage to review, unless the lineage's own taxon is a synonym of that taxon (Brassicales for Capparales): the lineage is then kept, and the reason names the backbone's taxon.
Where the backbone's parent of a taxon is not a name of the taxonomy (UNITE's Jubulales against Lejeuneales), the taxon takes the lineage the taxonomy usually gives it.
UNITE's _Polygala_ thus moves from Polygalales to UNITE's own lineage of Fabales.
The class, phylum and kingdom, when checked, then take the backbone's names, even ones the taxonomy does not use, in every lineage the backbone places: UNITE's `k__Viridiplantae;p__Anthophyta;c__Eudicotyledonae` becomes `k__Plantae;p__Tracheophyta;c__Magnoliopsida`.
A lineage listed for review takes them too, unless its usage or kingdom is a guess; it then takes those the other lineages of its genus were all given, so that a genus is never filed under two classes.
Checking up to the order (`species,genus,family,order`) keeps the taxonomy's names above it.
A lineage the backbone finds no name of (`not_found`) keeps the taxonomy's names, and can so sit under a class the others were renamed from.

| Decision    | When                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       | The lineage                                                                                     |
| ----------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------- |
| `kept`      | The backbone agrees, or only cuts a family or order of the lineage another way, or the anchor's parent is missing on either side, and the usage is not a guess among several                                                                                                                                                                                                                                                                                                                               | Unchanged                                                                                       |
| `corrected` | The backbone places the anchor, or a checked taxon above it, elsewhere, or spells the species with another ending, and its usage is accepted or a supported synonym                                                                                                                                                                                                                                                                                                                                        | Rewritten as above; ranks finer than the anchor kept                                            |
| `renamed`   | Only the class, phylum or kingdom differ from the backbone's names (checked ranks), the lineage staying where it is                                                                                                                                                                                                                                                                                                                                                                                        | Rewritten as above; ranks finer than the anchor kept                                            |
| `review`    | A change confined to a rank that is not checked (with `genus`, a family concept such as Aceraceae and Sapindaceae), a name the taxonomy lacks at such a rank, an unsupported or misapplied synonym, a stem match onto a synonym, competing usages or none accepted, an undetermined kingdom, a suggested spelling, a species that does not fit its genus, in the input or after a rename, a renamed species written with its variety, a backbone name the taxonomy lacks above the genus, or another depth | Unchanged, but for the backbone's class, phylum and kingdom when the usage and kingdom are sure |
| `not_found` | No name of the checked ranks in its kingdom                                                                                                                                                                                                                                                                                                                                                                                                                                                                | Unchanged                                                                                       |
| `skipped`   | prokaryote (GTDB's among them, or placed among them by the backbone), placeholder names, ranks unknown, no backbone, or fewer than `--taxonomy_backbone_min_coverage` (0.8) of the genera found                                                                                                                                                                                                                                                                                                            | Unchanged                                                                                       |

On the genera of UNITE (release of 2024-04-04) against COL26 Base, 99.7% of the 6,346 plant genera and 97.4% of the 5,223 fungal genera are found.
Up to the order, 460 plant and 327 fungal genera are corrected, 173 and 153 listed for review; the coarsest change is a family for 78 and 171 of them and an order for 101 and 118, and 272 plant genera are renamed from a synonym (_Anagallis_ to _Lysimachia_).
With every rank checked, 465 plant and 352 fungal genera are corrected, the coarsest change being the class or phylum for 14 and 63 of them (Spizellomycetes to Chytridiomycetes, Mortierellomycota to Mucoromycota); 5,713 plant and 61 fungal genera are only renamed, for UNITE's names of the class, phylum and kingdom; 168 and 128 are listed for review.
With `genus` only, 297 plant (278 of them synonyms) and 76 fungal genera are corrected, 164 and 304 listed for review.
Read the decision table: the Catalogue of Life and UNITE sometimes follow different classifications (Brassicaceae under Capparales in the Catalogue of Life, under Brassicales in UNITE).

## Backbone table

`TAXONOMYBACKBONE_BUILD` writes, and `--taxonomy_backbone` accepts, a tab-separated table, plain or gzipped, with one row per usage of a class, order, family, genus or species name, so a homonym has several:

| Column           | Content                                                                                                                                            |
| ---------------- | -------------------------------------------------------------------------------------------------------------------------------------------------- |
| `name`           | The name; a species as its binomial                                                                                                                |
| `rank`           | `class`, `order`, `family`, `genus` or `species`                                                                                                   |
| `kingdom`        | Its kingdom in the backbone                                                                                                                        |
| `status`         | `accepted`, `provisionally accepted`, `synonym`, `ambiguous synonym` or `misapplied` (in a TextTree, a synonym written `auct.` or `sensu` someone) |
| `accepted_name`  | For a synonym, the accepted name                                                                                                                   |
| `classification` | The accepted placement above the name, `phylum:..;class:..;order:..;family:..;genus:..`                                                            |
| `id`             | The backbone's usage id, empty for a TextTree, which has none                                                                                      |
| `extinct`        | `true` for a fossil name (`†` in a TextTree); optional                                                                                             |
