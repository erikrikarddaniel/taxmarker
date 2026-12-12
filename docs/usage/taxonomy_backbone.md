# Taxonomy backbone

A wrong genus lineage spoils every later step: the genus is compared with the wrong relatives, and its sequences are flagged, or hide real mislabels, for a reason that has nothing to do with the sequences.
UNITE files the six sequences of _Leichhardtia_, an Apocynaceae genus, under the conifers (Pinales, Cupressaceae), and the 18 of _Swartzia_, a legume, under the mosses (Dicranales, Ditrichaceae).
The pipeline therefore checks each genus against a taxonomic backbone right after the input preparation ([nf-core/taxmarker#78](https://github.com/nf-core/taxmarker/issues/78)).

## Choosing the backbone

`--taxonomy_backbone` takes:

| Value            | Backbone                                                                                                                                                               | If it cannot be downloaded or built |
| ---------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------- |
| `auto` (default) | The pinned Catalogue of Life release of `conf/taxonomy_backbones.config` (`col`, now COL26 Base of 2026-12-04)                                                         | The check is skipped with a warning |
| `col`            | The same release                                                                                                                                                       | The pipeline stops                  |
| `col=2026-12-04` | A release of the catalogue, by date                                                                                                                                    | The pipeline stops                  |
| `none`           | No check                                                                                                                                                               |                                     |
| a genus table    | A table written by an earlier run (`<id>.genera.tsv.gz`) or in the format below, used as it is                                                                         | The pipeline stops                  |
| a CoL archive    | A Catalogue of Life TextTree archive (`<date>_txtree.zip` from <https://download.checklistbank.org/col/monthly/>), or a ColDP export with the flattened classification | The pipeline stops                  |

The releases are pinned, not `latest_txtree.zip`, whose content changes every month: a rerun of the same command uses the same backbone.
A newer release is a new entry of the catalogue.

### Downloading once

A release is downloaded (53 MB) by the build step itself, and its genus table, an info file with its provenance, and the archive are published to `--taxonomy_backbone_cache`, by default `<outdir>/taxonomybackbone`.
The next run with the same cache finds the genus table there, and neither downloads nor builds anything; if only the archive is there, it is built again without a download.
Set `--taxonomy_backbone_cache` to a directory shared between runs, for example in a [custom configuration](../usage.md#custom-configuration), to download each release once for all of them.
No backbone is needed, and nothing is downloaded, when every lineage is a prokaryote's (GTDB's among them), or with `--upstream GTDB`.

### Without internet

Run the pipeline once where there is internet, or download the archive by hand, and give the genus table or the archive to `--taxonomy_backbone`, or copy them to `--taxonomy_backbone_cache`.

## What is checked

Ranks are read from their prefixes (`k__` or `d__`, `p__`, `c__`, `o__`, `f__`, `g__`, `s__`), or, without prefixes, the genus is the rank before a binomial, with the family and the order the two ranks above it.
When neither tells the genus rank (a lineage without prefixes that ends at the genus), nothing is checked and a warning says so.
The declared kingdom is the first rank that names one Catalogue of Life kingdom: `Viridiplantae` or `Plantae`, `Fungi`, `Metazoa` or `Animalia`, and a few others.
Placeholder names (`--unresolved_rank_pattern`) are not checked.

The usage of a genus name is chosen among the backbone's usages in the declared kingdom, preferring the family and then the order the taxonomy gives, without ever letting a synonym beat an accepted name, and an accepted name before a synonym.
A genus that the backbone only knows in another kingdom is `not_found`, never moved: _Morus_ declared a fungus does not become the mulberry or the gannet.

Only the placement of the genus is judged, in the taxonomy's own vocabulary; ranks are never renamed into the backbone's (UNITE's `p__Anthophyta` is not the Catalogue of Life's Tracheophyta).

| Decision    | When                                                                                                                                                                                                                                                                                                                                    | The lineage                                                                                                    |
| ----------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------- |
| `kept`      | The backbone places the genus in the family the taxonomy gives, or one of the two has no family                                                                                                                                                                                                                                         | Unchanged                                                                                                      |
| `corrected` | The backbone's single accepted usage is in a family the taxonomy itself files under another order (or a higher rank) than the genus, and the backbone puts it in another order too                                                                                                                                                      | Ranks down to the family replaced by the taxonomy's most common lineage of that family; genus and species kept |
| `review`    | The family differs within one order (a family concept that changed, such as Aceraceae and Sapindaceae), the backbone family is not one the taxonomy uses, several living usages compete, the usage is not accepted, no kingdom is declared, or the taxonomy has ranks between the family and the genus that the correction would change | Unchanged                                                                                                      |
| `not_found` | No genus of that name, or only in other kingdoms                                                                                                                                                                                                                                                                                        | Unchanged                                                                                                      |
| `skipped`   | prokaryote (GTDB's among them), placeholder genus, genus rank unknown, no backbone, or fewer than `--taxonomy_backbone_min_coverage` (0.8) of the genera found                                                                                                                                                                          | Unchanged                                                                                                      |

On the genera of UNITE (release of 2024-04-04) against COL26 Base, 99.7% of the 6,346 plant genera and 97.4% of the 5,223 fungal genera are found; 19 plant and 78 fungal genera are corrected, 163 and 302 listed for review.
The corrections include _Leichhardtia_ and _Swartzia_, but also genera where the Catalogue of Life follows an older classification than UNITE (for example green algae of Watanabeales and several fungal orders): read the decision table.

## Backbone table

`TAXONOMYBACKBONE_BUILD` writes, and `--taxonomy_backbone` accepts, a tab-separated table, plain or gzipped, with one row per usage of a genus name, so a homonym has several:

| Column           | Content                                                                              |
| ---------------- | ------------------------------------------------------------------------------------ |
| `genus`          | The genus name                                                                       |
| `kingdom`        | Its kingdom in the backbone                                                          |
| `status`         | `accepted`, `provisionally accepted`, `synonym`, `ambiguous synonym` or `misapplied` |
| `accepted_name`  | For a synonym, the accepted genus                                                    |
| `classification` | The accepted placement above the genus, `phylum:..;class:..;order:..;family:..`      |
| `id`             | The backbone's usage id, empty for a TextTree, which has none                        |
