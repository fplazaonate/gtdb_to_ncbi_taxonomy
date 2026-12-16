# gtdb_to_ncbi_taxonomy

Translate [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) classifications into the NCBI taxonomy, with NCBI taxids and the NCBI organism names under which the genomes can be submitted to NCBI.

The script is adapted from `gtdb_to_ncbi_majority_vote.py`, distributed with GTDB-Tk (Donovan Parks), which assigns NCBI names by majority vote over the genomes of each GTDB species cluster. This script anchors NCBI names on type material instead (**type priority**): type strains, type species of genera and NCBI RefSeq reference genomes, the majority vote being used when it is consistent with them. For the original majority vote, use `gtdb_to_ncbi_majority_vote.py` from GTDB-Tk.

**Submitting genomes to NCBI.** With `--output_format submittable`, the script provides a convenient way to submit genomes, such as MAGs classified with GTDB-Tk, to NCBI: for each genome, it gives the NCBI organism name and taxid to use in the submission (e.g. Muribaculaceae bacterium, taxid 2498093), in its plain and uncultured versions, with the full NCBI lineage. See [NCBI submittable names](#ncbi-submittable-names).

- [Installation](#installation)
- [Quick start](#quick-start)
- [Requirements and inputs](#requirements-and-inputs)
- [Options](#options)
- [Output](#output)
- [Method](#method)
- [Why type priority is better than the majority vote](#why-type-priority-is-better-than-the-majority-vote)
- [Limitations](#limitations)
- [NCBI taxids](#ncbi-taxids)
- [NCBI submittable names](#ncbi-submittable-names)
- [Credits and license](#credits-and-license)

## Installation

```bash
pip install gtdb-to-ncbi-taxonomy
```

or `uv tool install gtdb-to-ncbi-taxonomy`. This installs the `gtdb_to_ncbi_taxonomy` command. The script has no dependency: `gtdb_to_ncbi_taxonomy.py` can also be downloaded and run with `python gtdb_to_ncbi_taxonomy.py`.

## Quick start

```bash
gtdb_to_ncbi_taxonomy \
    --gtdbtk_output_dir gtdbtk_classify_out \
    --ar53_metadata_file ar53_metadata_r232.tsv.gz \
    --bac120_metadata_file bac120_metadata_r232.tsv.gz \
    --ncbi_taxdump_dir taxdump_20250907 \
    --output_file ncbi_taxonomy.tsv
```

This reports the NCBI classification of each genome.

To prepare the submission of the genomes to NCBI, add `--output_format submittable`: it reports the NCBI organism name and taxid to use for each genome.

## Requirements and inputs

- **Python 3.9 or later.** Only the standard library is used: GTDB-Tk does not need to be installed. Tested with Python 3.9 to 3.13, on the outputs of GTDB-Tk 2.8.0 with GTDB r232.
- **GTDB-Tk output** (`--gtdbtk_output_dir`): the output directory of `gtdbtk classify_wf`. The script reads `classify/<prefix>.ar53.summary.tsv` and `classify/<prefix>.bac120.summary.tsv`, or the same files placed directly in the directory. The GTDB-Tk trees are not needed.
- **GTDB metadata files** (`--ar53_metadata_file`, `--bac120_metadata_file`) of the GTDB release used by GTDB-Tk, e.g. `ar53_metadata_r232.tsv.gz` and `bac120_metadata_r232.tsv.gz`, from <https://data.gtdb.ecogenomic.org/releases/latest/>. Provide at least one of them; only the corresponding domains are processed (a warning gives the number of genomes of the other domain that are not translated). The script stops if more than 5 % of the genomes are assigned to GTDB taxa absent from the metadata files, a sign that GTDB-Tk used another GTDB release; below this threshold, these genomes are classified from their most resolved GTDB taxon present in the metadata files.
- **NCBI taxonomy dump** (`--ncbi_taxdump_dir`): the directory containing `nodes.dmp`, `names.dmp` and `merged.dmp`. Use the dump distributed with the same GTDB release, so that NCBI names and taxids match:

  `https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/taxdump_XXXXXXXX.tar.gz`

  where `XXXXXXXX` is the date of the NCBI taxonomy used by the GTDB release, e.g. `taxdump_20250907.tar.gz` for GTDB r232. A more recent dump also works (see [NCBI taxids](#ncbi-taxids)).

A run on about 460,000 genomes takes about one minute and 1.4 GB of memory, mostly to read the metadata files and the taxonomy dump.

## Options

| Option | Description |
|---|---|
| `--gtdbtk_output_dir` | Output directory of the GTDB-Tk classify workflow (required). |
| `--output_file` | Output file (required). |
| `--ncbi_taxdump_dir` | Directory of the NCBI taxonomy dump of the GTDB release (required). |
| `--ar53_metadata_file`, `--bac120_metadata_file` | GTDB metadata files (at least one is required). |
| `--gtdbtk_prefix` | Prefix of the GTDB-Tk output files (default: `gtdbtk`). |
| `--output_format` | `taxonomy` (default): NCBI classification and taxid. `submittable`: NCBI submittable names, plain and uncultured. See [Output](#output). |

## Output

A tab-separated file with a header and one line per genome, in the order of the GTDB-Tk summary files.

### `--output_format taxonomy` (default)

| Column | Description |
|---|---|
| `Genome ID` | Genome identifier, as in the GTDB-Tk output. |
| `GTDB classification` | GTDB-Tk classification. |
| `NCBI classification` | NCBI classification inferred by the chosen method, with the 7 GTDB ranks. |
| `NCBI taxid` | Taxid of the most resolved taxon of the NCBI classification (`NA` if none). |
| `Provenance` | Rule that produced the NCBI classification (see [Provenance](#provenance)). |

Example:

```
Genome ID           GTDB classification                                                                                               NCBI classification                                                                            NCBI taxid  Provenance
GB_GCA_017546805.1  d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__G3-4614;g__Caccoplasma_A;s__Caccoplasma_A sp017546805  d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Muribaculaceae;g__;s__                 2005473     type_material@order+majority_vote@family
RS_GCF_040096145.1  d__Bacteria;...;g__Enterobacter;s__Enterobacter intestinihominis                                                    d__Bacteria;...;g__Enterobacter;s__Enterobacter intestinihominis                                3133180     type_strain@species
```

### `--output_format submittable`

Use this format to submit genomes to NCBI: it gives, for each genome, the NCBI organism name and taxid under which it can be submitted.

| Column | Description |
|---|---|
| `Genome ID` | Genome identifier, as in the GTDB-Tk output. |
| `GTDB classification` | GTDB-Tk classification. |
| `NCBI submittable taxonomy` | NCBI lineage of the NCBI organism name under which the genome can be submitted; the name itself is the species (`s__`). See [NCBI submittable names](#ncbi-submittable-names). |
| `NCBI submittable taxid` | Its taxid. |
| `NCBI uncultured submittable taxonomy` | Same for the `uncultured` version of the name (`NA` for genomes classified to a species). |
| `NCBI uncultured submittable taxid` | Its taxid. |
| `Provenance` | Rule that produced the NCBI classification (see [Provenance](#provenance)). |

Example, for the same Muribaculaceae genome as above:

```
NCBI submittable taxonomy                d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Muribaculaceae;g__;s__Muribaculaceae bacterium
NCBI submittable taxid                   2498093
NCBI uncultured submittable taxonomy     d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Muribaculaceae;g__;s__uncultured Muribaculaceae bacterium
NCBI uncultured submittable taxid        2301481
```

## Method

The method starts from the NCBI classification of the genomes in the GTDB metadata files (column `ncbi_taxonomy`), and from the GTDB species cluster or GTDB taxon to which GTDB-Tk assigned each genome.

### Majority vote

As in the original GTDB-Tk script, a GTDB species cluster gets the NCBI taxon supported by a majority of its genomes, at the most resolved rank where there is a majority. This majority vote is the starting point of type priority. The original script classifies genomes not assigned to a GTDB species with the majority vote of the GTDB species clusters around their placement in the GTDB-Tk tree. This script does not use the trees, which are not written by default by GTDB-Tk 2 for bacteria: it uses the GTDB species clusters of their most resolved GTDB taxon instead. The original approach is available in `gtdb_to_ncbi_majority_vote.py` from GTDB-Tk.

### Type material priority

NCBI names are anchored on type material, i.e. the GTDB species representatives that are the type strain of a validly named NCBI species (`gtdb_type_designation_ncbi_taxa` = `type strain of species` in the GTDB metadata). Each species counts once, however many assemblies of its type strain exist. Type strains of *Candidatus* species are ignored: *Candidatus* names have no type strain, and the NCBI classification of these MAGs above the genus is often unreliable.

For each GTDB species cluster:

1. **Type strain.** If the GTDB representative of the cluster is the type strain of a validly named NCBI species, its NCBI classification is used. GTDB chooses type strains as representatives, and the one with nomenclatural priority when a cluster contains several of them.
2. **NCBI RefSeq reference genome.** Otherwise, if the cluster contains NCBI RefSeq reference genomes, their (majority) NCBI species is used.
3. **Type material of higher ranks.** Otherwise, the GTDB taxonomy is walked up from the genus until a GTDB taxon contains type material. At that rank:
   - the majority vote classification of the cluster is kept if its NCBI taxon at this rank is supported by the type material of the GTDB taxon. It can then be more resolved, e.g. down to the species. The vote is also kept if it is undefined at this rank (gap in the NCBI lineage) but compatible with the anchor below;
   - otherwise, the classification is truncated to the anchor: the NCBI taxon of the majority of the type strains of the GTDB taxon, else the NCBI taxon of the type species of genera if they all agree, else the NCBI taxon named like the GTDB taxon;
   - if there is no anchor (no majority), the next rank up is tried.
4. **GTDB species splits.** A cluster that is not classified to a species after step 3, and whose GTDB species was split by GTDB from the species of a type strain, takes the NCBI genus of this type strain. GTDB names such splits like the original species with a suffix, in the same GTDB genus, e.g. *Prevotella copri_C* split from *Prevotella copri*. The vote often keeps the genus of outdated labels, whereas the genus of the type strain is the current NCBI genus: *Prevotella copri_C* is classified in g__*Segatella*, the genus of *Segatella copri*, rather than g__*Prevotella*. The species is not given, as GTDB considers these clusters as distinct species.

Genomes that GTDB-Tk could not assign to a species are classified as in step 3, starting from their most resolved GTDB rank, with a majority vote over the GTDB species clusters of that GTDB taxon. The GTDB-Tk trees are not needed.

### Provenance

`<rank>` is `domain`, `phylum`, `class`, `order`, `family`, `genus` or `species`.

| Provenance | Meaning |
|---|---|
| `type_strain@species` | The GTDB representative of the cluster is the type strain of the NCBI species (rule 1). |
| `refseq_reference@species` | NCBI RefSeq reference genome(s) of the cluster (rule 2). |
| `type_material@<rank>+majority_vote@<rank2>` | Majority vote, whose NCBI taxon at `<rank>` is supported by the type material of the GTDB taxon at `<rank>` (rule 3). |
| `<anchor>@<rank>` | Majority vote absent or conflicting: classification truncated to the NCBI taxon supported by the type material of the GTDB taxon at `<rank>`. `<anchor>` is `type_strain_majority` (majority of the type strains), `type_species` (type species of genera, all agreeing) or `name_match` (NCBI taxon named like the GTDB taxon). |
| `<anchor>@<rank>+majority_vote@<rank2>` | Majority vote undefined at `<rank>` (gap in the NCBI lineage) but compatible with the anchor. |
| `gtdb_split@genus` | GTDB species split from the species of a type strain, e.g. *Prevotella copri_C* from *Prevotella copri*: NCBI genus of this type strain (rule 4). |
| `majority_vote@<rank>` | No usable type material in the GTDB lineage: majority vote, resolved down to `<rank>`. |
| `unresolved` | No NCBI classification could be inferred. |
| `unclassified` | Genome not classified by GTDB-Tk. |

## Why type priority is better than the majority vote

Under the codes of nomenclature, the name of a species is fixed by its type strain, and the name of a genus by its type species. A majority vote counts genomes instead, so its result depends on how many genomes were sequenced and how they were labelled. This fails in several common situations:

- **New species split from a heavily sequenced one.** When a species is described from strains that used to belong to a well-studied species, most genomes of the new species are still labelled with the old name. The majority vote returns the old name; the type strain gives the new one.
- **Renamed or reclassified taxa.** When a genus is split, or a species moved to another genus, most genomes keep their former label for a while.
- **Mislabelled genomes and MAGs.** The NCBI taxonomy of many MAGs is assigned automatically and is sometimes wrong at the phylum level. In clusters of a few MAGs, a few mislabelled genomes decide the result.
- **Novel species and genera.** Clusters without any genome named at the species or genus level get a vote at a high rank, often the phylum or the domain. Type material of the GTDB genus or family gives a much more resolved name.
- **Missing trees.** The original script needs the GTDB-Tk trees for genomes not assigned to a GTDB species, and GTDB-Tk 2 does not write the full bacterial tree by default. Type priority only needs the GTDB taxonomy.

### Results on GTDB r232

All 199,923 GTDB r232 species clusters (901,341 genomes) classified with type priority and with the majority vote, each genome taking the classification of its cluster:

| Most resolved NCBI rank | Type priority, species | Majority vote, species | Type priority, genomes | Majority vote, genomes |
|---|---:|---:|---:|---:|
| species | 26,825 | 25,409 | 507,144 | 465,090 |
| genus | 60,140 | 46,842 | 161,923 | 149,071 |
| family | 47,059 | 37,272 | 112,207 | 113,075 |
| order | 24,071 | 24,954 | 48,589 | 55,719 |
| class | 23,061 | 27,468 | 41,682 | 52,720 |
| phylum | 16,928 | 30,754 | 27,042 | 51,436 |
| domain | 1,839 | 7,212 | 2,754 | 14,196 |
| none | 0 | 12 | 0 | 34 |

- 42,000 more genomes are named at the species level, and the number of species clusters classified only to the phylum or the domain is halved (from 37,978 to 18,767).
- Type priority and the majority vote agree for 124,127 species clusters (62 %, 76 % of the genomes). Type priority is more resolved without contradicting the vote for 45,781 clusters (23 %), and gives a different taxon at some rank for 30,015 clusters (15 %, 8 % of the genomes).
- Most species clusters are MAGs without any named relative, which is why the gain is larger at the genus and family levels than at the species level when counting species clusters. Species with many genomes usually have a type strain, which is why the gain at the species level is larger when counting genomes.

### Examples

Number of GTDB r232 genomes in each cluster in parentheses.

**New species split from a well-known species.** The GTDB representative is the type strain of the new species, while most genomes still carry the former name:

| GTDB species | Majority vote | Type priority |
|---|---|---|
| *Enterobacter intestinihominis* (1,309) | *Enterobacter hormaechei* | *Enterobacter intestinihominis* |
| *Serratia sarumanii* (968) | *Serratia marcescens* | *Serratia sarumanii* |
| *Enterococcus_B lactis* (854) | *Enterococcus faecium* | *Enterococcus lactis* |
| *Ralstonia nicotianae* (502) | *Ralstonia pseudosolanacearum* | *Ralstonia nicotianae* |
| *Faecalibacterium longum* (331) | *Faecalibacterium prausnitzii* | *Faecalibacterium longum* (RefSeq reference) |
| *Stenotrophomonas sepilia* (184) | *Stenotrophomonas maltophilia* | *Stenotrophomonas sepilia* |
| *Burkholderia orbicola* (154) | *Burkholderia cenocepacia* | *Burkholderia orbicola* |
| *Coprococcus_A intestinihominis* (73) | *Coprococcus catus* | *Coprococcus intestinihominis* |
| *Methanocatella intestini* (47) | *Methanobrevibacter smithii* | *Methanobrevibacter intestini* |

**Reclassified species.** No name reaches a majority at the species level, but the type strain gives the current NCBI name:

| GTDB species | Majority vote | Type priority |
|---|---|---|
| *Prevotella rara* (30) | genus *Prevotella* | *Xylanibacter rarus* |
| *Bacteroides pullorum* (22) | genus *Bacteroides* | *Caecibacteroides pullorum* |

**Novel species.** The type strains of the other species of the GTDB genus give the NCBI genus:

| GTDB species | Majority vote | Type priority |
|---|---|---|
| *Anaerotardibacter* sp000434775 (16) | genus *Eggerthella* | genus *Anaerotardibacter* |
| *Porcipelethomonas* sp900554975 (14) | genus *Ruminococcus* | genus *Porcipelethomonas* |

**Mislabelled MAG clusters.** The NCBI labels of the MAGs contradict their placement in the GTDB tree:

| GTDB species | Majority vote | Type priority |
|---|---|---|
| *Erythrobacter* sp039967435 (112) | c__Gammaproteobacteria; g__*Marinomonas* | c__Alphaproteobacteria; g__*Erythrobacter* |
| *Roseburia* sp934309475 (4) | p__Bacteroidota; o__Bacteroidales | p__Bacillota; f__Lachnospiraceae; g__*Roseburia* |

**The vote is kept when type material supports it.** GTDB and NCBI genera do not always match. The GTDB genus *Prevotella* contains type strains of several NCBI genera, including *Segatella*. For *Prevotella copri_B* (230 genomes), the vote *Segatella copri* is supported by this type material and is kept (`type_material@genus+majority_vote@species`), rather than being replaced by *Prevotella*, the most frequent NCBI genus of these type strains.

## Limitations

- **NCBI name of the position rather than NCBI label.** Type priority gives the NCBI name that corresponds to the placement of a genome in the GTDB tree, which can differ from the label NCBI gives to the genomes themselves. For example, 1,415 of the 1,555 GTDB species of the order RF39 (GTDB class *Bacilli_A*, 3,664 genomes) are classified in p__Mycoplasmatota; c__Mollicutes, the NCBI classification of the type strains of this GTDB class (*Acholeplasma*, *Anaeroplasma*), whereas NCBI labels these MAGs p__Bacillota. Use the `Provenance` column to spot such cases, or `gtdb_to_ncbi_majority_vote.py` from GTDB-Tk if you need the NCBI labels.
- **GTDB species concept.** When GTDB merges several NCBI species into one cluster, the cluster takes the name with nomenclatural priority. The GTDB *Burkholderia mallei* cluster (2,069 genomes, most of them labelled *Burkholderia pseudomallei* at NCBI) is reported as *Burkholderia mallei*.
- **Truncated classifications.** When the vote contradicts the type material, the classification is truncated to the rank of the type material, and can be less resolved than the vote.
- ***Candidatus* taxa.** Type strains of *Candidatus* species are ignored. A cluster whose representative is a *Candidatus* "type strain" falls back to the NCBI RefSeq reference genomes or to the vote anchored on type material.

## NCBI taxids

NCBI taxids are taken from the NCBI taxonomy dump (`--ncbi_taxdump_dir`). Use the dump distributed with the GTDB release (see [Requirements and inputs](#requirements-and-inputs)), so that the NCBI names of the GTDB metadata and the taxids match. Each NCBI taxon name is looked up, in order:

1. among taxa of the same rank: scientific names, then synonyms. Homonyms are resolved with the lineage, and names are also matched without parenthetical authorities (e.g. `Candidatus X y (ex Smith et al. 2016)` matches `Candidatus X y`);
2. from the NCBI taxids of the GTDB genomes classified in this taxon, updated with `merged.dmp`. This handles taxa renamed by NCBI since the GTDB release, when a more recent dump is used;
3. among taxa of another rank (e.g. genera that NCBI turned into subgenera).

Some names are shared by several NCBI taxa of the same lineage, which only differ by their authority, e.g. *Novosphingobium album* (ex Hu et al. 2023) and *Novosphingobium album* (ex Liu et al. 2023), both reported as *Novosphingobium album* by GTDB. These homonyms are resolved for each GTDB species cluster: majority NCBI taxon of the cluster genomes carrying the name, then the validly published name (authority not quoted in `names.dmp`), then the NCBI taxon of the GTDB representative.

With the GTDB r232 metadata and the GTDB r232 taxonomy dump, all NCBI taxa used by type priority get a taxid.

## NCBI submittable names

`--output_format submittable` offers a convenient way to submit genomes classified with GTDB-Tk to NCBI. NCBI submissions need an organism name, ideally one that already exists in the NCBI taxonomy, and NCBI names genomes not identified to a species with placeholders such as Muribaculaceae bacterium or *Prevotella* sp., which are not part of 7-rank GTDB or NCBI classifications. For each genome, the script finds the right placeholder or species name in the NCBI taxonomy dump of the GTDB release, and reports it with its taxid and full NCBI lineage, ready to be used in the submission.

- **Plain names.** For a genome classified to a species, the NCBI scientific name of the species (e.g. *Anaerostipes hominis* (ex Lee et al. 2021)). Otherwise, the NCBI placeholder name of the most resolved rank for which it exists in the NCBI taxonomy, below the NCBI taxon of that rank: `<genus> sp.` (e.g. *Prevotella* sp.), `<taxon> bacterium` or `<taxon> archaeon` (e.g. Muribaculaceae bacterium), then `bacterium` or `archaeon`. When NCBI has no placeholder at a rank, the next rank up is used, e.g. Opitutales bacterium for the family Intestinicryptomonaceae. The name is never less resolved than the type material the classification is anchored on, e.g. Thermodesulfobacteriota bacterium rather than bacterium for Desulfobacterota MAGs labelled Deltaproteobacteria at NCBI.
- **Uncultured names.** The same with `uncultured <genus> sp.`, `uncultured <taxon> bacterium`, etc., looked up independently of the plain names, so both can come from different ranks: *Vescimonas* sp. and uncultured Oscillospiraceae bacterium, because NCBI has no "uncultured *Vescimonas* sp.". They are `NA` for genomes classified to a species: their submittable name is the species name, and NCBI has almost no "uncultured <species>" names.
- **NCBI scientific names.** Names may include NCBI's homonym disambiguation (e.g. *Bacillus* sp. (in: firmicutes)). Placeholders that NCBI names differently, with or without *Candidatus* or under an equivalent name, are reported under their NCBI scientific name, e.g. *Accumulibacter* sp. for *Candidatus* Accumulibacter, Nostocales cyanobacterium for Nostocales. Specific organisms named like placeholders, e.g. Flavobacteriaceae bacterium (ex Bugula neritina AB1), are not used.
- **Lineages.** The lineage of a submittable name is built from the taxonomy dump: ancestors of the submittable taxon from domain to genus, ranks not defined by NCBI being left empty. Muribaculaceae bacterium sits directly below the family, hence `f__Muribaculaceae;g__;s__Muribaculaceae bacterium`.

NCBI asks for MAG organism names that are taxonomically meaningful, at the lowest reliable rank, and present in the NCBI Taxonomy database. Its guidelines do not say whether these names should be plain (Muribaculaceae bacterium) or uncultured (uncultured Muribaculaceae bacterium), whereas ENA asks for environmental taxa, i.e. uncultured names, for MAGs, and DDBJ for names without "uncultured". Check the current guidelines of the archive you submit to.

## Credits and license

Adapted from `gtdb_to_ncbi_majority_vote.py` from [GTDB-Tk](https://github.com/Ecogenomics/GTDBTk), by Donovan Parks. Distributed under the GNU General Public License v3 or later (GPL-3.0-or-later), like the original script: see [LICENSE](https://github.com/metagenopolis/gtdb_to_ncbi_taxonomy/blob/main/LICENSE).

If you use this script, please also cite GTDB-Tk and the GTDB.
