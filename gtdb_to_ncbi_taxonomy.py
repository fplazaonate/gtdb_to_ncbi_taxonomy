#!/usr/bin/env python3

###############################################################################
#                                                                             #
#    This program is free software: you can redistribute it and/or modify     #
#    it under the terms of the GNU General Public License as published by     #
#    the Free Software Foundation, either version 3 of the License, or        #
#    (at your option) any later version.                                      #
#                                                                             #
#    This program is distributed in the hope that it will be useful,          #
#    but WITHOUT ANY WARRANTY; without even the implied warranty of           #
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the            #
#    GNU General Public License for more details.                             #
#                                                                             #
#    You should have received a copy of the GNU General Public License        #
#    along with this program. If not, see <http://www.gnu.org/licenses/>.     #
#                                                                             #
###############################################################################

"""Translate GTDB-Tk classifications into NCBI classifications.

Adapted from gtdb_to_ncbi_majority_vote.py (GTDB-Tk, Donovan Parks), which
assigns NCBI names by majority vote. The default method (type_priority) anchors
NCBI names on type material instead; the original majority vote is available
with --method majority. The output reports, for each genome, either the NCBI
classification and taxid (--output_format taxonomy) or the NCBI submittable
names, plain and uncultured, with their lineages and taxids (--output_format
submittable), a convenient way to submit the genomes to NCBI.

See README.md for the documentation: inputs, methods, output formats,
provenance values, NCBI taxids and NCBI submittable names.
"""

__prog_name__ = 'gtdb_to_ncbi_taxonomy.py'
__prog_desc__ = 'Translate GTDB to NCBI classification (type material priority or majority vote).'

__author__ = 'Florian Plaza Oñate'
__copyright__ = 'Copyright 2019 Donovan Parks, 2026 Florian Plaza Oñate'
__credits__ = ['Donovan Parks (gtdb_to_ncbi_majority_vote.py, GTDB-Tk)']
__license__ = 'GPL3'
__version__ = '0.4.0'
__maintainer__ = 'Florian Plaza Oñate'
__email__ = 'florian.plaza-onate@inrae.fr'
__status__ = 'Development'

import os
import re
import sys
import gzip
import argparse
import logging
import textwrap
import traceback
from array import array
from collections import defaultdict, Counter

import dendropy

from gtdbtk.biolib_lite.logger import logger_setup
from gtdbtk.config.output import (PATH_BAC120_TREE_FILE,
                                  PATH_AR53_TREE_FILE,
                                  PATH_BAC120_SUMMARY_OUT,
                                  PATH_AR53_SUMMARY_OUT)
from gtdbtk.exceptions import GTDBTkExit

SPECIES_IDX = 6
GENUS_IDX = 5
RANK_NAMES = ['domain', 'phylum', 'class', 'order', 'family', 'genus', 'species']

TYPE_STRAIN_OF_SPECIES = 'type strain of species'
REFSEQ_REFERENCE = 'reference genome'

# NCBI ranks matching the 7 ranks of GTDB / GTDB-formatted NCBI taxonomies
# (recent NCBI taxonomy dumps use 'domain' instead of 'superkingdom')
NCBI_RANK_INDEX = {'superkingdom': 0, 'domain': 0, 'phylum': 1, 'class': 2,
                   'order': 3, 'family': 4, 'genus': 5, 'species': 6}
NO_RANK = 255
IGNORED_NAME_CLASSES = {'type material', 'in-part'}
# other names under which NCBI may know a placeholder
PLACEHOLDER_ALIAS_CLASSES = {'equivalent name', 'synonym'}
TAXDUMP_FILES = ('nodes.dmp', 'names.dmp', 'merged.dmp')
MISSING_TAXID = 'NA'
# above this fraction of genomes assigned to GTDB taxa absent from the metadata
# files, GTDB-Tk and the metadata files are deemed to come from different GTDB
# releases
MAX_UNKNOWN_TAXA_FRACTION = 0.05
METADATA_COLUMNS = ('gtdb_taxonomy', 'ncbi_taxonomy', 'gtdb_genome_representative',
                    'gtdb_type_designation_ncbi_taxa', 'gtdb_type_species_of_genus',
                    'ncbi_refseq_category', 'ncbi_taxid')
DOMAINS = ('d__Bacteria', 'd__Archaea')
OUTPUT_FORMATS = ('taxonomy', 'submittable')
OUTPUT_HEADERS = {
    'taxonomy': ['Genome ID', 'GTDB classification', 'NCBI classification',
                 'NCBI taxid', 'Provenance'],
    'submittable': ['Genome ID', 'GTDB classification',
                    'NCBI submittable taxonomy', 'NCBI submittable taxid',
                    'NCBI uncultured submittable taxonomy', 'NCBI uncultured submittable taxid',
                    'Provenance']}


def placeholder_names(taxon, rank, is_archaea):
    """NCBI placeholder organism names for a genome classified to `taxon`
    (not a species): 'bacterium' / 'archaeon' for a domain, '<genus> sp.' for
    a genus and '<taxon> bacterium' / '<taxon> archaeon' otherwise.
    Returns (plain name, uncultured name)."""

    organism = 'archaeon' if is_archaea else 'bacterium'
    if rank == 0:
        name = organism
    else:
        base = re.sub(r'\s*\(.*?\)', '', taxon[3:]).strip()
        name = f'{base} sp.' if rank == GENUS_IDX else f'{base} {organism}'
    return name, f'uncultured {name}'


def candidatus_variants(name):
    """`name` and the same name with or without 'Candidatus', e.g.
    'Candidatus Accumulibacter sp.' and 'Accumulibacter sp.'."""

    prefix = 'uncultured ' if name.startswith('uncultured ') else ''
    base = name[len(prefix):]
    if ' ' not in base:
        # 'bacterium', 'archaeon'
        return [name]
    if base.startswith('Candidatus '):
        return [name, prefix + base[len('Candidatus '):]]
    return [name, f'{prefix}Candidatus {base}']


class NcbiTaxonomy(object):
    """NCBI taxonomy (taxdump) used to assign NCBI taxids to NCBI taxon names."""

    def __init__(self, taxdump_dir):
        """Initialization."""

        self.logger = logging.getLogger('timestamp')
        self.taxdump_dir = taxdump_dir

        self.parent = array('i')
        self.rank = bytearray()
        self.merged = {}
        self.taxids_of_name = defaultdict(list)   # name -> [(taxid, is scientific name)]
        self.names_of_taxid = defaultdict(set)    # taxid -> names (restricted to the loaded names)
        self.alias_taxids = defaultdict(list)     # equivalent name or synonym -> [taxid]
        self.validly_published = set()           # (taxid, name) with an unquoted authority
        self.scientific_name = {}                 # taxid -> NCBI scientific name

    def load(self, names):
        """Load the taxdump nodes, merged taxids and the given names."""

        self._load_nodes()
        self._load_merged()
        self._load_names(names)
        # taxa found under an alias are reported under their scientific name
        self.load_scientific_names({taxid for taxids in self.alias_taxids.values()
                                    for taxid in taxids})

    def _load_nodes(self):
        """Load parent and rank of each taxid (arrays indexed by taxid)."""

        taxids, parents, ranks = array('i'), array('i'), bytearray()
        with open(os.path.join(self.taxdump_dir, 'nodes.dmp')) as f:
            for line in f:
                fields = line.split('\t|\t', 3)
                taxids.append(int(fields[0]))
                parents.append(int(fields[1]))
                ranks.append(NCBI_RANK_INDEX.get(fields[2], NO_RANK))

        size = max(taxids) + 1
        self.parent = array('i', bytes(4 * size))
        self.rank = bytearray([NO_RANK]) * size
        for taxid, parent_taxid, rank in zip(taxids, parents, ranks):
            self.parent[taxid] = parent_taxid
            self.rank[taxid] = rank

        self.logger.info(f' - read {len(taxids):,} NCBI taxonomy nodes')

    def _load_merged(self):
        """Load merged (obsolete -> current) taxids."""

        with open(os.path.join(self.taxdump_dir, 'merged.dmp')) as f:
            for line in f:
                fields = line.split('\t|\t')
                self.merged[int(fields[0])] = int(fields[1].split('\t')[0])

    def _load_names(self, names):
        """Load the taxdump names that are in `names`.

        Names are also matched without parenthetical authorities, e.g.
        'Candidatus X y (ex Smith et al. 2016)' matches 'Candidatus X y'.
        Authorities are used to record which names are validly published: NCBI
        quotes the name in the authority of names that are not validly
        published (e.g. '"X y" Smith et al. 2020'). Equivalent names and
        synonyms are also recorded as aliases (see placeholder_taxid).
        """

        with open(os.path.join(self.taxdump_dir, 'names.dmp')) as f:
            for line in f:
                fields = line.split('\t|\t')
                name_class = fields[3].split('\t')[0]
                if name_class == 'authority':
                    self._record_authority(int(fields[0]), fields[1], names)
                    continue

                name = fields[1]
                if name not in names:
                    if '(' not in name:
                        continue
                    name = re.sub(r'\s*\(.*?\)', '', name).strip()
                    if name not in names:
                        continue

                if name_class in IGNORED_NAME_CLASSES:
                    continue

                taxid = int(fields[0])
                is_scientific = name_class == 'scientific name'
                self.taxids_of_name[name].append((taxid, is_scientific))
                self.names_of_taxid[taxid].add(name)
                if is_scientific:
                    self.scientific_name[taxid] = fields[1]
                elif name_class in PLACEHOLDER_ALIAS_CLASSES and name == fields[1]:
                    self.alias_taxids[name].append(taxid)

    def load_scientific_names(self, taxids):
        """Load the scientific names of taxids not loaded yet."""

        taxids = {taxid for taxid in taxids if taxid not in self.scientific_name}
        if not taxids:
            return

        with open(os.path.join(self.taxdump_dir, 'names.dmp')) as f:
            for line in f:
                fields = line.split('\t|\t')
                if fields[3].startswith('scientific name') and int(fields[0]) in taxids:
                    self.scientific_name[int(fields[0])] = fields[1]

    def load_ranked_names(self):
        """Load the scientific names of all taxa from domain to genus rank,
        to report the NCBI lineage of any taxid."""

        with open(os.path.join(self.taxdump_dir, 'names.dmp')) as f:
            for line in f:
                fields = line.split('\t|\t')
                if not fields[3].startswith('scientific name'):
                    continue
                taxid = int(fields[0])
                if taxid < len(self.rank) and self.rank[taxid] < SPECIES_IDX:
                    self.scientific_name.setdefault(taxid, fields[1])

    def lineage(self, taxid):
        """NCBI lineage of a taxid with the 7 GTDB-style ranks: its ancestors
        from domain to genus (ranks not defined by NCBI are left empty), and its
        own scientific name as species, e.g. d__Bacteria;p__Bacteroidota;
        c__Bacteroidia;o__Bacteroidales;f__Muribaculaceae;g__;s__Muribaculaceae
        bacterium."""

        prefixes = ['d__', 'p__', 'c__', 'o__', 'f__', 'g__', 's__']
        lineage = list(prefixes)
        for ancestor in self.path_to_root(taxid)[1:]:
            rank = self.rank[ancestor]
            if rank < SPECIES_IDX and len(lineage[rank]) == 3:
                lineage[rank] = prefixes[rank] + self.scientific_name.get(ancestor, '')
        lineage[SPECIES_IDX] = prefixes[SPECIES_IDX] + self.scientific_name.get(taxid, '')
        return lineage

    def placeholder_taxid(self, name, ancestor_taxid):
        """Taxid of the generic taxon named `name` below ancestor_taxid (e.g.
        'Muribaculaceae bacterium' below Muribaculaceae), or None.

        In order of preference, the taxon whose scientific name is `name`,
        possibly followed by NCBI's disambiguation (e.g. 'Bacillus sp. (in:
        firmicutes)'), or `name` with or without 'Candidatus' (e.g.
        'Accumulibacter sp.'), else whose equivalent name or synonym is `name`
        (e.g. 'Nostocales cyanobacterium' for 'Nostocales bacterium'). Aliases
        of placeholders of a more resolved taxon (e.g. a family for an order)
        and specific organisms such as 'Flavobacteriaceae bacterium (ex Bugula
        neritina AB1)' are ignored.
        """

        variants = candidatus_variants(name)
        for variant in variants:
            exact, disambiguated = [], []
            for taxid, is_scientific in self.taxids_of_name.get(variant, []):
                if not is_scientific or ancestor_taxid not in self.path_to_root(taxid):
                    continue
                scientific_name = self.scientific_name.get(taxid, '')
                if scientific_name == variant:
                    exact.append(taxid)
                elif scientific_name.startswith(f'{variant} (in: '):
                    disambiguated.append(taxid)

            candidates = exact or disambiguated
            if candidates:
                return candidates[0]

        for variant in variants:
            for taxid in self.alias_taxids.get(variant, []):
                if taxid in self.scientific_name and self.placed_at_rank_of(taxid, ancestor_taxid):
                    return taxid

        return None

    def placed_at_rank_of(self, taxid, ancestor_taxid):
        """Check that taxid is below ancestor_taxid, without any taxon of a more
        resolved rank (above species) in between."""

        path = self.path_to_root(taxid)
        if ancestor_taxid not in path:
            return False
        ancestor_rank = self.rank[ancestor_taxid]
        return not any(ancestor_rank < self.rank[t] < SPECIES_IDX
                       for t in path[1:path.index(ancestor_taxid)])

    def _record_authority(self, taxid, authority, names):
        """Record (taxid, name) as validly published if the authority of a name
        in `names` is not quoted."""

        if authority.startswith('"'):
            return

        words = authority.split(' ')
        for num_words in (4, 3, 2, 1):
            name = ' '.join(words[:num_words])
            if name in names:
                self.validly_published.add((taxid, name))
                return

    def path_to_root(self, taxid):
        """Taxid (updated if merged) and its ancestors, up to the root (excluded)."""

        taxid = self.merged.get(taxid, taxid)
        path = []
        while 1 < taxid < len(self.parent):
            path.append(taxid)
            taxid = self.parent[taxid]
        return path

    def name_candidates(self, name, rank, higher_names, same_rank):
        """Best taxids for a name, among taxa of the same rank (same_rank=True)
        or of another rank. Homonyms are resolved by the number of higher taxa
        of the lineage found among the ancestors, then by preferring scientific
        names. Returns the list of best candidates: none, one, or several when
        the name is ambiguous (homonyms with the same lineage)."""

        scores = {}
        for taxid, is_scientific in self.taxids_of_name.get(name, []):
            if taxid >= len(self.rank) or (self.rank[taxid] == rank) != same_rank:
                continue
            ancestor_names = set()
            for ancestor in self.path_to_root(taxid)[1:]:
                ancestor_names |= self.names_of_taxid.get(ancestor, set())
            score = (len(higher_names & ancestor_names), is_scientific)
            scores[taxid] = max(score, scores.get(taxid, score))

        if not scores:
            return []

        best_score = max(scores.values())
        return [taxid for taxid, score in scores.items() if score == best_score]

    def genome_votes(self, name, rank, genome_taxid_counts):
        """NCBI taxa supported by the NCBI taxids of genomes classified in a taxon:
        on the path of each genome to the root, the node with this name or, if
        NCBI renamed it, the node at the same rank. Returns a Counter."""

        votes = Counter()
        for genome_taxid, count in genome_taxid_counts.items():
            path = self.path_to_root(genome_taxid)
            named = [t for t in path if name in self.names_of_taxid.get(t, ())]
            if named:
                votes[named[0]] += count
                continue
            same_rank = [t for t in path if self.rank[t] == rank]
            if same_rank:
                votes[same_rank[0]] += count

        return votes

    def taxid_from_genomes(self, name, rank, genome_taxid_counts, preferred_genome_taxid=None):
        """Taxid of an ambiguous name (homonyms) from the genomes of a GTDB species
        cluster that carry this name: majority of the genomes, then the validly
        published name, then the taxon of the preferred genome (GTDB
        representative). Returns None if the tie cannot be broken."""

        votes = self.genome_votes(name, rank, genome_taxid_counts)
        if not votes:
            return None

        top_count = max(votes.values())
        best = [taxid for taxid, count in votes.items() if count == top_count]
        if len(best) > 1:
            valid = [taxid for taxid in best if (taxid, name) in self.validly_published]
            if valid:
                best = valid
        if len(best) > 1 and preferred_genome_taxid is not None:
            preferred = self.genome_votes(name, rank, {preferred_genome_taxid: 1})
            best = [taxid for taxid in best if taxid in preferred] or best

        return best[0] if len(best) == 1 else None

    def assign_taxids(self, ncbi_lineages, ncbi_taxa, genome_taxid):
        """Assign an NCBI taxid to each NCBI taxon of the GTDB metadata.

        In order: (1) name of a taxon of the same rank, (2) NCBI taxids of the
        genomes classified in this taxon, if a majority of them point to the
        same NCBI taxon (handles taxa renamed by NCBI since the GTDB release),
        (3) name of a taxon of another rank.

        Names shared by several NCBI taxa with the same lineage (homonyms, e.g.
        'X y (ex Smith et al. 2020)' and 'X y (ex Jones et al. 2023)', both
        reported as 'X y' by GTDB), and names whose genomes point to several
        NCBI taxa without a majority (e.g. names truncated by GTDB), cannot be
        resolved globally: they are returned separately and resolved for each
        GTDB species cluster.

        Returns (dict NCBI taxon -> taxid, dict ambiguous NCBI taxon -> rank).
        """

        taxid_of = {}
        ambiguous = {}
        methods = Counter()
        pending = {}
        ncbi_lineages = {taxon: lineage for taxon, lineage in ncbi_lineages.items()
                         if len(taxon) > 3}
        for taxon, lineage in ncbi_lineages.items():
            rank = lineage.index(taxon)
            higher_names = {t[3:] for t in lineage[:rank] if len(t) > 3}
            candidates = self.name_candidates(taxon[3:], rank, higher_names, same_rank=True)
            if len(candidates) == 1:
                taxid_of[taxon] = candidates[0]
                methods['name'] += 1
            elif candidates:
                ambiguous[taxon] = rank
            else:
                pending[taxon] = (rank, higher_names)

        # genome taxids of the taxa not found by name (or ambiguous)
        genome_taxid_counts = defaultdict(Counter)
        for gid, taxa in ncbi_taxa.items():
            if gid in genome_taxid:
                for taxon in taxa:
                    if taxon in pending or taxon in ambiguous:
                        genome_taxid_counts[taxon][genome_taxid[gid]] += 1

        unresolved = []
        for taxon, (rank, higher_names) in pending.items():
            counts = genome_taxid_counts[taxon]
            votes = self.genome_votes(taxon[3:], rank, counts)
            if votes:
                taxid, count = votes.most_common(1)[0]
                if count > 0.5 * sum(counts.values()):
                    taxid_of[taxon] = taxid
                    methods['genome taxids'] += 1
                    continue
                if len(votes) > 1:
                    ambiguous[taxon] = rank
                    continue

            candidates = self.name_candidates(taxon[3:], rank, higher_names, same_rank=False)
            if len(candidates) == 1:
                taxid_of[taxon] = candidates[0]
                methods['name at another rank'] += 1
            else:
                unresolved.append(taxon)

        self.logger.info(f' - assigned NCBI taxids to {len(taxid_of):,} of '
                         f'{len(ncbi_lineages):,} NCBI taxa:')
        for method, count in methods.most_common():
            self.logger.info(f'   by {method}: {count:,}')
        if ambiguous:
            self.logger.info(
                f' - {len(ambiguous):,} NCBI names shared by several NCBI taxa (homonyms), '
                'resolved for each GTDB species cluster: '
                + ', '.join(sorted(ambiguous)[:10]) + (', ...' if len(ambiguous) > 10 else ''))
        if unresolved:
            self.logger.warning(
                f' - no NCBI taxid found for {len(unresolved):,} NCBI taxa: '
                + ', '.join(sorted(unresolved)[:10])
                + (', ...' if len(unresolved) > 10 else ''))

        # scientific names of all taxids that can be reported, including the
        # NCBI taxa that ambiguous names can be resolved to
        reported_taxids = set(taxid_of.values())
        for taxon, rank in ambiguous.items():
            reported_taxids.update(self.genome_votes(taxon[3:], rank, genome_taxid_counts[taxon]))
        self.load_scientific_names(reported_taxids)

        return taxid_of, ambiguous


class GtdbNcbiTranslate(object):
    """Translate GTDB to NCBI classification.

    Two methods are available:

    majority: original GTDB-Tk approach. Each GTDB species cluster gets the
        majority vote NCBI classification of its genomes, and novel genomes
        get the majority vote of the species clusters found in the GTDB-Tk tree
        around their placement or, if the tree is not available, of the species
        clusters of their most resolved GTDB taxon.

    type_priority (default): NCBI names are anchored on type material. Only
    uses the GTDB-Tk summary files and the GTDB taxonomy (no tree).
        1. If the GTDB representative of the species cluster is the type strain
           of a validly named (non Candidatus) NCBI species, its NCBI
           classification is used.
        2. Otherwise, if the cluster contains NCBI RefSeq reference genomes,
           their (majority) NCBI classification is used.
        3. Otherwise, the GTDB taxonomy is walked up from the genus until a GTDB
           taxon contains type material (type strains of validly named NCBI
           species that are GTDB species representatives, i.e. one per species).
           At that rank:
           - the majority vote classification of the cluster is kept if its NCBI
             taxon is supported by this type material (or is undefined at this
             rank but compatible with the anchor below);
           - otherwise the classification is truncated to the anchor: the
             majority NCBI taxon of the type strains, else the NCBI taxon of the
             type species of genera if they all agree, else the NCBI taxon named
             like the GTDB taxon;
           - if there is no anchor, the next rank up is tried.
        Genomes that GTDB-Tk could not assign to a species are handled as in 3,
        starting from their most resolved GTDB rank, with a majority vote over
        the species clusters of that GTDB taxon.
    """

    def __init__(self, output_format='taxonomy'):
        """Initialization.

        output_format: 'taxonomy' (NCBI classification and taxid) or
            'submittable' (NCBI submittable names and taxids, plain and uncultured).
        """

        self.logger = logging.getLogger('timestamp')
        self.rank_prefix = ['d__', 'p__', 'c__', 'o__', 'f__', 'g__', 's__']
        self.output_format = output_format
        self._submittable_cache = {}

        # NCBI taxids, populated by run():
        #   taxid_of: NCBI taxon (with rank prefix) -> NCBI taxid
        #   ambiguous_taxa: NCBI taxon shared by several NCBI taxa -> rank index
        self.taxid_of = {}
        self.ambiguous_taxa = {}
        self.ncbi_taxonomy = None
        self.ncbi_taxa = {}
        self.genome_taxid = {}
        self.gtdb_sp_clusters = {}
        self._cluster_taxid_cache = {}

        # populated by run()
        self.ncbi_lineages = {}
        self.type_material = {}
        self._type_material_cache = {}
        self._cluster_vote_cache = {}

    def parse_gtdbtk_classifications(self, gtdbtk_summary_file):
        """Parse GTDB-Tk classifications."""

        gtdbtk = {}
        with open(gtdbtk_summary_file) as f:
            header = f.readline().strip().split('\t')
            if 'classification' not in header:
                raise GTDBTkExit(f'No classification column in {gtdbtk_summary_file}: '
                                 'is it a GTDB-Tk summary file?')
            gtdb_classification_idx = header.index('classification')

            for line_num, line in enumerate(f, 2):
                if not line.strip():
                    continue
                tokens = line.strip().split('\t')
                if len(tokens) <= gtdb_classification_idx:
                    raise GTDBTkExit(f'No classification on line {line_num} of '
                                     f'{gtdbtk_summary_file}.')

                gid = tokens[0]
                gtdb_taxonomy = tokens[gtdb_classification_idx]
                gtdb_taxa = [t.strip()
                             for t in gtdb_taxonomy.split(';')]

                gtdbtk[gid] = gtdb_taxa

        return gtdbtk

    def get_gtdbtk_classifications(self,
                                   ar53_metadata_file,
                                   bac120_metadata_file,
                                   gtdbtk_output_dir,
                                   gtdbtk_prefix):
        """Get GTDB-Tk classifications of the domains with a metadata file.

        Stops if no GTDB-Tk summary file is found for these domains. Genomes of
        a domain without metadata file are not translated (warning)."""

        def summary_path(path_template):
            # standard GTDB-Tk layout (classify/<prefix>.*.summary.tsv), or
            # summary files copied directly into gtdbtk_output_dir
            path = os.path.join(gtdbtk_output_dir,
                                path_template.format(prefix=gtdbtk_prefix))
            flat_path = os.path.join(gtdbtk_output_dir, os.path.basename(path))
            if not os.path.exists(path) and os.path.exists(flat_path):
                return flat_path
            return path

        assignments = {}
        missing = []
        for domain, path_template, metadata_file, option in (
                ('archaeal', PATH_AR53_SUMMARY_OUT, ar53_metadata_file, '--ar53_metadata_file'),
                ('bacterial', PATH_BAC120_SUMMARY_OUT, bac120_metadata_file, '--bac120_metadata_file')):
            summary = summary_path(path_template)
            assignments[domain] = {}
            if not os.path.exists(summary):
                if metadata_file:
                    missing.append((domain, summary))
                continue

            gtdbtk = self.parse_gtdbtk_classifications(summary)
            if metadata_file:
                assignments[domain] = gtdbtk
            elif gtdbtk:
                self.logger.warning(f'{len(gtdbtk):,} {domain} genomes of {summary} '
                                    f'are not translated: {option} not provided.')

        if len(missing) == sum(1 for f in (ar53_metadata_file, bac120_metadata_file) if f):
            raise GTDBTkExit(
                'No GTDB-Tk summary file found: '
                + ', '.join(summary for _, summary in missing)
                + '. Check --gtdbtk_output_dir and --gtdbtk_prefix.')
        for domain, summary in missing:
            self.logger.warning(f'GTDB-Tk summary file not found: {summary}. '
                                f'Assuming there are no {domain} genomes.')

        return assignments['archaeal'], assignments['bacterial']

    def get_gtdbtk_classification_trees(self,
                                        ar53_metadata_file,
                                        bac120_metadata_file,
                                        gtdbtk_output_dir,
                                        gtdbtk_prefix):
        """Get GTDB-Tk classification trees: with gPlace, bacteria are always placed
        in the full bacterial tree (no backbone / class-level trees)."""

        ar_sp_tree = None
        if ar53_metadata_file:
            ar_sp_tree = os.path.join(gtdbtk_output_dir,
                                      PATH_AR53_TREE_FILE.format(prefix=gtdbtk_prefix))

        bac_sp_tree = None
        if bac120_metadata_file:
            bac_sp_tree = os.path.join(gtdbtk_output_dir,
                                       PATH_BAC120_TREE_FILE.format(prefix=gtdbtk_prefix))

        return ar_sp_tree, bac_sp_tree

    def get_ncbi_descendants(self,
                             cur_node,
                             ncbi_sp_classification):
        """Move up tree until lineage contains at least one NCBI-defined species cluster."""

        # traverse up tree until lineage contains >=1 species with an
        # NCBI classification
        while cur_node:
            ncbi_rep_ids = set()
            for leaf in cur_node.leaf_iter():
                gid = leaf.taxon.label
                if gid in ncbi_sp_classification:
                    ncbi_rep_ids.add(gid)

            if ncbi_rep_ids:
                break

            cur_node = cur_node.parent_node

        return ncbi_rep_ids

    def parse_gtdb_metadata(self, ar53_metadata_file, bac120_metadata_file):
        """Parse GTDB metadata files to get NCBI taxonomy information and GTDB species clusters.

        Also returns, for the type_priority method:
            gtdb_rep_taxa: GTDB taxonomy of each GTDB species representative
            type_strains: gid -> (GTDB taxonomy, is type species of genus) for
                genomes that are the type strain of an NCBI species
            refseq_refs: set of NCBI RefSeq reference genomes
        and, to assign NCBI taxids:
            genome_taxid: NCBI taxid of each genome with an NCBI taxonomy
        """

        ncbi_taxa = {}
        ncbi_lineages = {}
        gtdb_sp_clusters = defaultdict(set)
        gtdb_sp_to_rid = {}
        gtdb_rep_taxa = {}
        type_strains = {}
        refseq_refs = set()
        genome_taxid = {}
        for domain, metadata_file in [('archaeal', ar53_metadata_file),
                                      ('bacterial', bac120_metadata_file)]:
            # Only process those domains which have been provided as an input.
            if metadata_file is None:
                continue

            open_file = open
            if metadata_file.endswith('.gz'):
                open_file = gzip.open

            self.logger.info(f'Processing {domain} metadata file.')
            if not os.path.exists(metadata_file):
                raise GTDBTkExit(f'File does not exist: {metadata_file}')

            with open_file(metadata_file, 'rt', encoding='utf-8') as f:
                header = f.readline().strip().split('\t')
                missing = [column for column in METADATA_COLUMNS if column not in header]
                if missing:
                    raise GTDBTkExit(f'Missing columns in {metadata_file}: {", ".join(missing)}. '
                                     'Is it a GTDB metadata file?')

                (gtdb_taxonomy_index,
                 ncbi_taxonomy_index,
                 gtdb_genome_rep_index,
                 type_designation_index,
                 type_species_index,
                 refseq_category_index,
                 ncbi_taxid_index) = (header.index(column) for column in METADATA_COLUMNS)

                for line in f:
                    # do not strip tabs: trailing empty fields must be kept
                    tokens = line.rstrip('\r\n').split('\t')
                    if len(tokens) <= 1:
                        # skip blank lines or ends of gzip files
                        continue

                    gid = tokens[0]
                    ncbi_taxonomy = tokens[ncbi_taxonomy_index]

                    if ncbi_taxonomy and ncbi_taxonomy != 'none':
                        ncbi_taxa[gid] = [t.strip()
                                          for t in ncbi_taxonomy.split(';')]

                        for idx, taxon in enumerate(ncbi_taxa[gid]):
                            ncbi_lineages[taxon] = ncbi_taxa[gid][0:idx + 1]
                            if idx < 6:
                                ncbi_lineages[taxon] += self.rank_prefix[idx + 1:]

                        ncbi_taxid = tokens[ncbi_taxid_index]
                        if ncbi_taxid.isdigit():
                            genome_taxid[gid] = int(ncbi_taxid)

                    rep_id = tokens[gtdb_genome_rep_index]
                    is_type_strain = (tokens[type_designation_index] == TYPE_STRAIN_OF_SPECIES
                                      and gid in ncbi_taxa)
                    gtdb_taxa = None
                    if gid == rep_id or is_type_strain:
                        gtdb_taxonomy = tokens[gtdb_taxonomy_index]
                        gtdb_taxa = [t.strip()
                                     for t in gtdb_taxonomy.split(';')]

                    if gid == rep_id:
                        # genome is a GTDB representative
                        gtdb_sp_to_rid[gtdb_taxa[SPECIES_IDX]] = rep_id
                        gtdb_rep_taxa[rep_id] = gtdb_taxa

                    if is_type_strain:
                        type_strains[gid] = (gtdb_taxa,
                                             tokens[type_species_index] == 't')

                    if tokens[refseq_category_index] == REFSEQ_REFERENCE:
                        refseq_refs.add(gid)

                    gtdb_sp_clusters[rep_id].add(gid)

        return (ncbi_taxa, ncbi_lineages, gtdb_sp_clusters, gtdb_sp_to_rid,
                gtdb_rep_taxa, type_strains, refseq_refs, genome_taxid)

    def check_gtdb_taxa(self, gtdbtk_assignments_list, gtdb_rep_taxa):
        """Check that the GTDB taxa assigned by GTDB-Tk, at all ranks, are in the
        metadata files. Genomes assigned to absent taxa are classified from
        their most resolved GTDB taxon present in the metadata files (warning);
        above MAX_UNKNOWN_TAXA_FRACTION of the classified genomes, stops:
        GTDB-Tk and the metadata files probably come from different GTDB
        releases."""

        known_taxa = {taxon for gtdb_taxa in gtdb_rep_taxa.values() for taxon in gtdb_taxa}
        num_classified = 0
        unknown = Counter()   # least resolved absent taxon of each genome
        for gtdbtk_assignments in gtdbtk_assignments_list:
            for gtdb_taxa in gtdbtk_assignments.values():
                if len(gtdb_taxa) != len(self.rank_prefix):
                    continue
                num_classified += 1
                absent = [taxon for taxon in gtdb_taxa if len(taxon) > 3 and taxon not in known_taxa]
                if absent:
                    unknown[absent[0]] += 1

        num_unknown = sum(unknown.values())
        if not num_unknown:
            return

        msg = (f'{num_unknown:,} of the {num_classified:,} classified genomes '
               f'({num_unknown / num_classified:.1%}) are assigned to GTDB taxa absent from '
               'the GTDB metadata files, e.g. '
               + ', '.join(taxon for taxon, _ in unknown.most_common(5)))
        if num_unknown > MAX_UNKNOWN_TAXA_FRACTION * num_classified:
            raise GTDBTkExit(
                f'{msg}. GTDB-Tk and the metadata files probably come from different GTDB '
                'releases: use the metadata files of the GTDB release used by GTDB-Tk.')
        self.logger.warning(f'{msg}. They are classified from their most resolved GTDB '
                            'taxon present in the metadata files.')

    @staticmethod
    def known_start_rank(gtdb_taxa, gtdb_taxon_to_rids):
        """Most resolved rank above species whose GTDB taxon is in the metadata
        files (-1 if none), from which genomes that are not assigned to a GTDB
        species are classified."""

        for rank in range(SPECIES_IDX - 1, -1, -1):
            if gtdb_taxa[rank] in gtdb_taxon_to_rids:
                return rank
        return -1

    def resolve_majority_vote(self, taxon_counter, num_votes):
        """Resolve majority vote taxon.

        A named taxon is considered to have a majority vote if it has >= 50%
        of the votes and no other named taxon also has 50% of the votes. Otherwise,
        there is no majority vote taxon.

        Examples:
            Case 1: >50%
                g__Bacillus = 51%, g__Metabacillus = 49% => g__Bacillus
                g__ = 51%, g__Metabacillus = 49% => no majority vote

            Case 2: no taxon at >= 50%
                g__Bacillus = 49%, g__Metabacillus = 48% => no majority vote

            Case 3: single taxon at 50%
                g__Bacillus = 50%, g__Metabacillus = 49%, ... => g__Bacillus
                g__ = 50%, g__Metabacillus = 49%, ... => no majority vote

            Case 4: two taxa at 50%
                g__Bacillus = 50%, g__Metabacillus = 50% => no majority vote
                g__Bacillus = 50%, g__ = 50% => majority vote is g__Bacillus
        """

        if num_votes == 0:
            return None

        req_counts = 0.5 * num_votes

        # case 1: top taxon has >50% of the vote
        mv_taxon, mv_count = taxon_counter.most_common(1)[0]
        if mv_count > req_counts:
            if len(mv_taxon) > 3:
                return mv_taxon
            else:
                return None

        # case 2: no taxon at >= 50%
        if mv_count < req_counts:
            return None

        # case 3: single taxon at 50%
        ((mv1_taxon, mv1_count),
         (mv2_taxon, mv2_count)) = taxon_counter.most_common(2)

        if mv1_count >= req_counts and mv2_count < req_counts:
            if len(mv_taxon) > 3:
                return mv1_taxon
            else:
                return None

        # case 4: handle case where two taxa have exactly 50%
        if mv1_count >= req_counts and mv2_count >= req_counts:
            if len(mv1_taxon) > 3 and len(mv2_taxon) <= 3:
                return mv1_taxon
            elif len(mv1_taxon) <= 3 and len(mv2_taxon) > 3:
                return mv2_taxon
            elif len(mv1_taxon) > 3 and len(mv2_taxon) > 3:
                return None

        self.logger.error('Unexpected case while resolving majority vote.')
        assert False

    def ncbi_sp_majority_vote(self, gtdb_sp_clusters, ncbi_taxa, ncbi_lineages):
        """Get NCBI majority vote classification for each GTDB species cluster."""

        ncbi_sp_classification = defaultdict(list)
        for rep_id, cluster_ids in gtdb_sp_clusters.items():
            for rank in range(6, -1, -1):
                ncbi_taxon_list = []
                for cid in cluster_ids:
                    if cid in ncbi_taxa:
                        ncbi_taxon_list.append(ncbi_taxa[cid][rank])

                mv_taxon = self.resolve_majority_vote(
                    Counter(ncbi_taxon_list),
                    len(ncbi_taxon_list))

                if mv_taxon:
                    ncbi_sp_classification[rep_id] = ncbi_lineages[mv_taxon]
                    break

            if rep_id in ncbi_sp_classification and ncbi_sp_classification[rep_id][0] == 'd__':
                raise GTDBTkExit(
                    f'Majority vote domain is undefined for {rep_id}')

        return ncbi_sp_classification

    # ------------------------------------------------------------------ #
    # Type material priority method                                      #
    # ------------------------------------------------------------------ #

    @staticmethod
    def normalize_taxon(taxon):
        """Name of a taxon without rank prefix, 'Candidatus', parenthetical
        authorities (e.g. '(ex Smith et al. 2016)') or GTDB suffix (e.g. '_A')."""

        name = taxon[3:].replace('Candidatus ', '')
        name = re.sub(r'\s*\(.*?\)', '', name)
        name = re.sub(r'_[A-Z]+$', '', name.strip())
        return name

    @staticmethod
    def deepest_rank(lineage):
        """Index of the most resolved rank of a lineage (-1 if none)."""

        for rank in range(len(lineage) - 1, -1, -1):
            if len(lineage[rank]) > 3:
                return rank
        return -1

    def lineage_taxid(self, lineage, rep_ids=()):
        """NCBI taxid of the most resolved taxon of an NCBI lineage ('NA' if none).

        rep_ids: GTDB species clusters the lineage was inferred from. They are
        used to resolve NCBI names shared by several NCBI taxa (homonyms), from
        the NCBI taxids of the genomes of these clusters that carry the name.
        """

        rank = self.deepest_rank(lineage)
        if rank < 0:
            return MISSING_TAXID

        taxon = lineage[rank]
        if taxon in self.taxid_of:
            return str(self.taxid_of[taxon])
        if taxon not in self.ambiguous_taxa or not rep_ids:
            return MISSING_TAXID

        key = (taxon, tuple(sorted(rep_ids)))
        if key not in self._cluster_taxid_cache:
            counts = Counter()
            for rep_id in rep_ids:
                for gid in self.gtdb_sp_clusters.get(rep_id, ()):
                    taxa = self.ncbi_taxa.get(gid)
                    if taxa and taxa[rank] == taxon and gid in self.genome_taxid:
                        counts[self.genome_taxid[gid]] += 1

            rep_taxid = self.genome_taxid.get(rep_ids[0]) if len(rep_ids) == 1 else None
            self._cluster_taxid_cache[key] = self.ncbi_taxonomy.taxid_from_genomes(
                taxon[3:], rank, counts, rep_taxid)

        taxid = self._cluster_taxid_cache[key]
        return str(taxid) if taxid else MISSING_TAXID

    def submittable_name(self, lineage, rep_ids=(), uncultured=False, anchor=None):
        """NCBI organism name and taxid under which a genome with this NCBI
        classification can be submitted to NCBI.

        Plain names (uncultured=False): for a species, the NCBI scientific name
        of the species. Otherwise, the NCBI placeholder name of the most resolved
        rank for which it exists below the NCBI taxon of that rank: '<genus> sp.',
        '<taxon> bacterium' or '<taxon> archaeon', then 'bacterium' or 'archaeon'.

        Uncultured names (uncultured=True): same with 'uncultured <genus> sp.',
        'uncultured <taxon> bacterium', etc. Not reported for genomes classified
        to a species, whose submittable name is the species name (NCBI has
        almost no 'uncultured <species>' names).

        anchor: type material anchor (see classify_from_type_material), whose
        taxa are used at the ranks where the lineage is undefined, so that the
        name is not less resolved than the anchor (e.g. 'Thermodesulfobacteriota
        bacterium' rather than 'bacterium' for d__Bacteria;p__;c__Deltaproteobacteria).

        Names are NCBI scientific names, which may include a disambiguation
        (e.g. 'Bacillus sp. (in: firmicutes)'). Returns ('NA', 'NA') if none.
        """

        if not lineage or lineage[0] not in DOMAINS:
            return MISSING_TAXID, MISSING_TAXID

        deepest_rank = self.deepest_rank(lineage)
        if uncultured and deepest_rank == SPECIES_IDX:
            return MISSING_TAXID, MISSING_TAXID

        key = (tuple(lineage), tuple(rep_ids), uncultured, tuple(anchor or ()))
        if key in self._submittable_cache:
            return self._submittable_cache[key]

        result = (MISSING_TAXID, MISSING_TAXID)
        is_archaea = lineage[0] == 'd__Archaea'
        for rank in range(deepest_rank, -1, -1):
            source = lineage
            if len(lineage[rank]) <= 3 and anchor and len(anchor[rank]) > 3:
                source = anchor
            taxon = source[rank]
            if len(taxon) <= 3:
                continue
            taxid = self.lineage_taxid(source[:rank + 1], rep_ids)
            if taxid == MISSING_TAXID:
                continue

            if rank == SPECIES_IDX:
                name = self.ncbi_taxonomy.scientific_name.get(int(taxid), taxon[3:])
                result = (name, taxid)
                break

            plain_name, uncultured_name = placeholder_names(taxon, rank, is_archaea)
            name = uncultured_name if uncultured else plain_name
            placeholder = self.ncbi_taxonomy.placeholder_taxid(name, int(taxid))
            if placeholder:
                result = (self.ncbi_taxonomy.scientific_name[placeholder], str(placeholder))
                break

        self._submittable_cache[key] = result
        return result

    def lineages_conflict(self, lineage1, lineage2):
        """Check if two lineages contain different taxa at a rank defined in both.

        A lineage that is simply less resolved than the other is not a conflict.
        """

        for taxon1, taxon2 in zip(lineage1, lineage2):
            if (len(taxon1) > 3 and len(taxon2) > 3
                    and self.normalize_taxon(taxon1) != self.normalize_taxon(taxon2)):
                return True
        return False

    def index_type_material(self, type_strains, ncbi_taxa, gtdb_rep_taxa):
        """Map each GTDB taxon (phylum to genus) to the type material it contains.

        Values are lists of (NCBI taxonomy, is type species of genus). Only GTDB
        species representatives are used, so that each species has one vote
        whatever the number of assemblies of its type strain. Type strains of
        Candidatus species are ignored: Candidatus names have no type strain
        under the ICNP, and the NCBI classification of these MAGs above the
        genus is often unreliable.
        """

        type_material = defaultdict(list)
        for gid, (gtdb_taxa, is_type_species) in type_strains.items():
            if gid not in gtdb_rep_taxa:
                continue

            ncbi = ncbi_taxa[gid]
            if ncbi[SPECIES_IDX].startswith('s__Candidatus '):
                continue

            for rank in range(1, SPECIES_IDX):
                if len(gtdb_taxa[rank]) > 3:
                    type_material[gtdb_taxa[rank]].append((ncbi, is_type_species))

        return type_material

    def summarize_type_material(self, gtdb_taxon, rank):
        """NCBI taxa supported by the type material of a GTDB taxon at a rank.

        Returns (admissible, anchor):
            admissible: normalized names of all NCBI taxa (at this rank) of the
                type strains in the GTDB taxon
            anchor: (NCBI lineage, kind) of the single NCBI taxon the GTDB taxon
                corresponds to, or None if it cannot be decided. It is, in order:
                the majority NCBI taxon of the type strains ('type_strain_majority'),
                the NCBI taxon of the type species of genera if they all agree
                ('type_species'), or the NCBI taxon with the same name as the
                GTDB taxon ('name_match').
        """

        if gtdb_taxon in self._type_material_cache:
            return self._type_material_cache[gtdb_taxon]

        materials = [(ncbi, is_type_species)
                     for ncbi, is_type_species in self.type_material.get(gtdb_taxon, [])
                     if len(ncbi[rank]) > 3]

        admissible = frozenset()
        anchor = None
        if materials:
            counts = Counter(ncbi[rank] for ncbi, _ in materials)
            admissible = frozenset(self.normalize_taxon(t) for t in counts)

            anchor_taxon = self.resolve_majority_vote(counts, len(materials))
            kind = 'type_strain_majority'
            if not anchor_taxon:
                type_species_taxa = {ncbi[rank] for ncbi, is_type_species in materials
                                     if is_type_species}
                if len(type_species_taxa) == 1:
                    anchor_taxon = type_species_taxa.pop()
                    kind = 'type_species'
            if not anchor_taxon:
                gtdb_name = self.normalize_taxon(gtdb_taxon)
                matched = [t for t in counts if self.normalize_taxon(t) == gtdb_name]
                if len(matched) == 1:
                    anchor_taxon = matched[0]
                    kind = 'name_match'

            if anchor_taxon:
                # lineage of the anchor taken from the type strains themselves
                lineage_counts = Counter(tuple(ncbi[:rank + 1]) for ncbi, _ in materials
                                         if ncbi[rank] == anchor_taxon)
                lineage = (list(lineage_counts.most_common(1)[0][0])
                           + self.rank_prefix[rank + 1:])
                anchor = (lineage, kind)

        self._type_material_cache[gtdb_taxon] = (admissible, anchor)
        return admissible, anchor

    def classify_from_type_material(self, gtdb_taxa, start_rank, vote):
        """Walk up the GTDB taxonomy from start_rank until a GTDB taxon contains
        type material, and combine it with the majority vote classification.

        At the first such rank, the majority vote is kept if its NCBI taxon at
        this rank is supported by the type material of the GTDB taxon, or if it
        is undefined at this rank (gap in the NCBI lineage) but compatible with
        the type material anchor. Otherwise the anchor lineage is used. If the
        type material does not resolve to a single NCBI taxon, the next rank up
        is tried.

        Returns (NCBI lineage, provenance, anchor): anchor is the anchor lineage
        if the vote is kept despite its gap at the anchor rank, else None.
        """

        vote_rank = self.deepest_rank(vote) if vote else -1
        for rank in range(start_rank, 0, -1):
            gtdb_taxon = gtdb_taxa[rank]
            if len(gtdb_taxon) <= 3:
                continue

            admissible, anchor = self.summarize_type_material(gtdb_taxon, rank)
            if not admissible:
                continue

            rank_name = RANK_NAMES[rank]
            if vote and len(vote[rank]) > 3 and self.normalize_taxon(vote[rank]) in admissible:
                return vote, f'type_material@{rank_name}+majority_vote@{RANK_NAMES[vote_rank]}', None

            if anchor:
                lineage, kind = anchor
                if (vote and len(vote[rank]) <= 3 and vote_rank > rank
                        and not self.lineages_conflict(vote, lineage)):
                    return vote, f'{kind}@{rank_name}+majority_vote@{RANK_NAMES[vote_rank]}', lineage
                return lineage, f'{kind}@{rank_name}', None

        # no usable type material
        if vote:
            return vote, f'majority_vote@{RANK_NAMES[vote_rank]}', None
        return list(self.rank_prefix), 'unresolved', None

    def ncbi_sp_type_priority(self,
                              gtdb_sp_clusters,
                              gtdb_rep_taxa,
                              ncbi_taxa,
                              type_strains,
                              refseq_refs,
                              ncbi_sp_vote):
        """Get NCBI classification of each GTDB species cluster, giving priority
        to type material and RefSeq reference genomes over the majority vote.
        Returns rep_id -> (NCBI lineage, provenance, anchor)."""

        cluster_classification = {}
        for rep_id, cluster_ids in gtdb_sp_clusters.items():
            vote = ncbi_sp_vote.get(rep_id)

            # 1. GTDB representative is the type strain of a validly named NCBI
            # species (Candidatus names have no type strain)
            if (rep_id in type_strains
                    and len(ncbi_taxa[rep_id][SPECIES_IDX]) > 3
                    and not ncbi_taxa[rep_id][SPECIES_IDX].startswith('s__Candidatus ')):
                cluster_classification[rep_id] = (ncbi_taxa[rep_id],
                                                  'type_strain@species', None)
                continue

            # 2. NCBI RefSeq reference genome(s) in the cluster
            ref_species = [ncbi_taxa[gid][SPECIES_IDX] for gid in cluster_ids
                           if gid in refseq_refs and gid in ncbi_taxa]
            ref_mv = self.resolve_majority_vote(Counter(ref_species),
                                                len(ref_species))
            if ref_mv:
                cluster_classification[rep_id] = (self.ncbi_lineages[ref_mv],
                                                  'refseq_reference@species', None)
                continue

            # 3. type material of higher GTDB ranks, combined with the vote
            gtdb_taxa = gtdb_rep_taxa.get(rep_id)
            if gtdb_taxa:
                cluster_classification[rep_id] = self.classify_from_type_material(
                    gtdb_taxa, GENUS_IDX, vote)
            elif vote:
                cluster_classification[rep_id] = (
                    vote, f'majority_vote@{RANK_NAMES[self.deepest_rank(vote)]}', None)
            else:
                cluster_classification[rep_id] = (list(self.rank_prefix), 'unresolved', None)

        return cluster_classification

    def cluster_majority_vote(self, gtdb_taxon, max_rank, gtdb_taxon_to_rids, ncbi_sp_vote):
        """Majority vote over the NCBI classification of the GTDB species
        clusters within a GTDB taxon, limited to ranks <= max_rank."""

        key = (gtdb_taxon, max_rank)
        if key in self._cluster_vote_cache:
            return self._cluster_vote_cache[key]

        lineages = [ncbi_sp_vote[rid] for rid in gtdb_taxon_to_rids.get(gtdb_taxon, [])
                    if rid in ncbi_sp_vote]
        vote = None
        if lineages:
            for rank in range(max_rank, -1, -1):
                mv_taxon = self.resolve_majority_vote(
                    Counter(lineage[rank] for lineage in lineages),
                    len(lineages))
                if mv_taxon:
                    vote = self.ncbi_lineages[mv_taxon]
                    break

        self._cluster_vote_cache[key] = vote
        return vote

    def classify_genome_type_priority(self,
                                      gtdb_taxa,
                                      gtdb_sp_to_rid,
                                      cluster_classification,
                                      ncbi_sp_vote,
                                      gtdb_taxon_to_rids):
        """NCBI classification of a GTDB-Tk classified genome.

        Returns (NCBI lineage, provenance, GTDB species clusters the lineage was
        inferred from, anchor).
        """

        if gtdb_taxa[0].startswith('Unclassified') or len(gtdb_taxa) != len(self.rank_prefix):
            return list(self.rank_prefix), 'unclassified', [], None

        # genome assigned to a GTDB species cluster
        species = gtdb_taxa[SPECIES_IDX]
        if len(species) > 3:
            rep_id = gtdb_sp_to_rid.get(species)
            if rep_id:
                ncbi_cls, provenance, anchor = cluster_classification[rep_id]
                return ncbi_cls, provenance, [rep_id], anchor

        # novel species (or taxa absent from the metadata files, see
        # check_gtdb_taxa): start from the most resolved GTDB rank, without
        # going beyond the resolution reported by GTDB-Tk
        start_rank = self.known_start_rank(gtdb_taxa, gtdb_taxon_to_rids)
        if start_rank < 0:
            return list(self.rank_prefix), 'unresolved', [], None

        vote = self.cluster_majority_vote(gtdb_taxa[start_rank], start_rank,
                                          gtdb_taxon_to_rids, ncbi_sp_vote)
        ncbi_cls, provenance, anchor = self.classify_from_type_material(
            gtdb_taxa, start_rank, vote)

        return ncbi_cls, provenance, [], anchor

    def index_gtdb_taxa(self, gtdb_rep_taxa):
        """Map each GTDB taxon (domain to genus) to its GTDB species clusters."""

        gtdb_taxon_to_rids = defaultdict(list)
        for rep_id, gtdb_taxa in gtdb_rep_taxa.items():
            for rank in range(0, SPECIES_IDX):
                gtdb_taxon_to_rids[gtdb_taxa[rank]].append(rep_id)
        return gtdb_taxon_to_rids

    def write_header(self, fout):
        """Write the header of the output file (see OUTPUT_HEADERS)."""

        fout.write('\t'.join(OUTPUT_HEADERS[self.output_format]) + '\n')

    def write_classification(self, fout, gid, gtdb_taxa, ncbi_cls, provenance, rep_ids,
                             anchor=None):
        """Write the NCBI classification of a genome (see OUTPUT_HEADERS)."""

        if self.output_format == 'submittable':
            fields = []
            for uncultured in (False, True):
                _name, taxid = self.submittable_name(ncbi_cls, rep_ids, uncultured, anchor)
                if taxid == MISSING_TAXID:
                    fields += [MISSING_TAXID, MISSING_TAXID]
                else:
                    fields += [';'.join(self.ncbi_taxonomy.lineage(int(taxid))), taxid]
        else:
            fields = [';'.join(ncbi_cls), self.lineage_taxid(ncbi_cls, rep_ids)]

        fout.write('\t'.join([gid, ';'.join(gtdb_taxa), *fields, provenance]) + '\n')

    def log_provenance(self, provenance_counts):
        """Log the number of genomes classified by each rule (provenance
        without its '+majority_vote@<rank>' part)."""

        self.logger.info(f' - classified {sum(provenance_counts.values()):,} genomes, by rule:')
        for provenance, count in provenance_counts.most_common():
            self.logger.info(f'   {provenance}: {count:,}')

    def majority_vote_provenance(self, lineage):
        """Provenance of a majority vote classification."""

        rank = self.deepest_rank(lineage)
        return f'majority_vote@{RANK_NAMES[rank]}' if rank >= 0 else 'unresolved'

    def ncbi_type_priority(self,
                           gtdbtk_assignments_list,
                           gtdb_sp_to_rid,
                           gtdb_rep_taxa,
                           cluster_classification,
                           ncbi_sp_vote,
                           output_file):
        """Get NCBI classification of each user genome with the type_priority method."""

        gtdb_taxon_to_rids = self.index_gtdb_taxa(gtdb_rep_taxa)

        provenance_counts = Counter()
        with open(output_file, 'w') as fout:
            self.write_header(fout)

            for gtdbtk_assignments in gtdbtk_assignments_list:
                for gid, gtdb_taxa in gtdbtk_assignments.items():
                    ncbi_cls, provenance, rep_ids, anchor = self.classify_genome_type_priority(
                        gtdb_taxa,
                        gtdb_sp_to_rid,
                        cluster_classification,
                        ncbi_sp_vote,
                        gtdb_taxon_to_rids)

                    self.write_classification(fout, gid, gtdb_taxa, ncbi_cls, provenance, rep_ids,
                                              anchor)
                    provenance_counts[provenance.split('+')[0]] += 1

        self.log_provenance(provenance_counts)

    def get_ncbi_majority_vote(self,
                               gtdb_taxa,
                               ncbi_rep_ids,
                               ncbi_sp_classification,
                               ncbi_lineages
                               ):
        """Get NCBI majority vote classification of genome."""

        # take a majority vote over species with a NCBI classification, and
        # limit taxonomic resolution to most-specific rank reported by GTDB-Tk
        ncbi_classification = []
        for rank in range(6, -1, -1):
            if len(gtdb_taxa[rank]) == 3:
                continue

            ncbi_taxon_list = []
            for rep_id in ncbi_rep_ids:
                ncbi_taxon_list.append(
                    ncbi_sp_classification[rep_id][rank])

            mv_taxon = self.resolve_majority_vote(
                Counter(ncbi_taxon_list),
                len(ncbi_taxon_list))

            if mv_taxon:
                ncbi_classification = ncbi_lineages[mv_taxon]
                break

        if not ncbi_classification:
            ncbi_classification = self.rank_prefix

        return ';'.join(ncbi_classification)

    def ncbi_majority_vote(self,
                           gtdbtk_ar_assignments,
                           ar_sp_tree,
                           gtdbtk_bac_assignments,
                           bac_sp_tree,
                           ncbi_lineages,
                           ncbi_sp_classification,
                           gtdb_sp_to_rid,
                           gtdb_rep_taxa,
                           output_file):
        """Get NCBI majority vote classification for each user genome.

        Genomes assigned to a GTDB species cluster get the majority vote of the
        cluster. Other genomes get the majority vote of the GTDB species clusters
        around their placement in the GTDB-Tk tree or, if the tree is not
        available, of the GTDB species clusters of their most resolved GTDB taxon.
        """

        gtdb_taxon_to_rids = self.index_gtdb_taxa(gtdb_rep_taxa)

        provenance_counts = Counter()
        with open(output_file, 'w') as fout:
            self.write_header(fout)

            data = [
                (gtdbtk_ar_assignments, ar_sp_tree),
                (gtdbtk_bac_assignments, bac_sp_tree)
            ]

            for gtdbtk_assignments, tree_file in data:
                if not gtdbtk_assignments:
                    continue

                # get NCBI majority vote classification for genomes
                # placed in the species-level tree
                processed_gids = set()
                if tree_file and os.path.exists(tree_file):
                    # the tree may be missing, e.g. if all genomes were
                    # classified using ANI screening or if GTDB-Tk used
                    # backbone / class-level trees
                    self.logger.info(f' - parsing {tree_file}')
                    tree = dendropy.Tree.get_from_path(tree_file,
                                                       schema='newick',
                                                       rooting='force-rooted',
                                                       preserve_underscores=True)

                    # map genomes IDs to leaf nodes
                    leaf_node_map = {}
                    for leaf in tree.leaf_node_iter():
                        gid = leaf.taxon.label
                        leaf_node_map[gid] = leaf

                    # get majority vote NCBI classification for each genome in tree
                    for gid, gtdb_taxa in gtdbtk_assignments.items():
                        # check if genome is in this tree
                        if gid not in leaf_node_map:
                            continue

                        processed_gids.add(gid)

                        ncbi_rep_ids = self.get_ncbi_descendants(leaf_node_map[gid],
                                                                 ncbi_sp_classification)

                        ncbi_mv = self.get_ncbi_majority_vote(
                            gtdb_taxa,
                            ncbi_rep_ids,
                            ncbi_sp_classification,
                            ncbi_lineages
                        ).split(';')

                        provenance = self.majority_vote_provenance(ncbi_mv)
                        self.write_classification(fout, gid, gtdb_taxa, ncbi_mv, provenance,
                                                  sorted(ncbi_rep_ids))
                        provenance_counts[provenance] += 1

                # get NCBI majority vote classification for genomes not in a
                # tree: assigned to a GTDB species cluster via ANI screening, or
                # novel species when the tree is not available
                for gid, gtdb_taxa in gtdbtk_assignments.items():
                    if gid in processed_gids:
                        continue
                    rep_ids = []
                    if gtdb_taxa[0].startswith('Unclassified') or len(gtdb_taxa) != len(self.rank_prefix):
                        ncbi_mv = list(self.rank_prefix)
                        provenance = 'unclassified'
                    else:
                        gtdb_sp_rid = gtdb_sp_to_rid.get(gtdb_taxa[SPECIES_IDX])
                        if gtdb_sp_rid:
                            ncbi_mv = ncbi_sp_classification.get(gtdb_sp_rid, self.rank_prefix)
                            rep_ids = [gtdb_sp_rid]
                        else:
                            # majority vote over the GTDB species clusters of the most
                            # resolved GTDB taxon, without going beyond its rank
                            start_rank = self.known_start_rank(gtdb_taxa, gtdb_taxon_to_rids)
                            ncbi_mv = None
                            if start_rank >= 0:
                                ncbi_mv = self.cluster_majority_vote(
                                    gtdb_taxa[start_rank], start_rank,
                                    gtdb_taxon_to_rids, ncbi_sp_classification)
                            ncbi_mv = ncbi_mv or list(self.rank_prefix)
                        provenance = self.majority_vote_provenance(ncbi_mv)

                    self.write_classification(fout, gid, gtdb_taxa, ncbi_mv, provenance, rep_ids)
                    provenance_counts[provenance] += 1

        self.log_provenance(provenance_counts)

    def run(self,
            gtdbtk_output_dir,
            ar53_metadata_file,
            bac120_metadata_file,
            gtdbtk_prefix,
            output_file,
            ncbi_taxdump_dir,
            method='type_priority'):
        """Translate GTDB to NCBI classification."""

        # create output file directory if required
        output_dir = os.path.dirname(output_file)
        if output_dir and not os.path.isdir(output_dir):
            os.makedirs(output_dir)

        # get GTDB-Tk classification summary files
        self.logger.info('Parsing GTDB-Tk classifications:')
        gtdbtk_ar_assignments, gtdbtk_bac_assignments = self.get_gtdbtk_classifications(
            ar53_metadata_file,
            bac120_metadata_file,
            gtdbtk_output_dir,
            gtdbtk_prefix)

        self.logger.info(
            f' - identified {len(gtdbtk_ar_assignments):,} archaeal classifications')
        self.logger.info(
            f' - identified {len(gtdbtk_bac_assignments):,} bacterial classifications')

        # get GTDB-Tk classification trees (only used by the majority method)
        ar_sp_tree, bac_sp_tree = None, None
        if method == 'majority':
            self.logger.info('Identifying GTDB-Tk classification trees:')
            ar_sp_tree, bac_sp_tree = self.get_gtdbtk_classification_trees(
                ar53_metadata_file,
                bac120_metadata_file,
                gtdbtk_output_dir,
                gtdbtk_prefix)

            if ar_sp_tree and os.path.exists(ar_sp_tree):
                self.logger.info(' - identified archaeal tree')
            if bac_sp_tree and os.path.exists(bac_sp_tree):
                self.logger.info(' - identified bacterial tree')

        # get NCBI taxonomy information and GTDB species clusters
        self.logger.info('Parsing NCBI taxonomy from GTDB metadata files:')

        (ncbi_taxa,
         ncbi_lineages,
         gtdb_sp_clusters,
         gtdb_sp_to_rid,
         gtdb_rep_taxa,
         type_strains,
         refseq_refs,
         genome_taxid) = self.parse_gtdb_metadata(ar53_metadata_file, bac120_metadata_file)

        self.logger.info(
            f' - read NCBI taxonomy for {len(ncbi_taxa):,} genomes')
        self.logger.info(
            f' - identified {len(gtdb_sp_clusters):,} GTDB species clusters')
        self.logger.info(
            f' - identified {len(type_strains):,} type strains of NCBI species '
            f'({sum(ts for _, ts in type_strains.values()):,} type species of genus)')
        self.logger.info(
            f' - identified {len(refseq_refs):,} NCBI RefSeq reference genomes')
        self.check_gtdb_taxa([gtdbtk_ar_assignments, gtdbtk_bac_assignments], gtdb_rep_taxa)

        # assign NCBI taxids to the NCBI taxa of the GTDB metadata
        self.logger.info(f'Reading NCBI taxonomy from {ncbi_taxdump_dir}:')
        ncbi_taxonomy = NcbiTaxonomy(ncbi_taxdump_dir)
        names = {taxon[3:] for taxon in ncbi_lineages}
        for taxon, lineage in ncbi_lineages.items():
            rank = lineage.index(taxon)
            if len(taxon) > 3 and rank < SPECIES_IDX:
                for name in placeholder_names(taxon, rank, lineage[0] == 'd__Archaea'):
                    names.update(candidatus_variants(name))
        ncbi_taxonomy.load(names)
        if self.output_format == 'submittable':
            ncbi_taxonomy.load_ranked_names()
        self.taxid_of, self.ambiguous_taxa = ncbi_taxonomy.assign_taxids(
            ncbi_lineages, ncbi_taxa, genome_taxid)

        # kept to resolve homonyms for each GTDB species cluster
        self.ncbi_taxonomy = ncbi_taxonomy
        self.ncbi_taxa = ncbi_taxa
        self.genome_taxid = genome_taxid
        self.gtdb_sp_clusters = gtdb_sp_clusters

        # get majority vote NCBI classification for each GTDB species cluster
        self.logger.info(
            'Determining NCBI majority vote classifications for GTDB species clusters.')

        ncbi_sp_classification = self.ncbi_sp_majority_vote(
            gtdb_sp_clusters,
            ncbi_taxa,
            ncbi_lineages)

        self.logger.info(
            f' - identified {len(ncbi_sp_classification):,} GTDB species clusters with an NCBI classification')

        self.ncbi_lineages = ncbi_lineages
        if method == 'type_priority':
            self.type_material = self.index_type_material(type_strains, ncbi_taxa, gtdb_rep_taxa)

            self.logger.info(
                'Determining NCBI classifications for GTDB species clusters with type material priority.')
            cluster_classification = self.ncbi_sp_type_priority(
                gtdb_sp_clusters,
                gtdb_rep_taxa,
                ncbi_taxa,
                type_strains,
                refseq_refs,
                ncbi_sp_classification)

            # number of clusters classified by each rule (provenance without
            # its '+majority_vote@<rank>' part)
            provenance_counts = Counter(provenance.split('+')[0]
                                        for _, provenance, _ in cluster_classification.values())
            for provenance, count in provenance_counts.most_common():
                self.logger.info(f' - {provenance}: {count:,} clusters')

            self.logger.info(
                'Determining NCBI classification for each genome:')
            self.ncbi_type_priority(
                [gtdbtk_ar_assignments, gtdbtk_bac_assignments],
                gtdb_sp_to_rid,
                gtdb_rep_taxa,
                cluster_classification,
                ncbi_sp_classification,
                output_file)

            self.logger.info(f'Results written to: {output_file}')
            return

        # convert GTDB classifications to NCBI classification
        self.logger.info(
            'Determining NCBI majority vote classification for each genome:')

        self.ncbi_majority_vote(
            gtdbtk_ar_assignments,
            ar_sp_tree,
            gtdbtk_bac_assignments,
            bac_sp_tree,
            ncbi_lineages,
            ncbi_sp_classification,
            gtdb_sp_to_rid,
            gtdb_rep_taxa,
            output_file)

        self.logger.info(f'Results written to: {output_file}')

def main():
    columns = '\n'.join(
        textwrap.fill(', '.join(OUTPUT_HEADERS[output_format]) + '.', width=79,
                      initial_indent=f'  {output_format:<13}', subsequent_indent=' ' * 15)
        for output_format in OUTPUT_FORMATS)
    parser = argparse.ArgumentParser(
        prog=__prog_name__,
        add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=textwrap.fill(
            f'{__prog_name__} v{__version__}: {__prog_desc__} Adapted from '
            'gtdb_to_ncbi_majority_vote.py (GTDB-Tk) by Donovan Parks.', width=79),
        epilog='input files:\n'
               '  GTDB metadata files (ar53_metadata_r*.tsv.gz, bac120_metadata_r*.tsv.gz):\n'
               '    https://data.gtdb.ecogenomic.org/releases/latest/\n'
               '  NCBI taxonomy dump of the GTDB release, XXXXXXXX being the date of its NCBI\n'
               '  taxonomy (e.g. 20250907 for GTDB r232):\n'
               '    https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/'
               'taxdump_XXXXXXXX.tar.gz\n\n'
               f'output columns:\n{columns}\n\n'
               'The NCBI submittable name is the species (s__) of the submittable taxonomy.\n'
               'Methods, output columns and provenance values are described in README.md.')

    required = parser.add_argument_group('required arguments')
    required.add_argument('--gtdbtk_output_dir', required=True, metavar='DIR',
                          help='Output directory of the GTDB-Tk classify workflow (summary files '
                               'in classify/ or directly in this directory).')
    required.add_argument('--output_file', required=True, metavar='FILE',
                          help='Output file (tab-separated, one line per genome).')
    required.add_argument('--ncbi_taxdump_dir', required=True, metavar='DIR',
                          help='Directory of the NCBI taxonomy dump (nodes.dmp, names.dmp, '
                               'merged.dmp) of the GTDB release, used to assign NCBI taxids (see '
                               'input files below).')

    metadata = parser.add_argument_group(
        'GTDB metadata files (at least one is required)',
        'Metadata files of the GTDB release used by GTDB-Tk (see input files below).\n'
        'Only the domains of the given files are translated.')
    metadata.add_argument('--ar53_metadata_file', metavar='FILE',
                          help='GTDB archaeal metadata file, e.g. ar53_metadata_r232.tsv.gz.')
    metadata.add_argument('--bac120_metadata_file', metavar='FILE',
                          help='GTDB bacterial metadata file, e.g. bac120_metadata_r232.tsv.gz.')

    options = parser.add_argument_group('optional arguments')
    options.add_argument('--method', choices=['type_priority', 'majority'], default='type_priority',
                         help='Method used to infer the NCBI classification (default: %(default)s). '
                              'type_priority anchors NCBI names on type strains, type species of '
                              'genera and NCBI RefSeq reference genomes, completed by the majority '
                              'vote when consistent, and does not need the GTDB-Tk trees. majority '
                              'is the original GTDB-Tk majority vote: genomes not assigned to a '
                              'GTDB species use the GTDB-Tk trees if available.')
    options.add_argument('--output_format', choices=OUTPUT_FORMATS, default='taxonomy',
                         help='taxonomy: NCBI classification and taxid of its most resolved taxon. '
                              'submittable: NCBI organism names and taxids to use to submit the '
                              'genomes to NCBI, plain and uncultured, with their NCBI lineages '
                              '(default: %(default)s).')
    options.add_argument('--gtdbtk_prefix', default='gtdbtk', metavar='PREFIX',
                         help='Prefix of the GTDB-Tk output files (default: %(default)s).')
    options.add_argument('--version', action='version', version=f'%(prog)s {__version__}',
                         help='Show the version and exit.')
    options.add_argument('-h', '--help', action='help',
                         help='Show this help message and exit.')

    if len(sys.argv) == 1:
        parser.print_help()
        sys.exit(0)
    args = parser.parse_args()
    if not (args.ar53_metadata_file or args.bac120_metadata_file):
        parser.error(
            'You must specify at least one of --ar53_metadata_file or --bac120_metadata_file')

    print(f'{__prog_name__} v{__version__}: {__prog_desc__}')
    print('  adapted from gtdb_to_ncbi_majority_vote.py (GTDB-Tk) by Donovan Parks\n')
    logger_setup(None,
                 "gtdbtk.log",
                 'GTDB to NCBI taxonomy',
                 __version__,
                 False,
                 False)
    logger = logging.getLogger('timestamp')

    # check the input files exist
    taxdump_files = [os.path.join(args.ncbi_taxdump_dir, f) for f in TAXDUMP_FILES]
    for input_file in [args.ar53_metadata_file, args.bac120_metadata_file] + taxdump_files:
        if input_file and not os.path.exists(input_file):
            logger.error(
                f'Specified input file does not exist: {input_file}')
            sys.exit(1)

    try:
        p = GtdbNcbiTranslate(output_format=args.output_format)
        p.run(args.gtdbtk_output_dir,
              args.ar53_metadata_file,
              args.bac120_metadata_file,
              args.gtdbtk_prefix,
              args.output_file,
              args.ncbi_taxdump_dir,
              args.method)
        logger.info('Done.')
    except SystemExit:
        logger.error('Controlled exit resulting from early termination.')
        sys.exit(1)
    except KeyboardInterrupt:
        logger.error('Controlled exit resulting from interrupt signal.')
        sys.exit(1)
    except GTDBTkExit as e:
        if len(str(e)) > 0:
            logger.error('{}'.format(e))
        logger.error(
            'Controlled exit resulting from an unrecoverable error or warning.')
        sys.exit(1)
    except Exception as e:
        msg = 'Uncontrolled exit resulting from an unexpected error.\n\n'
        msg += '=' * 80 + '\n'
        msg += 'EXCEPTION: {}\n'.format(type(e).__name__)
        msg += '  MESSAGE: {}\n'.format(e)
        msg += '_' * 80 + '\n\n'
        msg += traceback.format_exc()
        msg += '=' * 80
        logger.error(msg)
        sys.exit(1)


if __name__ == "__main__":
    main()