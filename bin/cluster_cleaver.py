#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
   break swarm clusters, using sample distribution data
"""

import sys

if sys.version_info < (3, 10):
    sys.exit(
        "cluster_cleaver.py: Python >= 3.10 required, found "
        + sys.version.split()[0]
        + ". Enable a container or conda profile"
        + " (e.g. -profile apptainer)."
    )

__author__ = "Frédéric Mahé <frederic.mahe@cirad.fr>"
__date__ = "2021/03/19"
__version__ = "$Revision: 1.2"

import argparse  # noqa: E402
import logging  # noqa: E402
import operator  # noqa: E402
import os  # noqa: E402
from collections import deque  # noqa: E402
from fractions import Fraction  # noqa: E402
from typing import Optional  # noqa: E402


logger = logging.getLogger(__name__)


# *************************************************************************** #
#                                                                             #
#                                  Functions                                  #
#                                                                             #
# *************************************************************************** #

def per_sample_stats_parse(
    per_sample_stats_file: str,
    percentage: float,
    number_of_samples: Optional[int] = None,
) -> tuple[Fraction, dict[str, int]]:
    """
    Map samples, OTU seeds and stats.

    D30: `number_of_samples` is the run's sample count, empty samples
    included ([S09]); when it is not given, the distinct sample names
    of the per-sample stats are counted.
    """
    separator = "\t"
    per_sample_stats: dict[str, int] = {}
    samples: set[str] = set()

    with open(per_sample_stats_file, "r") as stats_file:
        logger.info("parsing per-sample stats")
        for line in stats_file:
            line = line.strip()
            if not line:  # D30: skip blank lines
                continue
            sample, cloud, mass, seed, seed_abundance = (
                line.split(separator)[0:5])
            if seed in per_sample_stats:
                per_sample_stats[seed] += 1
            else:
                per_sample_stats[seed] = 1
            samples.add(sample)

    if number_of_samples is None:
        number_of_samples = len(samples)

    # keep only local seeds present in at least "percentage" of samples
    # (D30: exact decimal product, 0.07 x 100 is 7, not
    # 7.000000000000001)
    threshold = Fraction(str(percentage)) * number_of_samples
    logger.info(
        "cleaving threshold: %s (--percentage %s of %s samples)",
        float(threshold), percentage, number_of_samples,
    )
    seeds = {k: v for k, v in per_sample_stats.items() if v >= threshold}

    return threshold, seeds


def stats_parse(
    global_stats_file: str,
    threshold: Fraction,
    seeds: dict[str, int],
) -> None:
    """
    Find and eliminate global seeds.
    """
    separator = "\t"
    # 1 - a secondary seed cannot be more abundant than the global
    # seed, otherwise it would have been selected to be the global
    # seed.
    # 2 - a secondary seed cannot have less reads than the threshold
    # value, otherwise it would appear in "percentage" samples with
    # less than 1 read per sample which is not possible.
    # 3 - consequently, a global seed cannot have an abundance smaller
    # than the threshold value.
    with open(global_stats_file, "r") as stats_file:
        logger.info("parsing stats")
        for line in stats_file:
            line = line.strip().split(separator)
            cloud, mass, seed, seed_abundance, singletons = line[0:5]

            # stats file is sorted by decreasing seed_abundance
            if int(seed_abundance) < threshold:
                break  # no need to read more lines (see point 3)

            # only check clusters with at least two unique sequences,
            # and with enough reads to be hosting a secondary seed
            # that passes our threshold
            if int(cloud) > 1 and int(mass) >= 2 * threshold + int(singletons):
                # eliminate global seeds from the list of seeds
                if seed in seeds:
                    del seeds[seed]

    return None


def swarms_parse(
    swarms_file: str,
    seeds: dict[str, int],
) -> tuple[dict[str, int], dict[str, str]]:
    """
    Map amplicons and abundance values. Only keep clusters with local seeds.
    """
    # Can a global seed be absent from the local seed list? Yes, it is
    # possible: an amplicon can be very abundant in one sample, and a
    # nearly-identical amplicon can be present in many samples but
    # with a lower total abundance. Hence, I can only rely on a search
    # through the "swarms" file to get a full list of clusters that
    # can be cleaved.
    swarms: dict[str, int] = {}
    global_seeds: dict[str, str] = {}
    seeds_set = set(seeds.keys())
    number_of_seeds = len(seeds_set)

    with open(swarms_file, "r") as swarms_file:
        logger.info("parsing swarms")
        for line in swarms_file:
            # D30: names are parsed on ";size=" only, so a name may
            # hold "_"
            pairs = [token.rstrip(";").rpartition(";size=")
                     for token in line.split()]
            amplicons = [name for name, _, abundance in pairs]
            abundances = [abundance for name, _, abundance in pairs]
            seed = amplicons[0]
            common = seeds_set & set(amplicons)
            if common:
                number_of_seeds -= len(common)
                for amplicon, abundance in zip(amplicons, abundances):
                    swarms[amplicon] = int(abundance)
                for amplicon in common:
                    global_seeds[amplicon] = seed
            if number_of_seeds == 0:
                break

    return swarms, global_seeds


def carve(
    global_seed: str,
    edges: dict[str, list[str]],
    seeds: dict[str, int],
) -> dict[str, set[str]]:
    """
    Split one cluster into sub-clusters (D30).

    The struct links of the cluster, graft links included, are read as
    undirected edges of a tree rooted at the global seed. Each amplicon
    joins the sub-cluster of the nearest sub-seed on its path to the
    global seed (itself if it is a sub-seed), or the global seed's
    sub-cluster. Sub-clusters are keyed by their seed, the global seed
    first, then the sub-seeds in the order the struct file names them.
    Return an empty dict when the cluster holds no sub-seed other than
    its global seed: such a cluster is not re-emitted ([S22]).
    """
    sub_seeds = [amplicon for amplicon in edges
                 if amplicon in seeds and amplicon != global_seed]
    if not sub_seeds:
        return {}

    clusters: dict[str, set[str]] = {global_seed: {global_seed}}
    for sub_seed in sub_seeds:
        clusters[sub_seed] = {sub_seed}

    owner = {global_seed: global_seed}
    queue = deque([global_seed])
    while queue:
        amplicon = queue.popleft()
        for neighbour in edges.get(amplicon, []):
            if neighbour in owner:
                continue
            if neighbour in clusters:  # a sub-seed starts its own
                owner[neighbour] = neighbour
            else:
                owner[neighbour] = owner[amplicon]
                clusters[owner[amplicon]].add(neighbour)
            queue.append(neighbour)

    return clusters


def struct_parse(
    struct_file: str,
    seeds: dict[str, int],
    global_seeds: dict[str, str],
) -> list[dict[str, set[str]]]:
    """
    carve out sub-clusters.

    D29/D30: every cluster that holds a sub-seed is read to its end,
    including the last cluster of the file, and split by carve().
    """
    separator = "\t"
    global_seeds_set = set(global_seeds.values())
    previous_cluster_id = 0
    global_seed = ""
    # links of the current cluster, in file order (dicts keep it)
    edges: dict[str, list[str]] = {}
    new_clusters: list[dict[str, set[str]]] = []

    def save() -> None:
        if global_seed in global_seeds_set:
            clusters = carve(global_seed, edges, seeds)
            if clusters:
                new_clusters.append(clusters)

    with open(struct_file, "r") as struct_file:
        logger.info("parsing struct")
        for line in struct_file:
            line = line.strip()
            father, son, diffs, cluster_id, steps = line.split(separator)

            # initialize per-cluster parameters
            if int(cluster_id) != previous_cluster_id:
                save()  # save previous results, if any
                previous_cluster_id = int(cluster_id)
                global_seed = father
                edges = {}

            # skip clusters that do not contain local seeds
            if global_seed not in global_seeds_set:
                continue

            edges.setdefault(father, []).append(son)
            edges.setdefault(son, []).append(father)

    save()  # D29: the last cluster of the file

    return new_clusters


def add_abundance_values(
    new_clusters: list[dict[str, set[str]]],
    swarms: dict[str, int],
) -> list[dict[str, list[tuple[str, int]]]]:
    """
    Add abundance values and sort (deal with a rare case).
    """
    logger.info("sorting each cluster")
    new_clusters_with_abundance: list[dict[str, list[tuple[str, int]]]] = []
    for super_cluster in new_clusters:
        super_with_abundance: dict[str, list[tuple[str, int]]] = {}
        for cluster in super_cluster:
            swarm: list[tuple[str, int]] = []
            for amplicon in super_cluster[cluster]:
                abundance = swarms[amplicon]
                swarm.append((amplicon, abundance))
            # sort amplicons by decreasing abundance value and by
            # name (fix a rare bug: a tie leading to wrong seed
            # selection); [S144]: swarm picks its seeds in the same
            # order, so the global seed leads its root sub-cluster
            swarm.sort(key=lambda x: (-x[1], x[0]))

            # the dict is keyed on the post-sort top amplicon; this
            # matches the legacy behaviour (which deepcopied then
            # `del [cluster]` + `[new_seed] = swarm` when the seed
            # changed) while avoiding the deepcopy entirely
            new_seed = swarm[0][0]
            super_with_abundance[new_seed] = swarm
        new_clusters_with_abundance.append(super_with_abundance)

    return new_clusters_with_abundance


def per_cluster_stats(
    out_stats_file: str,
    new_clusters_with_abundance: list[dict[str, list[tuple[str, int]]]],
) -> list[tuple[int, int, str, int, int, str, str]]:
    """
    Compute per-cluster stats.
    """
    logger.info("computing per-cluster stats")
    new_stats = list()
    for super_cluster in new_clusters_with_abundance:
        for cluster in super_cluster:
            total_abundance = 0
            singletons = 0
            seed_abundance = super_cluster[cluster][0][1]
            for amplicon, abundance in super_cluster[cluster]:
                total_abundance += abundance
                if abundance == 1:
                    singletons += 1
            # number_of_uniques = 1  # 1. number of unique amplicons
            # total_abundance = 0    # 2. total abundance of amplicons
            # seed_label = 0         # 3. label of the initial seed
            # seed_abundance = 0     # 4. initial seed abundance
            # singletons = 0         # 5. number of amps with an abundance of 1
            # number_of_steps = 0    # 6. number of steps in the cluster
            # number of layers       # 7. columns 6 and 7 are not updated
            new_stats.append((len(super_cluster[cluster]),
                              total_abundance,
                              cluster,
                              seed_abundance,
                              singletons,
                              "0",
                              "0"))
    # sort clusters by increasing number of reads first, then in a
    # second step sort by decreasing number of unique amplicons, and
    # amplicon name (sort by amplicon name first, stable sorting will
    # preserve the order for ties)
    new_stats.sort(key=operator.itemgetter(2))
    new_stats.sort(key=operator.itemgetter(1, 0), reverse=True)
    with open(out_stats_file, "w") as new_stats_file:
        for t in new_stats:
            print(*t, sep="\t", file=new_stats_file)

    return new_stats


def replaced_seeds(
    out_cleaved_file: str,
    new_clusters: list[dict[str, set[str]]],
) -> None:
    """
    List the global seed of each cleaved cluster ([S145], D31).

    carve() keys each cluster's sub-clusters with the global seed
    first, whether or not it still leads the root sub-cluster.
    """
    logger.info("listing replaced global seeds")
    with open(out_cleaved_file, "w") as cleaved_file:
        for clusters in new_clusters:
            print(next(iter(clusters)), file=cleaved_file)

    return None


def per_cluster_swarms(
    out_swarms_file: str,
    new_clusters_with_abundance: list[dict[str, list[tuple[str, int]]]],
) -> None:
    """
    Compute per-cluster swarms.
    """
    logger.info("computing per-cluster swarms")
    with open(out_swarms_file, "w") as new_swarms_file:
        for super_cluster in new_clusters_with_abundance:
            for cluster in super_cluster:
                print(*[t[0] + ";size=" + str(t[1])
                        for t in super_cluster[cluster]],
                      sep=" ", file=new_swarms_file)

    return None


def fasta_parse(
    fasta_file: str,
    out_fasta_file: str,
    new_stats: list[tuple[int, int, str, int, int, str, str]],
) -> None:
    """
    Get seed sequences, update abundances.
    """
    # No cleaved clusters → write an empty fas2 and bail out. The
    # downstream concatenation (`cat <input>{,2}`) tolerates empty
    # files, so this matches the per_cluster_stats / per_cluster_swarms
    # branches which also produce empty output for an empty input.
    if not new_stats:
        open(out_fasta_file, "w").close()
        return None

    # create a dict of target amplicons and abundances
    fasta: dict[str, list] = {}
    for t in new_stats:
        fasta[t[2]] = [t[1]]
    min_abundance = min([t[3] for t in new_stats])
    # filter the fasta file
    fasta_file_name = fasta_file
    separator = ";size="
    with open(fasta_file, "r") as fasta_file:
        logger.info("parsing fasta file")
        for line in fasta_file:
            if line.startswith(">"):
                amplicon, abundance = line.strip(">;\n").split(separator)
                if int(abundance) < min_abundance:
                    break  # no need to read more lines
            else:
                if amplicon in fasta:
                    fasta[amplicon].append(line.strip())

    with open(out_fasta_file, "w") as new_representatives_file:
        for t in new_stats:
            amplicon = t[2]
            try:
                abundance, sequence = fasta[amplicon]
            except ValueError:
                # D30: on stderr, so the message reaches the log
                sys.exit(
                    "cluster_cleaver.py: no sequence found for seed "
                    + amplicon + " in " + fasta_file_name
                    + " (is it sorted by decreasing abundance, with"
                    + " one line per sequence?)"
                )
            print(">" + amplicon + separator + str(abundance)
                  + "\n" + sequence, sep="", file=new_representatives_file)

    return None


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    """
    Parse arguments from command line.
    """
    parser = argparse.ArgumentParser(
        description="break swarm clusters, using sample distribution data.")

    parser.add_argument("--global_stats",
                        dest="global_stats_file",
                        required=True,
                        help="cluster statistics")

    parser.add_argument("--per_sample_stats",
                        dest="per_sample_stats_file",
                        required=True,
                        help="per-sample cluster statistics")

    parser.add_argument("--fasta",
                        dest="fasta_file",
                        required=True,
                        help="amplicon sequences")

    parser.add_argument("--struct",
                        dest="struct_file",
                        required=True,
                        help="internal structure of clusters")

    parser.add_argument("--swarms",
                        dest="swarms_file",
                        required=True,
                        help="list of amplicons per cluster")

    parser.add_argument("--percentage",
                        dest="percentage",
                        type=float,
                        default=0.05,
                        help="cleaving threshold: a sub-seed candidate "
                             "must appear as a per-sample cluster seed "
                             "in at least this fraction of samples "
                             "(default: 0.05, the legacy keystone value)")

    parser.add_argument("--samples",
                        dest="number_of_samples",
                        type=int,
                        default=None,
                        help="number of samples of the run, empty samples "
                             "included (default: the distinct sample "
                             "names of --per_sample_stats)")

    parser.add_argument("--fastidious",
                        dest="fastidious",
                        action=argparse.BooleanOptionalAction,
                        default=True,
                        help="upstream swarm run used --fastidious; sets "
                             "the representatives output filename suffix "
                             "to '_1f_representatives.fas2' "
                             "(default: True, matches the legacy "
                             "pipeline). Use --no-fastidious for '_1_'.")

    parser.add_argument("--out-stats",
                        dest="out_stats_file",
                        default=None,
                        help="output path for the cleaved cluster stats "
                             "(default: <--global_stats>2)")

    parser.add_argument("--out-swarms",
                        dest="out_swarms_file",
                        default=None,
                        help="output path for the cleaved cluster swarms "
                             "(default: <--swarms>2)")

    parser.add_argument("--out-fasta",
                        dest="out_fasta_file",
                        default=None,
                        help="output path for the cleaved cluster "
                             "representatives FASTA (default: "
                             "<basename of --fasta>_<1|1f>"
                             "_representatives.fas2)")

    parser.add_argument("--out-cleaved",
                        dest="out_cleaved_file",
                        default=None,
                        help="output path for the list of the global "
                             "seeds of the cleaved clusters, one per line "
                             "(default: <basename of --fasta>_<1|1f>"
                             ".cleaved)")

    return parser.parse_args(argv)


def main(argv: Optional[list[str]] = None) -> int:
    """
    break clusters and output updated rep, stats and swarms files.
    """
    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
        stream=sys.stderr,
    )

    # capture arguments
    args = parse_args(argv)
    global_stats_file = args.global_stats_file
    per_sample_stats_file = args.per_sample_stats_file
    struct_file = args.struct_file
    swarms_file = args.swarms_file
    fasta_file = args.fasta_file

    # fastidious or not? (explicit flag, default True — see [S22])
    swarm_parameters = "1f" if args.fastidious else "1"

    # resolve output paths (legacy `<input>2` defaults if --out-* unset)
    out_stats_file = args.out_stats_file or global_stats_file + "2"
    out_swarms_file = args.out_swarms_file or swarms_file + "2"
    out_fasta_file = args.out_fasta_file or (
        os.path.splitext(fasta_file)[0]
        + "_"
        + swarm_parameters
        + "_representatives.fas2"
    )
    out_cleaved_file = args.out_cleaved_file or (
        os.path.splitext(fasta_file)[0]
        + "_"
        + swarm_parameters
        + ".cleaved"
    )

    # cleaving threshold (keystone parameter)
    percentage = args.percentage

    # Parse input files
    threshold, seeds = per_sample_stats_parse(per_sample_stats_file,
                                              percentage,
                                              args.number_of_samples)
    stats_parse(global_stats_file, threshold, seeds)
    swarms, global_seeds = swarms_parse(swarms_file, seeds)
    new_clusters = struct_parse(struct_file, seeds, global_seeds)

    # Add abundance values
    new_clusters_with_abundance = add_abundance_values(new_clusters,
                                                       swarms)

    # Create output files (stats2, swarms2, fas2)
    new_stats = per_cluster_stats(out_stats_file,
                                  new_clusters_with_abundance)
    per_cluster_swarms(out_swarms_file, new_clusters_with_abundance)
    fasta_parse(fasta_file, out_fasta_file, new_stats)

    # [S145]: the global seeds the cleaved clusters replace
    replaced_seeds(out_cleaved_file, new_clusters)

    return 0


# *************************************************************************** #
#                                                                             #
#                                     Body                                    #
#                                                                             #
# *************************************************************************** #

if __name__ == '__main__':
    sys.exit(main())
