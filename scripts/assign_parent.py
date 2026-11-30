
#!/usr/bin/env python3

import argparse
import os
import sys
import csv
from collections import defaultdict

import yaml

sys.path.insert(
    0,
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "lib")
)

from seqio import read_fasta, transcript_id, trinity_gene


def read_ids(path):
    with open(path) as fh:
        return {x.strip() for x in fh if x.strip()}


def read_parent_ids(path):
    return {name for name, seq in read_fasta(path)}


def load_blastn(path, candidates, parents, cfg):

    best = {}
    best_partial = {}
    self_hits = set()
    same_gene_hits = set()
    too_similar_hits = set()

    for line in open(path):

        f = line.rstrip("\n").split("\t")

        if len(f) != 15:
            raise ValueError("BLASTn deve conter 15 colunas")

        q, s = f[0], f[1]

        if q not in candidates:
            continue

        if s not in parents:
            raise ValueError(f"Parental desconhecido: {s}")

        pid = float(f[2]) / 100
        length = int(f[3])

        qstart, qend = int(f[6]), int(f[7])
        qlen, slen = int(f[8]), int(f[9])

        bitscore = float(f[10])
        sstart, send = int(f[11]), int(f[12])
        evalue = float(f[13])

        strand = "+" if (
            (qend - qstart) * (send - sstart) >= 0
        ) else "-"

        parent_cov = (abs(send - sstart) + 1) / slen
        query_cov = (abs(qend - qstart) + 1) / qlen

        if transcript_id(s) == q:
            self_hits.add(q)
            continue

        if trinity_gene(s) == trinity_gene(q):
            same_gene_hits.add(q)
            continue

        if length < cfg["min_aln_nt"]:
            continue

        hit = {
            "parent": s,
            "identity": pid,
            "length": length,
            "parent_cov": parent_cov,
            "query_cov": query_cov,
            "bitscore": bitscore,
            "evalue": evalue,
            "qstart0": min(qstart, qend) - 1,
            "qend0": max(qstart, qend),
            "sstart0": min(sstart, send) - 1,
            "send0": max(sstart, send),
            "strand": strand
        }

        if (
            q not in best_partial
            or bitscore > best_partial[q]["bitscore"]
        ):
            best_partial[q] = hit

        if parent_cov < cfg["min_parent_cds_coverage"]:
            continue

        if pid > cfg["max_nt_identity"]:
            too_similar_hits.add(q)

        if q not in best or bitscore > best[q]["bitscore"]:
            best[q] = hit

    return (
        best,
        best_partial,
        self_hits,
        same_gene_hits,
        too_similar_hits
    )


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--species", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--blastn", required=True)
    ap.add_argument("--parents", required=True)
    ap.add_argument("--parent-cds", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--prefix", required=True)

    a = ap.parse_args()

    with open(a.config) as fh:
        cfg = yaml.safe_load(fh)["parent"]

    candidates = read_ids(a.candidates)

    proteins = read_parent_ids(a.parents)
    cds = read_parent_ids(a.parent_cds)

    if proteins != cds:
        raise ValueError(
            "IDs das proteinas e CDS parentais nao correspondem"
        )

    intact_tx = {transcript_id(p) for p in proteins}

    intact_genes = {
        trinity_gene(p) for p in proteins
    }

    (
        best,
        partial,
        self_hits,
        same_gene_hits,
        too_similar_hits
    ) = load_blastn(
        a.blastn,
        candidates,
        cds,
        cfg
    )

    counts = defaultdict(int)

    fields = [
        "species",
        "transcript",
        "parent_cds",
        "nt_identity",
        "parent_cds_coverage",
        "query_coverage",
        "aln_nt",
        "bitscore",
        "evalue",
        "qstart0",
        "qend0",
        "sstart0",
        "send0",
        "strand",
        "self_orf_intact",
        "same_trinity_gene_intact",
        "self_blast_hit",
        "same_gene_blast_hit",
        "any_too_similar_hit",
        "identity_class",
        "dnds_eligible",
        "parent_verdict"
    ]

    outpath = a.prefix + ".parent_assignment.tsv"
    pairpath = a.prefix + ".pairs.tsv"

    with open(outpath + ".tmp", "w") as out, \
         open(pairpath + ".tmp", "w") as pairs:

        writer = csv.DictWriter(
            out,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()

        for tx in sorted(candidates):

            hit = best.get(tx, partial.get(tx))

            self_intact = tx in intact_tx

            same_gene = (
                trinity_gene(tx) in intact_genes
                and not self_intact
            )

            reasons = []

            if self_intact:
                reasons.append("self_orf_intact")

            if same_gene and cfg["forbid_same_trinity_gene"]:
                reasons.append("same_gene_intact")

            if hit is None:
                cls = "no_parent_in_species"

            elif tx in too_similar_hits:
                cls = "too_similar"

            elif hit["parent_cov"] < cfg["min_parent_cds_coverage"]:
                cls = "low_parent_coverage"

            elif hit["identity"] < cfg["min_nt_identity"]:
                cls = "too_divergent"

            elif hit["identity"] > cfg["max_nt_identity"]:
                cls = "too_similar"

            else:
                cls = "parent_eligible"

            if cls != "parent_eligible":
                reasons.append(cls)

            eligible = int(not reasons)

            if eligible:
                verdict = "eligible"

            else:
                verdict = "|".join(reasons)

            row = {f: "NA" for f in fields}

            row.update({
                "species": a.species,
                "transcript": tx,
                "self_orf_intact": int(self_intact),
                "same_trinity_gene_intact": int(same_gene),
                "self_blast_hit": int(tx in self_hits),
                "same_gene_blast_hit": int(tx in same_gene_hits),
                "any_too_similar_hit": int(tx in too_similar_hits),
                "identity_class": cls,
                "dnds_eligible": eligible,
                "parent_verdict": verdict
            })

            if hit is not None:

                row.update({
                    "parent_cds": hit["parent"],
                    "nt_identity": f'{hit["identity"]:.6f}',
                    "parent_cds_coverage": f'{hit["parent_cov"]:.6f}',
                    "query_coverage": f'{hit["query_cov"]:.6f}',
                    "aln_nt": hit["length"],
                    "bitscore": hit["bitscore"],
                    "evalue": hit["evalue"],
                    "qstart0": hit["qstart0"],
                    "qend0": hit["qend0"],
                    "sstart0": hit["sstart0"],
                    "send0": hit["send0"],
                    "strand": hit["strand"]
                })

            writer.writerow(row)

            counts[cls] += 1
            counts["total"] += 1
            counts["self_orf_intact"] += int(self_intact)
            counts["same_gene_intact"] += int(same_gene)
            counts["dnds_eligible"] += eligible

            if eligible:

                pairs.write(
                    f"{tx}\t{hit['parent']}\n"
                )

    os.replace(outpath + ".tmp", outpath)
    os.replace(pairpath + ".tmp", pairpath)

    print(f"Species: {a.species}")

    for key, value in sorted(counts.items()):
        print(f"{key}\t{value}")


if __name__ == "__main__":
    main()

