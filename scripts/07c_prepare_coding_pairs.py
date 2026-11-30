
#!/usr/bin/env python3

import argparse
import csv
import hashlib
from pathlib import Path
from collections import defaultdict, Counter

from Bio.Seq import Seq
from pyfaidx import Fasta


def write_fasta(path, name, seq):
    with open(path, "w") as out:
        out.write(f">{name}\n{seq}\n")


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--assignment", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--parent-cds", required=True)
    ap.add_argument("--parent-pep", required=True)
    ap.add_argument("--outdir", required=True)

    a = ap.parse_args()

    outdir = Path(a.outdir)
    pairdir = outdir / "prepared_pairs"

    pairdir.mkdir(parents=True, exist_ok=True)

    candidates = Fasta(a.candidates)
    cds = Fasta(a.parent_cds)
    proteins = Fasta(a.parent_pep)

    sites = defaultdict(list)

    with open(a.sites) as fh:

        for r in csv.DictReader(fh, delimiter="\t"):

            if r["lib_pass"] != "1":
                continue

            sites[r["transcript"]].append(r)

    fields = [
        "transcript",
        "parent_cds",
        "pair_key",
        "strand",
        "qstart0",
        "qend0",
        "candidate_region_nt",
        "parent_nt",
        "parent_aa",
        "parent_translation_ok",
        "n_validated_sites",
        "n_sites_inside",
        "n_sites_same_strand",
        "n_compatible_sites",
        "status"
    ]

    counts = Counter()

    with open(a.assignment) as fh, \
         open(outdir / "coding_pairs.tsv", "w") as out, \
         open(outdir / "coding_sites.tsv", "w") as sout:

        writer = csv.DictWriter(
            out,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()

        sout.write(
            "transcript\tparent_cds\tpair_key\ttype\t"
            "original_start0\toriginal_end0\t"
            "region_start0\tregion_end0\t"
            "oriented_sequence\n"
        )

        for r in csv.DictReader(fh, delimiter="\t"):

            if r["dnds_eligible"] != "1":
                continue

            tx = r["transcript"]
            parent = r["parent_cds"]

            key = hashlib.sha256(
                f"{tx}\t{parent}".encode()
            ).hexdigest()[:20]

            row = {f: "NA" for f in fields}

            row.update({
                "transcript": tx,
                "parent_cds": parent,
                "pair_key": key
            })

            status = "PASS"

            if (
                tx not in candidates
                or parent not in cds
                or parent not in proteins
            ):

                status = "missing_sequence"

            else:

                txseq = str(candidates[tx][:]).upper()
                pcds = str(cds[parent][:]).upper()
                ppep = str(proteins[parent][:]).upper()

                q0 = int(r["qstart0"])
                q1 = int(r["qend0"])
                strand = r["strand"]

                row.update({
                    "strand": strand,
                    "qstart0": q0,
                    "qend0": q1,
                    "parent_nt": len(pcds),
                    "parent_aa": len(ppep.rstrip("*"))
                })

                if not (
                    0 <= q0 < q1 <= len(txseq)
                    and strand in ("+", "-")
                ):

                    status = "invalid_coordinates"

                else:

                    region = txseq[q0:q1]

                    if strand == "-":
                        region = str(
                            Seq(region).reverse_complement()
                        )

                    row["candidate_region_nt"] = len(region)

                    # Validacao da CDS parental
                    translation_ok = False

                    if len(pcds) % 3 == 0:

                        translated = str(
                            Seq(pcds).translate(table=1)
                        )

                        translation_ok = (
                            translated.rstrip("*")
                            == ppep.rstrip("*")
                            and "*" not in translated[:-1]
                            and pcds.startswith("ATG")
                            and translated.endswith("*")
                        )

                    row["parent_translation_ok"] = int(
                        translation_ok
                    )

                    # Remover stop terminal do parental
                    if pcds[-3:] in {"TAA", "TAG", "TGA"}:
                        pcds_macse = pcds[:-3]
                    else:
                        pcds_macse = pcds

                    compatible = []
                    n_inside = 0
                    n_strand = 0

                    for site in sites[tx]:

                        s0 = int(site["start0"])
                        s1 = int(site["end0"])

                        inside = q0 <= s0 < s1 <= q1
                        same_strand = site["strand"] == strand

                        n_inside += int(inside)
                        n_strand += int(same_strand)

                        if not (inside and same_strand):
                            continue

                        if strand == "+":
                            new0 = s0 - q0
                            new1 = s1 - q0
                        else:
                            new0 = q1 - s1
                            new1 = q1 - s0

                        motif = region[new0:new1]

                        compatible.append((
                            site, new0, new1, motif
                        ))

                    row.update({
                        "n_validated_sites": len(sites[tx]),
                        "n_sites_inside": n_inside,
                        "n_sites_same_strand": n_strand,
                        "n_compatible_sites": len(compatible)
                    })

                    if not translation_ok:
                        status = "parent_translation_mismatch"

                    elif not compatible:
                        status = "no_compatible_disruption"

                    if status == "PASS":

                        d = pairdir / key
                        d.mkdir(exist_ok=True)

                        write_fasta(
                            d / "candidate.fna",
                            "candidate",
                            region
                        )

                        write_fasta(
                            d / "parent.fna",
                            "parent",
                            pcds_macse
                        )

                        write_fasta(
                            d / "parent.faa",
                            "parent",
                            ppep.rstrip("*")
                        )

                        for site, new0, new1, motif in compatible:

                            sout.write(
                                f"{tx}\t{parent}\t{key}\t"
                                f"{site['type']}\t"
                                f"{site['start0']}\t"
                                f"{site['end0']}\t"
                                f"{new0}\t{new1}\t{motif}\n"
                            )

            row["status"] = status

            writer.writerow(row)

            counts[status] += 1
            counts["TOTAL"] += 1

    for k, v in sorted(counts.items()):
        print(f"{k}\t{v}")


if __name__ == "__main__":
    main()

