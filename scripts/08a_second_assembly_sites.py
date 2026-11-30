#!/usr/bin/env python3

import argparse
import csv
import yaml
import os

from pathlib import Path
from collections import defaultdict, Counter
from bisect import bisect_left, bisect_right


def inspect_alignment(qseq, sseq, qstart, qend, sites, flank,
                      exact_flanks=True):

    qseq = qseq.upper()
    sseq = sseq.upper()

    if len(qseq) != len(sseq):
        raise ValueError("Alignment sequences have different lengths")

    direction = 1 if qend >= qstart else -1
    pos = qstart - 1

    positions = {}

    for i, base in enumerate(qseq):
        if base != "-":
            positions[pos] = i
            pos += direction

    if pos != qend - 1 + direction:
        raise ValueError("Inconsistent BLAST query coordinates")

    results = []

    for site in sites:

        start, end, strand, kind = site

        left = start - flank
        right = end + flank

        if left < 0:
            continue

        if left not in positions or right - 1 not in positions:
            continue

        # Coordenadas das colunas no alinhamento
        w0, w1 = sorted([
            positions[left],
            positions[right - 1]
        ])

        c0, c1 = sorted([
            positions[start],
            positions[end - 1]
        ])

        qcore = qseq[c0:c1 + 1]
        score = sseq[c0:c1 + 1]

        qleft = qseq[w0:c0]
        sleft = sseq[w0:c0]

        qright = qseq[c1 + 1:w1 + 1]
        sright = sseq[c1 + 1:w1 + 1]

        core_exact = (
            qcore == score
            and set(qcore) <= set("ACGT")
        )

        flanks_exact = (
            qleft == sleft
            and qright == sright
            and set(qleft + qright) <= set("ACGT")
        )

        # Uma insercao imediatamente adjacente ao sitio
        # pode alterar sua interpretacao.
        boundary_insertion = (
            (c0 > w0 and qseq[c0 - 1] == "-")
            or
            (c1 < w1 and qseq[c1 + 1] == "-")
        )

        if not core_exact or boundary_insertion:
            status = "conflict"

        elif flanks_exact or not exact_flanks:
            status = "confirmed"

        else:
            status = "flank_mismatch"

        results.append((site, status))

    return results


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--species", required=True)
    ap.add_argument("--config", required=True)

    args = ap.parse_args()

    sp = args.species

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    cc = cfg["classification"]

    flank = cc["second_asm_flank_bp"]
    exact_flanks = cc["second_asm_require_exact_flanks"]

    min_identity = (
        cfg["corroboration"]["min_identity_second"] * 100
    )

    if flank < 1:
        raise ValueError("Flank must be at least 1 bp")

    sites_file = Path(
        f"results/07_dnds/{sp}/{sp}.validated_sites.tsv"
    )

    blast_file = Path(
        f"results/06_second_asm/{sp}/"
        f"{sp}.candidates_vs_spades.tsv"
    )

    outdir = Path(f"results/10_classified/{sp}")
    outdir.mkdir(parents=True, exist_ok=True)

    output = outdir / f"{sp}.second_asm_sites.tsv"

    # --------------------------------------------------
    # 1. Carregar somente os sitios validados
    # --------------------------------------------------

    sites_by_tx = defaultdict(set)

    with open(sites_file) as fh:

        reader = csv.DictReader(fh, delimiter="\t")

        for row in reader:

            if row["lib_pass"] != "1":
                continue

            start = int(row["start0"])
            end = int(row["end0"])

            if start < 0 or end <= start:
                raise ValueError(f"Invalid site: {row}")

            site = (
                start,
                end,
                row["strand"],
                row["type"]
            )

            sites_by_tx[row["transcript"]].add(site)

    sorted_sites = {
        tx: sorted(sites)
        for tx, sites in sites_by_tx.items()
    }

    starts = {
        tx: [s[0] for s in sites]
        for tx, sites in sorted_sites.items()
    }

    n_sites = sum(map(len, sorted_sites.values()))

    print(f"Species: {sp}", flush=True)
    print(f"Candidate transcripts: {len(sorted_sites)}", flush=True)
    print(f"Validated sites: {n_sites}", flush=True)

    # --------------------------------------------------
    # 2. Processar BLASTn em streaming
    # --------------------------------------------------

    tx_with_hit = set()

    evidence = defaultdict(
        lambda: {
            "confirmed": set(),
            "conflict": set(),
            "flank_mismatch": set(),
            "best_confirmed_pident": 0.0
        }
    )

    with open(blast_file) as fh:

        for i, line in enumerate(fh, 1):

            if i % 100000 == 0:
                print(
                    f"BLAST records processed: {i}",
                    flush=True
                )

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 12:
                raise ValueError(
                    f"Expected 12 BLAST columns at line {i}"
                )

            tx, subject = fields[0], fields[1]

            if tx not in sorted_sites:
                continue

            pident = float(fields[2])

            if pident < min_identity:
                continue

            tx_with_hit.add(tx)

            qstart = int(fields[4])
            qend = int(fields[5])

            qseq, sseq = fields[10], fields[11]

            lo = min(qstart, qend) - 1
            hi = max(qstart, qend)

            # Selecionar somente sitios potencialmente
            # cobertos pelo alinhamento.

            a = bisect_left(starts[tx], lo + flank)
            b = bisect_right(starts[tx], hi - flank)

            possible = [
                site for site in sorted_sites[tx][a:b]
                if site[1] + flank <= hi
            ]

            if not possible:
                continue

            results = inspect_alignment(
                qseq, sseq,
                qstart, qend,
                possible, flank,
                exact_flanks
            )

            for site, status in results:

                key = (tx,) + site
                ev = evidence[key]

                ev[status].add(subject)

                if status == "confirmed":

                    ev["best_confirmed_pident"] = max(
                        ev["best_confirmed_pident"],
                        pident
                    )

    # --------------------------------------------------
    # 3. Classificar cada sitio
    # --------------------------------------------------

    columns = [
        "species",
        "transcript",
        "type",
        "start0",
        "end0",
        "strand",
        "n_confirmed_contigs",
        "n_conflicting_contigs",
        "n_flank_mismatch_contigs",
        "best_confirmed_pident",
        "confirmed_contigs",
        "conflicting_contigs",
        "status"
    ]

    counts = Counter()
    tx_confirmed = set()
    tx_mixed = set()

    tmp = output.with_suffix(".tsv.tmp")

    with open(tmp, "w") as out:

        writer = csv.DictWriter(
            out,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()

        for tx in sorted(sorted_sites):

            for site in sorted_sites[tx]:

                start, end, strand, kind = site

                ev = evidence.get((tx,) + site)

                confirmed = ev["confirmed"] if ev else set()
                conflict = ev["conflict"] if ev else set()

                mismatch = (
                    ev["flank_mismatch"] if ev else set()
                )

                if confirmed and conflict:
                    status = "SITE_MIXED"
                    tx_mixed.add(tx)

                elif confirmed:
                    status = "SITE_CONFIRMED"
                    tx_confirmed.add(tx)

                elif conflict:
                    status = "SITE_CONFLICT"

                elif mismatch:
                    status = "SITE_FLANK_MISMATCH"

                elif tx in tx_with_hit:
                    status = "SITE_NOT_COVERED"

                else:
                    status = "NO_SECOND_ASM_HIT"

                counts[status] += 1

                writer.writerow({
                    "species": sp,
                    "transcript": tx,
                    "type": kind,
                    "start0": start,
                    "end0": end,
                    "strand": strand,
                    "n_confirmed_contigs": len(confirmed),
                    "n_conflicting_contigs": len(conflict),
                    "n_flank_mismatch_contigs": len(mismatch),
                    "best_confirmed_pident": (
                        ev["best_confirmed_pident"]
                        if confirmed else "NA"
                    ),
                    "confirmed_contigs": (
                        ",".join(sorted(confirmed)) or "."
                    ),
                    "conflicting_contigs": (
                        ",".join(sorted(conflict)) or "."
                    ),
                    "status": status
                })

    os.replace(tmp, output)

    for status, count in sorted(counts.items()):
        print(f"{status}\t{count}")

    print(f"TOTAL_SITES\t{sum(counts.values())}")
    print(f"TX_WITH_CONFIRMED_SITE\t{len(tx_confirmed)}")
    print(f"TX_WITH_MIXED_SITE\t{len(tx_mixed)}")

    assert sum(counts.values()) == n_sites

    (outdir / "SECOND_ASM_SITES_OK").touch()


if __name__ == "__main__":
    main()
