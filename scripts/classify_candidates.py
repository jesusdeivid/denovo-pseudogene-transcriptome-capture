#!/usr/bin/env python3

import argparse
import csv
import yaml

from pathlib import Path
from collections import Counter, defaultdict
from Bio import SeqIO


TIERS = ["A", "B", "C", "Reject"]
STRATEGIES = ["conservative", "expanded"]


def classify(row, strategy):

    reasons = []

    # ==============================================
    # 1. Criterio fundamental de expressao
    # ==============================================

    if row["expression_pass"] != "1":

        return "Reject", "expression_fail"

    # ==============================================
    # 2. Evidencias de disrupcao
    # ==============================================

    if row["coding_supported"] != "1":
        reasons.append("coding_not_supported")

    elif row["coding_clean"] != "1":
        reasons.append("technical_flags")

    # ==============================================
    # 3. Evidencias conflitantes
    # ==============================================

    if row["vector_hit"] == "1":
        reasons.append("vector_hit")

    if row["self_orf_intact"] == "1":
        reasons.append("self_orf_intact")

    if row["same_trinity_gene_intact"] == "1":
        reasons.append("same_gene_intact")

    if row["any_too_similar_hit"] == "1":
        reasons.append("possible_allele_or_isoform")

    if int(row["n_conflicting_sites"]) > 0:
        reasons.append("second_assembly_conflict")

    # ==============================================
    # 4. Estrategia conservadora
    # ==============================================

    if strategy == "conservative":

        if row["dnds_eligible"] != "1":
            reasons.append("no_eligible_parent")

    # ==============================================
    # 5. Classificacao
    # ==============================================

    if reasons:

        return "C", "|".join(reasons)

    if row["coding_clean_second_asm"] == "1":

        return "A", "coding_readback_expression_second_asm"

    return "B", "coding_readback_expression"


def evolutionary_evidence(row):

    status = row["dnds_status"]

    if status == "NOT_TESTED":
        return "NOT_TESTED"

    if row["ds_saturated"] == "1":
        return "DS_SATURATED"

    if status != "PASS":
        return "UNRESOLVED"

    if row["omega_support"] == "1":
        return "OMEGA_GE_THRESHOLD"

    return "OMEGA_LT_THRESHOLD"


def write_ids(path, ids):

    with open(path, "w") as fh:

        for tx in sorted(ids):
            fh.write(tx + "\n")


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--config", required=True)

    ap.add_argument(
        "--master",
        default=(
            "results/10_classified/"
            "pseudogenes_evidence_master.tsv"
        )
    )

    args = ap.parse_args()

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    out = Path("results/10_classified/final")
    out.mkdir(parents=True, exist_ok=True)

    checkpoint = out / "CLASSIFICATION_OK"
    checkpoint.unlink(missing_ok=True)

    with open(args.master) as fh:

        reader = csv.DictReader(fh, delimiter="\t")

        columns = list(reader.fieldnames)
        rows = list(reader)

    species = cfg["species"]

    counts = Counter()
    reasons = Counter()

    selected = defaultdict(set)
    seen = set()

    # ==============================================
    # 6. Classificar todos os transcritos
    # ==============================================

    for row in rows:

        sp = row["species"]
        tx = row["transcript"]

        if (sp, tx) in seen:
            raise RuntimeError(f"Duplicated transcript: {tx}")

        seen.add((sp, tx))

        if sp not in species:
            raise RuntimeError(f"Unknown species: {sp}")

        row["evolutionary_evidence"] = (
            evolutionary_evidence(row)
        )

        for strategy in STRATEGIES:

            tier, reason = classify(row, strategy)

            row[f"tier_{strategy}"] = tier
            row[f"reason_{strategy}"] = reason

            counts[(sp, strategy, tier)] += 1

            selected[(sp, strategy, tier)].add(tx)

            if tier in ("A", "B"):

                selected[(sp, strategy, "AB")].add(tx)

            if tier in ("C", "Reject"):

                for item in reason.split("|"):

                    reasons[(sp, strategy, item)] += 1

    # ==============================================
    # 7. Tabela master classificada
    # ==============================================

    columns += [
        "evolutionary_evidence",
        "tier_conservative",
        "reason_conservative",
        "tier_expanded",
        "reason_expanded"
    ]

    output = out / "pseudogenes_classified.tsv"

    with open(output, "w") as fh:

        writer = csv.DictWriter(
            fh,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)

    # ==============================================
    # 8. Resumo da classificacao
    # ==============================================

    summary = out / "classification_summary.tsv"

    with open(summary, "w") as fh:

        writer = csv.writer(
            fh,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writerow([
            "species", "strategy", "total",
            "A", "B", "C", "Reject",
            "A_plus_B", "retention_pct"
        ])

        for strategy in STRATEGIES:

            totals = Counter()

            for sp in species:

                values = {
                    tier: counts[(sp, strategy, tier)]
                    for tier in TIERS
                }

                total = sum(values.values())
                ab = values["A"] + values["B"]

                totals.update(values)

                writer.writerow([
                    sp, strategy, total,
                    *[values[t] for t in TIERS],
                    ab,
                    round(100 * ab / total, 2)
                    if total else 0
                ])

            total = sum(totals.values())
            ab = totals["A"] + totals["B"]

            writer.writerow([
                "TOTAL", strategy, total,
                *[totals[t] for t in TIERS],
                ab,
                round(100 * ab / total, 2)
                if total else 0
            ])

    # ==============================================
    # 9. Motivos de classificacao C ou Reject
    # ==============================================

    with open(out / "classification_reasons.tsv", "w") as fh:

        writer = csv.writer(
            fh,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writerow([
            "species", "strategy", "reason", "n"
        ])

        for key, n in sorted(reasons.items()):

            writer.writerow([*key, n])

    # ==============================================
    # 10. Exportar IDs e sequencias FASTA
    # ==============================================

    for sp in species:

        sp_out = out / sp
        sp_out.mkdir(exist_ok=True)

        fasta = Path(
            f"results/07_dnds/{sp}/"
            f"{sp}.candidates.fasta"
        )

        records = SeqIO.index(str(fasta), "fasta")

        for strategy in STRATEGIES:

            for tier in TIERS + ["AB"]:

                ids = selected[(sp, strategy, tier)]

                prefix = (
                    sp_out / f"{sp}.{strategy}.{tier}"
                )

                write_ids(
                    Path(str(prefix) + ".ids"),
                    ids
                )

                if tier in ("A", "B", "AB"):

                    missing = ids - set(records.keys())

                    if missing:

                        raise RuntimeError(
                            f"Missing FASTA IDs: {sp}"
                        )

                    with open(
                        str(prefix) + ".fasta", "w"
                    ) as fh:

                        SeqIO.write(
                            (records[tx] for tx in sorted(ids)),
                            fh,
                            "fasta"
                        )

        records.close()

        # A estrategia conservadora deve ser
        # um subconjunto da estrategia ampliada.

        conservative = selected[
            (sp, "conservative", "AB")
        ]

        expanded = selected[
            (sp, "expanded", "AB")
        ]

        if not conservative <= expanded:

            raise RuntimeError(
                f"Inconsistent strategies: {sp}"
            )

    checkpoint.touch()

    print(f"TOTAL_TRANSCRIPTS={len(rows)}")
    print(f"MASTER={output}")
    print(f"SUMMARY={summary}")
    print("CLASSIFICATION_OK")


if __name__ == "__main__":
    main()

