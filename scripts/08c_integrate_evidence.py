#!/usr/bin/env python3

import argparse
import csv
import re
import yaml

from pathlib import Path
from collections import defaultdict, Counter


def read_tsv(path):

    with open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def load_index(path, key="transcript"):

    result = {}

    for row in read_tsv(path):

        k = row[key]

        if k in result:
            raise ValueError(f"Duplicated ID: {k} in {path}")

        result[k] = row

    return result


def number(value, default=0.0):

    try:
        return float(value)
    except (ValueError, TypeError):
        return default


def site_key(row):

    return (
        row["type"],
        int(row["start0"]),
        int(row["end0"]),
        row["strand"]
    )


def trinity_gene(tx):

    return re.sub(r"_i\d+$", "", tx)


def is_supported(row):

    return row["coding_status"] in {
        "CODING_STOP",
        "CORROBORATED_FRAMESHIFT"
    } and row["readback_pass"] == "1"


def is_clean(row):

    return row["flag"] in {".", "", "NA"}


def second_confirmed(row):

    return row["second_asm_status"] == "SITE_CONFIRMED"


def rank_event(row):

    # Priorizar evidencias concordantes no mesmo sitio.

    return (
        int(is_supported(row)),
        int(is_clean(row)),
        int(second_confirmed(row)),
        int(row["coding_status"] == "CODING_STOP"),
        int(row["exonerate_evidence"] != "."),
        number(row["parent_cov"]),
        number(row["aln_aa"]),
        number(row["support_fragments"]),
        -number(row["alt_frac"], 1.0)
    )


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--species", required=True)
    ap.add_argument("--config", required=True)

    args = ap.parse_args()

    sp = args.species

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    out = Path(f"results/10_classified/{sp}")
    dnds = Path(f"results/07_dnds/{sp}")
    dis = Path("results/09_disruptions")
    qc = Path(f"results/02_asmqc/{sp}")

    checkpoint = out / "INTEGRATION_OK"

    checkpoint.unlink(missing_ok=True)

    if not (out / "CODING_CONTEXT_OK").exists():
        raise RuntimeError("Etapa 08b incompleta")

    # ==================================================
    # 1. Universo prioritario
    # ==================================================

    candidates = set(
        (dnds / f"{sp}.candidates.ids")
        .read_text().split()
    )

    print(f"Species: {sp}", flush=True)
    print(f"Candidates: {len(candidates)}", flush=True)

    # ==================================================
    # 2. Expressao, parentais e dN/dS
    # ==================================================

    expression = load_index(
        dis / f"{sp}.expression.tsv"
    )

    parents = load_index(
        dnds / f"{sp}.parent_assignment.tsv"
    )

    evolution = load_index(
        dnds / f"{sp}.dnds.tsv"
    )

    if candidates - set(expression):
        raise RuntimeError("Missing expression records")

    if candidates - set(parents):
        raise RuntimeError("Missing parent records")

    # ==================================================
    # 3. Vetores
    # ==================================================

    vector_file = qc / f"{sp}.vector_hits.ids"

    if not vector_file.exists():
        raise FileNotFoundError(vector_file)

    with open(vector_file) as fh:

        vectors = {
            line.split()[0].lstrip(">")
            for line in fh
            if line.strip()
        }

    # ==================================================
    # 4. Contexto codificante
    # ==================================================

    coding = defaultdict(list)

    for row in read_tsv(
        out / f"{sp}.coding_context.tsv"
    ):

        tx = row["transcript"]

        if tx in candidates:
            coding[tx].append(row)

    # ==================================================
    # 5. Homologia correspondente aos eventos
    # ==================================================

    required_pairs = {
        (tx, row["parent"])
        for tx, rows in coding.items()
        for row in rows
    }

    homology = {}

    for row in read_tsv(dis / f"{sp}.hits.tsv"):

        key = (row["transcript"], row["parent"])

        if key in required_pairs:
            homology[key] = row

    # ==================================================
    # 6. Integracao por transcrito
    # ==================================================

    counts = Counter()

    output = out / f"{sp}.evidence_master.tsv"
    tmp = Path(str(output) + ".tmp")

    def integrate(tx):

        ex = expression[tx]
        pa = parents[tx]
        dn = evolution.get(tx, {})

        events = coding.get(tx, [])

        supported = [
            r for r in events
            if is_supported(r)
        ]

        clean = [
            r for r in supported
            if is_clean(r)
        ]

        confirmed = [
            r for r in supported
            if second_confirmed(r)
        ]

        clean_confirmed = [
            r for r in clean
            if second_confirmed(r)
        ]

        stops = {
            site_key(r) for r in supported
            if r["coding_status"] == "CODING_STOP"
        }

        frameshifts = {
            site_key(r) for r in supported
            if r["coding_status"] ==
            "CORROBORATED_FRAMESHIFT"
        }

        suggestive = {
            site_key(r) for r in events
            if r["coding_status"] ==
            "SUGGESTIVE_FRAMESHIFT"
        }

        # Nao contar como apenas sugestivo um sitio
        # corroborado por outro alinhamento.

        suggestive -= frameshifts

        conflicts = {
            site_key(r) for r in supported
            if r["second_asm_status"] in {
                "SITE_CONFLICT", "SITE_MIXED"
            }
        }

        best = max(
            events,
            key=rank_event,
            default={}
        )

        best_parent = best.get("parent", "NA")

        hit = homology.get(
            (tx, best_parent), {}
        )

        # dN/dS deve corresponder ao parental
        # utilizado na Etapa 07.

        if dn and (
            dn["parent_cds"] != pa["parent_cds"]
        ):
            raise RuntimeError(
                f"Inconsistent dN/dS parent: {tx}"
            )

        expression_pass = int(
            number(ex["n_lib_expression_pass"])
            >= cfg["readback"]["min_libraries"]
        )

        dn_status = dn.get("status", "NOT_TESTED")

        omega_support = int(
            dn_status == "PASS"
            and dn.get("omega_ge_min") == "1"
            and dn.get("ds_saturated") == "0"
        )

        # Contagens de controle

        counts["total"] += 1
        counts["expression_pass"] += expression_pass
        counts["coding_supported"] += bool(supported)
        counts["coding_clean"] += bool(clean)
        counts["coding_second_asm"] += bool(confirmed)

        counts["coding_clean_second_asm"] += bool(
            clean_confirmed
        )

        counts["self_orf_intact"] += int(
            pa["self_orf_intact"]
        )

        counts["same_gene_intact"] += int(
            pa["same_trinity_gene_intact"]
        )

        counts["vector_hit"] += int(tx in vectors)
        counts["omega_support"] += omega_support

        return {

            # Identificacao

            "species": sp,
            "transcript": tx,
            "trinity_gene": trinity_gene(tx),

            # Evidencias de expressao

            "expression_pass": expression_pass,
            "tpm_mean": ex["tpm_mean"],
            "reads_mean": ex["reads_mean"],
            "boot_lo_min": ex["boot_lo_min"],
            "boot_hi_max": ex["boot_hi_max"],
            "n_lib_expression_pass":
                ex["n_lib_expression_pass"],

            # Disrupcoes unicas

            "n_coding_sites": len({
                site_key(r) for r in events
            }),

            "n_supported_sites": len({
                site_key(r) for r in supported
            }),

            "n_coding_stops": len(stops),
            "n_corroborated_frameshifts":
                len(frameshifts),

            "n_suggestive_frameshifts":
                len(suggestive),

            "n_clean_sites": len({
                site_key(r) for r in clean
            }),

            "n_second_asm_sites": len({
                site_key(r) for r in confirmed
            }),

            "n_clean_second_asm_sites": len({
                site_key(r) for r in clean_confirmed
            }),

            "n_conflicting_sites": len(conflicts),

            # Indicadores para classificacao

            "coding_supported": int(bool(supported)),
            "coding_clean": int(bool(clean)),
            "coding_second_asm": int(bool(confirmed)),

            "coding_clean_second_asm":
                int(bool(clean_confirmed)),

            # Melhor evento

            "best_coding_status":
                best.get("coding_status", "NO_EVENT"),

            "best_disruption_type":
                best.get("type", "NA"),

            "best_start0": best.get("start0", "NA"),
            "best_end0": best.get("end0", "NA"),
            "best_strand": best.get("strand", "NA"),

            "best_disruption_sequence":
                best.get("oriented_sequence", "NA"),

            "best_support_reads":
                best.get("support_reads", "NA"),

            "best_support_fragments":
                best.get("support_fragments", "NA"),

            "best_depth": best.get("depth", "NA"),
            "best_alt_frac": best.get("alt_frac", "NA"),
            "best_cov_step": best.get("cov_step", "NA"),

            "best_second_asm_status":
                best.get("second_asm_status", "NOT_TESTED"),

            "best_exonerate_evidence":
                best.get("exonerate_evidence", "NA"),

            "best_macse_evidence":
                best.get("macse_evidence", "NA"),

            "best_macse_parent":
                best.get("macse_parent", "NA"),

            "best_flag": best.get("flag", "NA"),

            # Homologia proteica

            "homology_parent": best_parent,

            "homology_parent_cov":
                best.get("parent_cov", "NA"),

            "homology_aln_aa":
                best.get("aln_aa", "NA"),

            "homology_pident":
                hit.get("pident", "NA"),

            "homology_evalue":
                hit.get("best_evalue", "NA"),

            "terminal_truncation":
                hit.get("terminal_truncation", "NA"),

            # Parental na mesma especie

            "parent_cds": pa["parent_cds"],
            "parent_nt_identity": pa["nt_identity"],

            "parent_cds_coverage":
                pa["parent_cds_coverage"],

            "self_orf_intact": pa["self_orf_intact"],

            "same_trinity_gene_intact":
                pa["same_trinity_gene_intact"],

            "any_too_similar_hit":
                pa["any_too_similar_hit"],

            "identity_class": pa["identity_class"],
            "parent_verdict": pa["parent_verdict"],
            "dnds_eligible": pa["dnds_eligible"],

            # Evolucao molecular

            "dnds_status": dn_status,
            "dN": dn.get("dN", "NA"),
            "dS": dn.get("dS", "NA"),
            "omega": dn.get("omega", "NA"),

            "valid_codons":
                dn.get("valid_codons", "NA"),

            "ds_saturated":
                dn.get("ds_saturated", "NA"),

            "omega_support": omega_support,

            # Controle de qualidade

            "vector_hit": int(tx in vectors)
        }

    with open(tmp, "w") as fh:

        writer = None

        for tx in sorted(candidates):

            row = integrate(tx)

            if writer is None:

                writer = csv.DictWriter(
                    fh,
                    fieldnames=list(row),
                    delimiter="\t",
                    lineterminator="\n"
                )

                writer.writeheader()

            writer.writerow(row)

    tmp.replace(output)

    if counts["total"] != len(candidates):
        raise RuntimeError("Candidate count mismatch")

    for key, value in sorted(counts.items()):
        print(f"{key}\t{value}")

    checkpoint.touch()

    print(f"OUTPUT: {output}")
    print(f"DONE: {sp}")


if __name__ == "__main__":
    main()
