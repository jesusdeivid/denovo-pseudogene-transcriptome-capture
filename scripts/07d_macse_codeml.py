#!/usr/bin/env python3

import textwrap
import argparse
import csv
import json
import re
import subprocess
import yaml
import math

from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from Bio import SeqIO


def run_command(cmd, directory, logfile):

    with open(directory / logfile, "w") as log:

        subprocess.run(
            cmd,
            cwd=directory,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True
        )


def process_pair(row, outdir, ctl, cfg):

    key = row["pair_key"]
    d = outdir / "prepared_pairs" / key

    checkpoint = d / "DNDS_OK.json"

    if checkpoint.exists():
        return json.loads(checkpoint.read_text())

    result = {
        "transcript": row["transcript"],
        "parent_cds": row["parent_cds"],
        "pair_key": key,
        "aligned_codons": "NA",
        "valid_codons": "NA",
        "masked_codons": "NA",
        "macse_internal_stops": "NA",
        "macse_fs_symbols": "NA",
        "dN": "NA",
        "dS": "NA",
        "omega": "NA",
        "omega_ge_min": "NA",
        "ds_saturated": "NA",
        "status": "PENDING",
        "error": ""
    }

    stage = "macse"

    try:

        # 1. Alinhamento codificante

        run_command([
            "macse",
            "-prog", "alignSequences",
            "-seq", "parent.fna",
            "-seq_lr", "candidate.fna",
            "-gc_def", "1",
            "-out_NT", "aln_NT.fasta",
            "-out_AA", "aln_AA.fasta"
        ], d, "macse.log")

        raw = {
            r.id: str(r.seq).upper()
            for r in SeqIO.parse(
                d / "aln_NT.fasta", "fasta"
            )
        }

        aa = {
            r.id: str(r.seq).upper()
            for r in SeqIO.parse(
                d / "aln_AA.fasta", "fasta"
            )
        }

        result["macse_fs_symbols"] = (
            raw["candidate"].count("!")
        )

        result["macse_internal_stops"] = (
            aa["candidate"].rstrip("-")[:-1].count("*")
        )

        # 2. Exportacao do alinhamento

        stage = "export"

        run_command([
            "macse",
            "-prog", "exportAlignment",
            "-align", "aln_NT.fasta",
            "-codonForInternalStop", "NNN",
            "-codonForFinalStop", "NNN",
            "-codonForInternalFS", "NNN",
            "-codonForExternalFS", "NNN",
            "-charForRemainingFS", "N",
            "-out_NT", "aln_clean.fasta"
        ], d, "macse_export.log")

        # 3. Controle de qualidade dos codons

        stage = "codon_qc"

        seqs = {
            r.id: str(r.seq).upper()
            for r in SeqIO.parse(
                d / "aln_clean.fasta", "fasta"
            )
        }

        if set(seqs) != {"parent", "candidate"}:
            raise ValueError("Unexpected sequence IDs")

        parent = seqs["parent"]
        candidate = seqs["candidate"]

        if len(parent) != len(candidate):
            raise ValueError("Unequal alignment lengths")

        if len(parent) % 3 != 0:
            raise ValueError("Alignment not divisible by 3")

        valid_parent = []
        valid_candidate = []

        stops = {"TAA", "TAG", "TGA"}

        for i in range(0, len(parent), 3):

            p = parent[i:i+3]
            c = candidate[i:i+3]

            if not set(p+c).issubset(set("ACGT")):
                continue

            if p in stops or c in stops:
                continue

            valid_parent.append(p)
            valid_candidate.append(c)

        n = len(valid_parent)

        result["aligned_codons"] = len(parent) // 3
        result["valid_codons"] = n
        result["masked_codons"] = len(parent) // 3 - n

        if n < cfg["min_valid_codons"]:

            result["status"] = "insufficient_valid_codons"

        else:

            # 4. Gerar PHYLIP

            stage = "phylip"

            pseq = "".join(valid_parent)
            cseq = "".join(valid_candidate)

            with open(d / "pair.phy", "w") as out:

                out.write(f"  2  {len(pseq)}\n")

                out.write("parent\n")
                out.write("\n".join(textwrap.wrap(pseq, 60)) + "\n")

                out.write("candidate\n")
                out.write("\n".join(textwrap.wrap(cseq, 60)) + "\n")

            # 5. Configurar codeml

            control = ctl.replace(
                "SEQFILE", "pair.phy"
            ).replace(
                "OUTFILE", "codeml.out"
            )

            (d / "codeml.ctl").write_text(control)

            # 6. Executar codeml

            stage = "codeml"

            run_command([
                "codeml", "codeml.ctl"
            ], d, "codeml.log")

            # 7. Recuperar estimativas

            stage = "parse_codeml"

            text = (d / "codeml.out").read_text()

            number = r"([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"

            pattern = (
                r"dN/dS\s*=\s*" + number +
                r"\s+dN\s*=\s*" + number +
                r"\s+dS\s*=\s*" + number
            )

            matches = re.findall(pattern, text)

            if not matches:
                raise ValueError("dN/dS estimates not found")

            omega, dn, ds = map(float, matches[-1])

            if not all(
                math.isfinite(x) and x >= 0
                for x in (omega, dn, ds)
            ):
                raise ValueError("Invalid estimates")

            result.update({
                "dN": dn,
                "dS": ds,
                "omega": omega,
                "ds_saturated": int(ds > cfg["max_ds"])
            })

            if ds == 0:

                result["status"] = "ds_zero"
                result["omega"] = "NA"

            elif ds > cfg["max_ds"]:

                result["status"] = "ds_saturated"

            else:

                result["omega_ge_min"] = int(
                    omega >= cfg["omega_min"]
                )

                result["status"] = "PASS"

        # Checkpoint para resultados concluidos

        tmp = d / "DNDS_OK.json.tmp"

        tmp.write_text(json.dumps(result, indent=2))
        tmp.replace(checkpoint)

    except Exception as e:

        result["status"] = stage + "_error"
        result["error"] = str(e)

    return result


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--species", required=True)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--config", required=True)
    ap.add_argument("--ctl", required=True)

    a = ap.parse_args()

    outdir = Path(
        f"results/07_dnds/{a.species}"
    ).resolve()

    with open(a.config) as fh:
        cfg = yaml.safe_load(fh)["parent"]

    ctl = Path(a.ctl).read_text()

    with open(outdir / "coding_pairs.tsv") as fh:

        rows = [
            r for r in csv.DictReader(
                fh, delimiter="\t"
            )
            if r["status"] == "PASS"
        ]

    if not rows:
        raise SystemExit("No eligible coding pairs")

    print(f"Species: {a.species}", flush=True)
    print(f"Pairs: {len(rows)}", flush=True)

    results = []
    counts = Counter()

    with ThreadPoolExecutor(max_workers=a.jobs) as pool:

        for i, result in enumerate(

            pool.map(
                lambda r: process_pair(
                    r, outdir, ctl, cfg
                ),
                rows
            ),

            1
        ):

            results.append(result)
            counts[result["status"]] += 1

            if i % 25 == 0 or i == len(rows):

                print(
                    f"Progress: {i}/{len(rows)}",
                    flush=True
                )

    output = outdir / f"{a.species}.dnds.tsv"
    tmp = output.with_suffix(".tsv.tmp")

    with open(tmp, "w") as out:

        writer = csv.DictWriter(
            out,
            fieldnames=list(results[0]),
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(results)

    tmp.replace(output)

    for k, v in sorted(counts.items()):
        print(f"{k}\t{v}")

    print(f"TOTAL\t{len(results)}")

    if any(k.endswith("_error") for k in counts):
        raise SystemExit(1)

    (outdir / "DNDS_STEP_OK").touch()


if __name__ == "__main__":
    main()

