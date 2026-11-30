#!/usr/bin/env python3

import argparse
import csv
import os
import sys
import statistics
import pysam
import yaml


def mean_depth(bam, tx, start, end, bq, mq):

    length = bam.get_reference_length(tx)

    start = max(0, start)
    end = min(length, end)

    if end <= start:
        return 0.0

    def read_filter(r):
        return (
            not r.is_unmapped
            and not r.is_secondary
            and not r.is_supplementary
            and not r.is_qcfail
            and r.mapping_quality >= mq
        )

    cols = bam.count_coverage(
        tx, start, end,
        quality_threshold=bq,
        read_callback=read_filter
    )

    return sum(sum(c) for c in cols) / (end - start)


def window_stats(bam, tx, s0, e0, anchor, bq, mq):

    wstart = s0 - anchor
    wend = e0 + anchor

    spanning = 0
    support = 0
    alt_core = 0

    support_fragments = set()
    discordant_fragments = set()

    for read in bam.fetch(tx, wstart, wend):

        if (
            read.is_unmapped
            or read.is_secondary
            or read.is_supplementary
            or read.is_qcfail
            or read.mapping_quality < mq
        ):
            continue

        if (
            read.reference_start > wstart
            or read.reference_end < wend
        ):
            continue

        if not read.has_tag("MD"):
            raise RuntimeError("BAM sem tag MD")

        qualities = read.query_qualities

        if qualities is None:
            continue

        disc_window = False
        disc_core = False
        low_quality = False
        covered = set()

        for qpos, rpos, rbase in read.get_aligned_pairs(
            with_seq=True
        ):

            if rpos is None:
                continue

            if not wstart <= rpos < wend:
                continue

            covered.add(rpos)
            in_core = s0 <= rpos < e0

            if qpos is None:

                disc_window = True

                if in_core:
                    disc_core = True

            else:

                if qualities[qpos] < bq:
                    low_quality = True

                if rbase is not None and rbase.islower():

                    disc_window = True

                    if in_core:
                        disc_core = True

        # Insercoes em relacao ao transcrito

        rpos = read.reference_start
        qpos = 0

        for op, ln in read.cigartuples or []:

            if op in (0, 7, 8):
                rpos += ln
                qpos += ln

            elif op in (2, 3):
                rpos += ln

            elif op == 1:

                if wstart <= rpos <= wend:

                    disc_window = True

                    if s0 <= rpos <= e0:
                        disc_core = True

                    if any(
                        q < bq
                        for q in qualities[qpos:qpos + ln]
                    ):
                        low_quality = True

                qpos += ln

            elif op == 4:
                qpos += ln

        if low_quality:
            continue

        if len(covered) != wend - wstart:
            continue

        spanning += 1

        if not disc_window:

            support += 1
            support_fragments.add(read.query_name)

        if disc_core:

            alt_core += 1
            discordant_fragments.add(read.query_name)

    # Fragmentos com evidencia conflitante
    # nao entram como suporte independente.

    support_fragments -= discordant_fragments

    return spanning, support, alt_core, len(support_fragments)


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--sites", required=True)
    ap.add_argument("--species", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True)

    a = ap.parse_args()

    with open(a.config) as f:
        cfg = yaml.safe_load(f)["readback"]

    anchor = cfg["anchor_bp"]
    bq = cfg.get("min_base_quality", 20)
    mq = cfg.get("min_mapping_quality", 1)
    flank = cfg.get("coverage_flank_bp", 100)

    os.makedirs(
        os.path.dirname(a.out) or ".",
        exist_ok=True
    )

    lib = os.path.basename(a.bam).removesuffix(
        ".primary.bam"
    )

    tmp = a.out + ".tmp"

    n_total = 0
    n_pass = 0

    with pysam.AlignmentFile(a.bam, "rb") as bam, \
         open(a.sites) as inp, \
         open(tmp, "w") as out:

        refs = dict(zip(bam.references, bam.lengths))

        writer = csv.writer(
            out, delimiter="\t", lineterminator="\n"
        )

        writer.writerow([
            "species", "transcript", "type",
            "start0", "end0", "strand", "library",
            "depth", "spanning", "support",
            "support_fragments", "alt_frac",
            "cov_up", "cov_down", "cov_step",
            "lib_pass", "status"
        ])

        for line in inp:

            if not line.strip():
                continue

            tx, typ, start, end, strand = \
                line.rstrip("\n").split("\t")

            s0, e0 = int(start), int(end)

            n_total += 1

            prefix = [
                a.species, tx, typ,
                s0, e0, strand, lib
            ]

            if tx not in refs:

                writer.writerow(
                    prefix + ["NA"] * 8 +
                    [0, "missing_reference"]
                )

                continue

            if not 0 <= s0 < e0 <= refs[tx]:

                writer.writerow(
                    prefix + ["NA"] * 8 +
                    [0, "invalid_coordinates"]
                )

                continue

            if (
                s0 - anchor < 0
                or e0 + anchor > refs[tx]
            ):

                writer.writerow(
                    prefix + ["NA"] * 8 +
                    [0, "insufficient_anchor"]
                )

                continue

            depth = mean_depth(
                bam, tx, s0, e0, bq, mq
            )

            spanning, support, alt, fragments = \
                window_stats(
                    bam, tx, s0, e0,
                    anchor, bq, mq
                )

            cov_up = mean_depth(
                bam, tx, s0 - flank, s0, bq, mq
            )

            cov_dn = mean_depth(
                bam, tx, e0, e0 + flank, bq, mq
            )

            step = (
                max(cov_up, cov_dn) /
                min(cov_up, cov_dn)
                if min(cov_up, cov_dn) > 0
                else float("inf")
            )

            alt_frac = alt / spanning if spanning else 1.0

            ok = (
                depth >= cfg["min_depth"]
                and support >= cfg["min_support_reads"]
                and alt_frac <= cfg["max_alt_fraction"]
                and step <= cfg["max_coverage_step"]
            )

            status = "PASS" if ok else "FAIL"

            if ok:
                n_pass += 1

            writer.writerow(prefix + [
                f"{depth:.2f}",
                spanning,
                support,
                fragments,
                f"{alt_frac:.4f}",
                f"{cov_up:.2f}",
                f"{cov_dn:.2f}",
                f"{step:.3f}",
                int(ok),
                status
            ])

            if n_total % 10000 == 0:

                print(
                    f"{n_total} eventos; {n_pass} PASS",
                    file=sys.stderr,
                    flush=True
                )

    os.replace(tmp, a.out)

    print(
        f"TOTAL={n_total} PASS={n_pass}",
        file=sys.stderr
    )


if __name__ == "__main__":
    main()

