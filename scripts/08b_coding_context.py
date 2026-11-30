#!/usr/bin/env python3

import argparse
import csv
import gzip
import tarfile
import yaml
import subprocess
import sys
import importlib.util

from pathlib import Path
from collections import defaultdict, Counter
from itertools import groupby
from contextlib import contextmanager

from pyfaidx import Fasta
from Bio import SeqIO
from Bio.Seq import Seq


# ======================================================
# Funcoes auxiliares
# ======================================================

COLS = (
    "qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore "
    "qlen slen sframe qseq sseq"
).split()

STOPS = {"TAA", "TAG", "TGA"}


def read_tsv(path):

    with open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def site_key(row):

    return (
        row["transcript"],
        row["type"],
        int(row["start0"]),
        int(row["end0"]),
        row["strand"]
    )


def write_tsv(path, columns, rows):

    tmp = Path(str(path) + ".tmp")

    with open(tmp, "w") as fh:

        writer = csv.DictWriter(
            fh,
            fieldnames=columns,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)

    tmp.replace(path)


@contextmanager
def open_tblastn(hom, sp):

    plain = hom / f"{sp}.tblastn.tsv"
    archive = hom / f"{sp}.tblastn.tsv.tar.gz"

    if plain.exists():

        with open(plain) as fh:
            yield fh

    else:

        import io

        with tarfile.open(archive, "r:gz") as tar:

            member = tar.getmember(f"{sp}.tblastn.tsv")

            with io.TextIOWrapper(
                tar.extractfile(member)
            ) as fh:

                yield fh


def parse_hsp(line):

    fields = line.rstrip("\n").split("\t")

    if len(fields) != 17:
        raise ValueError("Invalid TBLASTN format")

    h = dict(zip(COLS, fields))

    for k in (
        "qstart", "qend", "sstart", "send",
        "qlen", "slen", "sframe"
    ):
        h[k] = int(h[k])

    for k in ("pident", "bitscore", "evalue"):
        h[k] = float(h[k])

    return h


def oriented_sequence(fasta, tx, s0, e0, strand):

    seq = str(fasta[tx][s0:e0]).upper()

    if strand == "-":
        seq = str(Seq(seq).reverse_complement())

    return seq


# ======================================================
# TBLASTN: stops prematuros
# ======================================================

def detect_stops(h, fasta, cfg):

    flank = cfg["disruption"]["min_flank_aa"]
    frac = cfg["disruption"]["min_internal_frac"]

    qseq = h["qseq"]
    sseq = h["sseq"]

    if len(qseq) != len(sseq):
        raise ValueError("Invalid HSP alignment")

    paired = [
        q not in "-*" and s not in "-*"
        for q, s in zip(qseq, sseq)
    ]

    total = sum(paired)

    consumed = 0
    left = 0
    qpos = h["qstart"] - 1

    strand = "+" if h["sframe"] > 0 else "-"

    for i, aa in enumerate(sseq):

        if aa == "*" and qseq[i] not in "-*":

            right = total - left

            internal = (
                left >= flank
                and right >= flank
                and left >= total * frac
                and right >= total * frac
            )

            if internal:

                if strand == "+":

                    s0 = h["sstart"] - 1 + 3 * consumed
                    e0 = s0 + 3

                else:

                    e0 = h["sstart"] - 3 * consumed
                    s0 = e0 - 3

                tx = h["sseqid"]

                if 0 <= s0 < e0 <= len(fasta[tx]):

                    codon = oriented_sequence(
                        fasta, tx, s0, e0, strand
                    )

                    if codon in STOPS:

                        yield (
                            tx, "premature_stop",
                            s0, e0, strand
                        ), qpos + 1

        left += int(paired[i])

        if aa != "-":
            consumed += 1

        if qseq[i] != "-":
            qpos += 1


# ======================================================
# TBLASTN: frameshifts corrigidos
# ======================================================

def detect_frameshifts(hsps, cfg):

    flank = cfg["disruption"]["min_flank_aa"]

    hs = sorted(
        hsps,
        key=lambda h: (
            h["qstart"], h["qend"], -h["bitscore"]
        )
    )

    for i, a in enumerate(hs):

        for b in hs[i + 1:]:

            gap = b["qstart"] - a["qend"]

            if gap > 30:
                break

            if gap < -10:
                continue

            if b["qend"] <= a["qend"]:
                continue

            if (a["sframe"] > 0) != (b["sframe"] > 0):
                continue

            if a["sframe"] == b["sframe"]:
                continue

            if min(
                a["qend"] - a["qstart"] + 1,
                b["qend"] - b["qstart"] + 1
            ) < flank:
                continue

            strand = "+" if a["sframe"] > 0 else "-"

            # Exigir progressao colinear no transcrito

            if strand == "+":

                if not (
                    b["sstart"] > a["sstart"]
                    and b["send"] > a["send"]
                ):
                    continue

            else:

                if not (
                    b["sstart"] < a["sstart"]
                    and b["send"] < a["send"]
                ):
                    continue

            # Extremidades adjacentes nas duas fitas

            lo = min(a["send"], b["sstart"])
            hi = max(a["send"], b["sstart"])

            if hi - lo > 60:
                continue

            s0, e0 = lo - 1, hi

            if s0 < 0 or e0 > a["slen"]:
                continue

            yield (
                a["sseqid"],
                "frameshift",
                s0, e0, strand
            ), a["qend"]


# ======================================================
# Exonerate: evidencias em contexto codificante
# ======================================================

def exonerate_evidence(path, candidates, events, fasta, cfg):

    flank = cfg["disruption"]["min_flank_aa"]

    index = defaultdict(list)

    for key, parent in events:
        index[(key[0], parent)].append(key)

    evidence = defaultdict(set)

    with open(path) as fh:

        for line in fh:

            if not line.startswith("vulgar:"):
                continue

            f = line.split()

            parent = f[1]
            tx = f[5]

            if tx not in candidates:
                continue

            pair = (tx, parent)

            if pair not in index:
                continue

            strand = f[8]
            direction = 1 if strand == "+" else -1

            qpos = int(f[2])
            tpos = int(f[6])

            qend = int(f[3])

            ops = f[10:]

            if len(ops) % 3:
                raise ValueError("Invalid vulgar record")

            for i in range(0, len(ops), 3):

                op = ops[i]
                qlen = int(ops[i + 1])
                tlen = int(ops[i + 2])

                next_t = tpos + direction * tlen

                lo, hi = sorted((tpos, next_t))

                for key in index[pair]:

                    _, kind, s0, e0, st = key

                    if st != strand:
                        continue

                    # Stop no quadro de um bloco M

                    if (
                        kind == "premature_stop"
                        and op == "M"
                        and tlen == 3 * qlen
                        and lo <= s0
                        and e0 <= hi
                    ):

                        offset = (
                            s0 - lo if strand == "+"
                            else hi - e0
                        )

                        aa_pos = qpos + offset // 3

                        if (
                            offset % 3 == 0
                            and aa_pos - int(f[2]) >= flank
                            and qend - aa_pos - 1 >= flank
                        ):

                            evidence[(key, parent)].add(
                                "stop_in_frame"
                            )

                    # Operacao F interna e nao multipla de 3

                    if (
                        kind == "frameshift"
                        and op == "F"
                        and tlen % 3 != 0
                        and qpos - int(f[2]) >= flank
                        and qend - qpos >= flank
                        and s0 <= lo
                        and hi <= e0
                    ):

                        evidence[(key, parent)].add(
                            "internal_frameshift"
                        )

                qpos += qlen
                tpos = next_t

    return evidence


# ======================================================
# MACSE: correspondencia com os sitios originais
# ======================================================

def macse_evidence(dnds_dir, fasta, cfg):

    flank = cfg["disruption"]["min_flank_aa"]

    evidence = defaultdict(set)

    pairs = {
        r["pair_key"]: r
        for r in read_tsv(dnds_dir / "coding_pairs.tsv")
        if r["status"] == "PASS"
    }

    sites = defaultdict(list)

    for row in read_tsv(dnds_dir / "coding_sites.tsv"):
        sites[row["pair_key"]].append(row)

    for pair_key, rows in sites.items():

        if pair_key not in pairs:
            continue

        pair = pairs[pair_key]

        folder = dnds_dir / "prepared_pairs" / pair_key

        aln = folder / "aln_NT.fasta"

        if not aln.exists():
            continue

        seqs = {
            r.id: str(r.seq).upper()
            for r in SeqIO.parse(aln, "fasta")
        }

        parent = seqs["parent"]
        candidate = seqs["candidate"]

        original = str(
            next(
                SeqIO.parse(
                    folder / "candidate.fna", "fasta"
                )
            ).seq
        ).upper()

        # ! e gap nao representam bases reais

        recovered = "".join(
            c for c in candidate if c not in "-!"
        )

        if recovered != original:
            continue

        if len(parent) != len(candidate):
            continue

        if len(candidate) % 3:
            continue

        codons = []
        pos = 0

        for i in range(0, len(candidate), 3):

            p = parent[i:i + 3]
            c = candidate[i:i + 3]

            n = sum(x not in "-!" for x in c)

            paired = (
                set(p + c) <= set("ACGT")
                and p not in STOPS
                and c not in STOPS
            )

            codons.append((pos, pos + n, c, paired))
            pos += n

        total = sum(x[3] for x in codons)
        left = 0

        for s0, e0, codon, paired in codons:

            right = total - left - int(paired)

            if left >= flank and right >= flank:

                for row in rows:

                    a = int(row["region_start0"])
                    b = int(row["region_end0"])

                    kind = row["type"]

                    label = None

                    if (
                        kind == "premature_stop"
                        and codon in STOPS
                        and (a, b) == (s0, e0)
                    ):
                        label = "stop_in_frame"

                    elif (
                        kind == "frameshift"
                        and "!" in codon
                        and a <= s0
                        and e0 <= b
                    ):
                        label = "internal_frameshift"

                    if label:

                        key = (
                            row["transcript"],
                            kind,
                            int(row["original_start0"]),
                            int(row["original_end0"]),
                            pair["strand"]
                        )

                        evidence[key].add(
                            (row["parent_cds"], label)
                        )

            left += int(paired)

    return evidence


# ======================================================
# Reutilizar algoritmo da Etapa 08a
# ======================================================

def second_assembly_new_sites(
    blast_path, new_sites, cfg
):

    spec = importlib.util.spec_from_file_location(
        "second_asm",
        "scripts/08a_second_assembly_sites.py"
    )

    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    flank = cfg["classification"]["second_asm_flank_bp"]

    exact = cfg["classification"][
        "second_asm_require_exact_flanks"
    ]

    identity = (
        cfg["corroboration"]["min_identity_second"] * 100
    )

    by_tx = defaultdict(list)

    for tx, kind, s0, e0, strand in new_sites:

        by_tx[tx].append((s0, e0, strand, kind))

    evidence = defaultdict(set)
    tx_hit = set()

    if new_sites:

        with open(blast_path) as fh:

            for line in fh:

                f = line.rstrip("\n").split("\t")

                if len(f) != 12:
                    raise ValueError("Invalid BLASTn format")

                tx = f[0]

                if tx not in by_tx:
                    continue

                if float(f[2]) < identity:
                    continue

                tx_hit.add(tx)

                qstart, qend = int(f[4]), int(f[5])

                lo = min(qstart, qend) - 1
                hi = max(qstart, qend)

                possible = [
                    s for s in by_tx[tx]
                    if s[0] - flank >= lo
                    and s[1] + flank <= hi
                ]

                if not possible:
                    continue

                results = module.inspect_alignment(
                    f[10], f[11],
                    qstart, qend,
                    possible, flank, exact
                )

                for site, status in results:

                    s0, e0, strand, kind = site

                    key = (tx, kind, s0, e0, strand)

                    evidence[key].add(status)

    output = {}

    for key in new_sites:

        ev = evidence[key]

        if "confirmed" in ev and "conflict" in ev:
            status = "SITE_MIXED"

        elif "confirmed" in ev:
            status = "SITE_CONFIRMED"

        elif "conflict" in ev:
            status = "SITE_CONFLICT"

        elif "flank_mismatch" in ev:
            status = "SITE_FLANK_MISMATCH"

        elif key[0] in tx_hit:
            status = "SITE_NOT_COVERED"

        else:
            status = "NO_SECOND_ASM_HIT"

        output[key] = status

    return output


# ======================================================
# MAIN
# ======================================================

def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--species", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--bam", required=True)

    args = ap.parse_args()

    sp = args.species

    with open(args.config) as fh:
        cfg = yaml.safe_load(fh)

    hom = Path(f"results/04_homology/{sp}")
    dnds = Path(f"results/07_dnds/{sp}")
    dis = Path("results/09_disruptions")

    out = Path(f"results/10_classified/{sp}")
    out.mkdir(parents=True, exist_ok=True)

    checkpoint = out / "CODING_CONTEXT_OK"
    checkpoint.unlink(missing_ok=True)

    candidates = set(
        (dnds / f"{sp}.candidates.ids").read_text().split()
    )

    fasta = Fasta(
        str(hom / f"{sp}.candidate_tx.fasta")
    )

    print(f"Species: {sp}", flush=True)
    print(f"Priority transcripts: {len(candidates)}", flush=True)

    # --------------------------------------------------
    # 1. Recuperar disrupcoes do TBLASTN
    # --------------------------------------------------

    events = {}

    with open_tblastn(hom, sp) as fh:

        hsps = (
            parse_hsp(line)
            for line in fh
            if line.strip()
        )

        # BLAST normalmente agrupa registros por query

        seen = set()

        for parent, group in groupby(
            hsps, key=lambda h: h["qseqid"]
        ):

            if parent in seen:
                raise RuntimeError(
                    "TBLASTN queries are not grouped"
                )

            seen.add(parent)

            by_tx = defaultdict(list)

            for h in group:

                if h["sseqid"] in candidates:
                    by_tx[h["sseqid"]].append(h)

            for tx, hh in by_tx.items():

                covered = set()

                for h in hh:

                    covered.update(
                        range(h["qstart"], h["qend"] + 1)
                    )

                aln_aa = len(covered)
                coverage = aln_aa / hh[0]["qlen"]

                if (
                    coverage < cfg["homology"]["diamond_subject_cov"]
                    and aln_aa < cfg["homology"]["min_aln_aa"]
                ):
                    continue

                detected = list(
                    detect_frameshifts(hh, cfg)
                )

                for h in hh:
                    detected.extend(
                        detect_stops(h, fasta, cfg)
                    )

                for key, aa_pos in detected:

                    events[(key, parent)] = {
                        "parent_cov": coverage,
                        "aln_aa": aln_aa,
                        "parent_aa_pos": aa_pos
                    }

    print(
        f"Coding events x homologs: {len(events)}",
        flush=True
    )

    all_sites = {key for key, parent in events}

    # --------------------------------------------------
    # 2. Reutilizar readback anterior
    # --------------------------------------------------

    readback = {}

    for row in read_tsv(dis / f"{sp}.readback.tsv"):

        if row["transcript"] not in candidates:
            continue

        key = site_key(row)

        if key in all_sites:
            readback[key] = row

    new_sites = all_sites - set(readback)

    print(f"New sites: {len(new_sites)}", flush=True)

    corrected_input = out / f"{sp}.corrected_sites.tsv"
    corrected_rb = out / f"{sp}.corrected_readback.tsv"

    with open(corrected_input, "w") as fh:

        for key in sorted(new_sites):

            fh.write(
                "\t".join(map(str, key)) + "\n"
            )

    # Chama o validador original, inclusive para
    # arquivo vazio, produzindo cabecalho consistente.

    subprocess.run([
        sys.executable,
        "scripts/validate_disruptions.py",
        "--sites", str(corrected_input),
        "--species", sp,
        "--bam", args.bam,
        "--config", args.config,
        "--out", str(corrected_rb)
    ], check=True)

    for row in read_tsv(corrected_rb):
        readback[site_key(row)] = row

    passed = {
        key for key, row in readback.items()
        if row["lib_pass"] == "1"
    }

    # --------------------------------------------------
    # 3. Segunda montagem
    # --------------------------------------------------

    second = {}

    for row in read_tsv(
        out / f"{sp}.second_asm_sites.tsv"
    ):

        second[site_key(row)] = row["status"]

    missing_second = passed - set(second)

    new_second = second_assembly_new_sites(
        Path(
            f"results/06_second_asm/{sp}/"
            f"{sp}.candidates_vs_spades.tsv"
        ),
        missing_second,
        cfg
    )

    second.update(new_second)

    site_columns = [
        "transcript", "type", "start0",
        "end0", "strand", "status"
    ]

    write_tsv(
        out / f"{sp}.corrected_second_asm.tsv",
        site_columns,
        (
            dict(zip(site_columns, (*key, status)))
            for key, status in sorted(new_second.items())
        )
    )

    # --------------------------------------------------
    # 4. Exonerate e MACSE
    # --------------------------------------------------

    supported_events = {
        pair: info
        for pair, info in events.items()
        if pair[0] in passed
    }

    exo = exonerate_evidence(
        hom / "exonerate.vulgar",
        candidates,
        supported_events,
        fasta,
        cfg
    )

    macse = macse_evidence(dnds, fasta, cfg)

    # --------------------------------------------------
    # 5. Tabela final por sitio e homologo
    # --------------------------------------------------

    columns = [
        "species", "transcript", "parent",
        "type", "start0", "end0", "strand",
        "parent_cov", "aln_aa", "parent_aa_pos",
        "oriented_sequence", "new_site",
        "readback_pass", "support_reads",
        "support_fragments", "alt_frac",
        "depth", "cov_step",
        "second_asm_status",
        "exonerate_evidence",
        "macse_evidence", "macse_parent",
        "homopolymer", "local_maxbase_frac",
        "flag", "coding_status"
    ]

    counts = Counter()
    tx_supported = set()
    tx_corroborated = set()

    def output_rows():

        for (key, parent), info in sorted(events.items()):

            tx, kind, s0, e0, strand = key

            rb = readback.get(key, {})
            rb_pass = key in passed

            ex = exo.get((key, parent), set())
            ma = macse.get(key, set())

            motif = oriented_sequence(
                fasta, tx, s0, e0, strand
            )

            seq = str(fasta[tx][:]).upper()

            window = cfg["disruption"][
                "low_complexity_window"
            ]

            local = seq[
                max(0, s0 - window):
                min(len(seq), e0 + window)
            ]

            lc = (
                max(local.count(b) for b in "ACGT")
                / len(local)
                if local else 0
            )

            def run_length(pos):

                base = seq[pos]
                a, b = pos, pos + 1

                while a > 0 and seq[a - 1] == base:
                    a -= 1

                while b < len(seq) and seq[b] == base:
                    b += 1

                return b - a

            hp = max(
                run_length(s0),
                run_length(e0 - 1)
            )

            flags = []

            if (
                kind == "frameshift"
                and hp > cfg["disruption"]["max_homopolymer"]
            ):
                flags.append("homopolymer_indel")

            if lc > cfg["disruption"]["low_complexity_max_frac"]:
                flags.append("low_complexity")

            if min(s0, len(seq) - e0) < (
                3 * cfg["disruption"]["min_flank_aa"]
            ):
                flags.append("near_tx_end")

            if not rb_pass:

                status = "READBACK_FAIL"

            elif kind == "premature_stop":

                status = "CODING_STOP"

            elif ex or ma:

                status = "CORROBORATED_FRAMESHIFT"

            else:

                status = "SUGGESTIVE_FRAMESHIFT"

            counts[status] += 1

            if status in (
                "CODING_STOP",
                "CORROBORATED_FRAMESHIFT"
            ):

                tx_supported.add(tx)

                if second.get(key) == "SITE_CONFIRMED":
                    tx_corroborated.add(tx)

            yield {
                "species": sp,
                "transcript": tx,
                "parent": parent,
                "type": kind,
                "start0": s0,
                "end0": e0,
                "strand": strand,
                **info,
                "oriented_sequence": motif,
                "new_site": int(key in new_sites),
                "readback_pass": int(rb_pass),
                "support_reads": rb.get("support", "NA"),
                "support_fragments": rb.get(
                    "support_fragments", "NA"
                ),
                "alt_frac": rb.get("alt_frac", "NA"),
                "depth": rb.get("depth", "NA"),
                "cov_step": rb.get("cov_step", "NA"),
                "second_asm_status": second.get(
                    key, "NOT_TESTED"
                ),
                "exonerate_evidence": (
                    ",".join(sorted(ex)) or "."
                ),
                "macse_evidence": (
                    ",".join(sorted({x[1] for x in ma}))
                    or "."
                ),
                "macse_parent": (
                    ",".join(sorted({x[0] for x in ma}))
                    or "."
                ),
                "homopolymer": hp,
                "local_maxbase_frac": round(lc, 4),
                "flag": ",".join(flags) or ".",
                "coding_status": status
            }

    write_tsv(
        out / f"{sp}.coding_context.tsv",
        columns,
        output_rows()
    )

    for status, count in sorted(counts.items()):
        print(f"{status}\t{count}")

    print(f"TOTAL_UNIQUE_SITES\t{len(all_sites)}")
    print(f"READBACK_PASS_SITES\t{len(passed)}")
    print(f"NEW_SITES\t{len(new_sites)}")
    print(f"TX_CODING_SUPPORTED\t{len(tx_supported)}")
    print(f"TX_CODING_SECOND_ASM\t{len(tx_corroborated)}")

    checkpoint.touch()


if __name__ == "__main__":
    main()
