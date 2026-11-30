
#!/usr/bin/env python3

import argparse
import gzip
import json
import os
import sys

import numpy as np
import pandas as pd
import yaml


def read_bootstraps(salmon_dir, expected):

    aux = os.path.join(salmon_dir, "aux_info")

    with open(os.path.join(aux, "meta_info.json")) as f:
        meta = json.load(f)

    nboot = int(meta.get("num_bootstraps", 0))

    if nboot != expected:
        raise ValueError(
            f"Esperados {expected} bootstraps; encontrados {nboot}"
        )

    with gzip.open(
        os.path.join(aux, "bootstrap", "names.tsv.gz"),
        "rt"
    ) as f:
        names = f.read().split()

    if len(names) != len(set(names)):
        raise ValueError("IDs duplicados nos bootstraps")

    with gzip.open(
        os.path.join(aux, "bootstrap", "bootstraps.gz"),
        "rb"
    ) as f:
        raw = f.read()

    arr = np.frombuffer(raw, dtype="<f8")

    if arr.size != nboot * len(names):
        raise ValueError(
            "Dimensoes inesperadas no arquivo de bootstraps"
        )

    arr = arr.reshape(nboot, len(names))

    if not np.isfinite(arr).all() or (arr < 0).any():
        raise ValueError("Valores invalidos nos bootstraps")

    return names, arr


def main():

    ap = argparse.ArgumentParser()

    ap.add_argument("--salmon-dirs", nargs="+", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--out", required=True)

    a = ap.parse_args()

    with open(a.config) as f:
        cfg = yaml.safe_load(f)["expression"]

    min_tpm = cfg["min_tpm"]
    expected = cfg["bootstraps"]

    candidates = set()

    with open(a.sites) as f:
        for line in f:
            if line.strip():
                candidates.add(line.split("\t", 1)[0])

    frames = []

    for d in a.salmon_dirs:

        lib = os.path.basename(
            os.path.normpath(d)
        ).removesuffix(".salmon")

        q = pd.read_csv(
            os.path.join(d, "quant.sf"),
            sep="\t"
        )

        q = q.rename(columns={"Name": "transcript"})

        if q["transcript"].duplicated().any():
            raise ValueError("IDs duplicados em quant.sf")

        quant_names = set(q["transcript"])

        names, boot = read_bootstraps(d, expected)

        if set(names) != quant_names:
            raise ValueError(
                "IDs dos bootstraps e quant.sf nao correspondem"
            )

        idx = [
            i for i, name in enumerate(names)
            if name in candidates
        ]

        selected_names = [names[i] for i in idx]

        selected_boot = boot[:, idx]

        bdf = pd.DataFrame({
            "transcript": selected_names,
            "boot_lo": np.percentile(
                selected_boot, 2.5, axis=0
            ),
            "boot_hi": np.percentile(
                selected_boot, 97.5, axis=0
            )
        })

        q = q.loc[
            q["transcript"].isin(candidates),
            ["transcript", "TPM", "NumReads"]
        ].copy()

        q = q.merge(
            bdf,
            on="transcript",
            how="left",
            validate="one_to_one"
        )

        q["library"] = lib
        q["tpm_pass"] = q["TPM"] >= min_tpm
        q["boot_pass"] = q["boot_lo"] > 0

        q["expression_pass"] = (
            q["tpm_pass"] & q["boot_pass"]
            if cfg["require_boot_ci_gt0"]
            else q["tpm_pass"]
        )

        frames.append(q)

    df = pd.concat(frames, ignore_index=True)

    agg = (
        df.groupby("transcript")
        .agg(
            tpm_mean=("TPM", "mean"),
            tpm_min=("TPM", "min"),
            reads_mean=("NumReads", "mean"),
            boot_lo_min=("boot_lo", "min"),
            boot_hi_max=("boot_hi", "max"),
            n_lib=("library", "nunique"),
            n_lib_tpm_gt_min=("tpm_pass", "sum"),
            n_lib_boot_gt0=("boot_pass", "sum"),
            n_lib_expression_pass=("expression_pass", "sum")
        )
        .reset_index()
    )

    os.makedirs(
        os.path.dirname(a.out) or ".",
        exist_ok=True
    )

    agg.to_csv(
        a.out + ".tmp", sep="\t", index=False
    )

    os.replace(a.out + ".tmp", a.out)

    print(
        f"Candidatos: {len(candidates)}; "
        f"quantificados: {len(agg)}; "
        f"bibliotecas: {df.library.nunique()}",
        file=sys.stderr
    )


if __name__ == "__main__":
    main()

