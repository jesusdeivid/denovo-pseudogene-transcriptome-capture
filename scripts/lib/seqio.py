"""Leitor FASTA minimo (sem dependencias) e utilitarios de sequencia."""
import gzip, re

def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, buf = None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)

def load_fasta(path):
    return dict(read_fasta(path))

def homopolymer_run(seq, pos):
    """Maior corrida de base unica que contem a posicao pos (0-based)."""
    if not (0 <= pos < len(seq)):
        return 0
    b = seq[pos].upper()
    i = pos
    while i > 0 and seq[i-1].upper() == b:
        i -= 1
    j = pos
    while j + 1 < len(seq) and seq[j+1].upper() == b:
        j += 1
    return j - i + 1

def max_base_fraction(seq, start, end):
    """Fracao da base mais frequente na janela [start,end) - proxy de baixa complexidade."""
    w = seq[max(0, start):end].upper()
    if not w:
        return 1.0
    return max(w.count(b) for b in "ACGT") / len(w)

def transcript_id(seq_id):
    """Converte identificadores TransDecoder em IDs Trinity."""

    seq_id = seq_id.split()[0]

    # Formato TransDecoder: transcript|m.2048
    seq_id = re.sub(r"\|[mg]\.\d+$", "", seq_id)

    # Formato TransDecoder: transcript.p1
    seq_id = re.sub(r"\.p\d+$", "", seq_id)

    return seq_id


def trinity_gene(tx_id):
    """Recupera o grupo Trinity, independentemente da isoforma."""

    tx_id = transcript_id(tx_id)

    return re.sub(r"_i\d+$", "", tx_id)

'''def trinity_gene(tx_id):
    """TRINITY_DN123_c0_g1_i2 -> TRINITY_DN123_c0_g1 (identidade de 'gene' Trinity)."""
    return re.sub(r"_i\d+$", "", tx_id)'''
