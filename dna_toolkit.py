from collections import Counter

CODON_TABLE = {
    "AUG": "M",
    "UUU": "F", "UUC": "F",
    "UUA": "L", "UUG": "L", "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S", "AGU": "S", "AGC": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y",
    "UAA": "*", "UAG": "*", "UGA": "*",
    "CAU": "H", "CAC": "H",
    "CAA": "Q", "CAG": "Q",
    "AAU": "N", "AAC": "N",
    "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D",
    "GAA": "E", "GAG": "E",
    "UGU": "C", "UGC": "C",
    "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

COMPLEMENT_MAP = str.maketrans("ATGC", "TACG")


def clean_and_validate(seq):
    cleaned = "".join(seq.upper().split())
    invalid = set(cleaned) - {"A", "T", "G", "C"}
    if not cleaned:
        raise ValueError("Sequence cannot be empty.")
    if invalid:
        raise ValueError(f"Invalid DNA characters: {sorted(invalid)}")
    return cleaned


def nucleotide_counts(seq):
    counts = Counter(seq)
    return {base: counts.get(base, 0) for base in "ATGC"}


def gc_content(seq):
    gc = seq.count("G") + seq.count("C")
    return round((gc / len(seq)) * 100, 2)


def complement(seq):
    return seq.translate(COMPLEMENT_MAP)


def reverse_complement(seq):
    return complement(seq)[::-1]


def transcribe(seq):
    return seq.replace("T", "U")


def translate(mrna):
    protein = []
    for i in range(0, len(mrna) - 2, 3):
        codon = mrna[i:i + 3]
        protein.append(CODON_TABLE.get(codon, "?"))
    return "".join(protein)


def find_motif(seq, motif):
    motif = clean_and_validate(motif)
    positions = []
    start = 0
    while True:
        idx = seq.find(motif, start)
        if idx == -1:
            break
        positions.append(idx + 1)
        start = idx + 1
    return positions


def print_report(seq):
    mrna = transcribe(seq)
    print("\n--- DNA Sequence Analysis Report ---")
    print(f"Length             : {len(seq)} bp")
    print(f"Nucleotide Counts  : {nucleotide_counts(seq)}")
    print(f"GC Content         : {gc_content(seq)}%")
    print(f"Complement         : {complement(seq)}")
    print(f"Reverse Complement : {reverse_complement(seq)}")
    print(f"mRNA Transcript    : {mrna}")
    print(f"Protein Sequence   : {translate(mrna)}")
    print("------------------------------------\n")


def main():
    print("=== DNA Sequence Analysis Toolkit ===")
    raw_seq = input("Enter DNA (or press Enter): ").strip()

    if not raw_seq:
        raw_seq = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
        print(f"Sample sequence: {raw_seq}")

    try:
        seq = clean_and_validate(raw_seq)
    except ValueError as err:
        print(f"Error: {err}")
        return

    print_report(seq)

    while True:
        motif = input("Search motif (or Enter to exit): ").strip()
        if not motif:
            break
        try:
            hits = find_motif(seq, motif)
            if hits:
                print(f"Found '{motif.upper()}' at: {hits}\n")
            else:
                print(f"'{motif.upper()}' not found.\n")
        except ValueError as err:
            print(f"Error: {err}\n")


if __name__ == "__main__":
    main()
