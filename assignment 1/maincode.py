import os

# Dictionary of markers and their sequences
MARKER_DICT = {

    # Restriction sites
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "PstI": "CTGCAG",
    "KpnI": "GGTACC",
    "SacI": "GAGCTC",
    "SalI": "GTCGAC",
    "XbaI": "TCTAGA",
    "SmaI": "CCCGGG",
    "NotI": "GCGGCCGC",
    "SphI": "GCATGC",

    # Antibiotic resistance (short fragments)
    "Ampicillin": "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTG",
    "KanR": "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAG",
    "CmR": "ATGGAGAAAAAAATCACTGGATATACCACCGTTGATATATCCCAATGG",
    "TetR": "ATGTCTAGATTAGATAAAAGTAAAGTGATTTTAAAG",
    "SpecR": "ATGAAAAACATTGTTTATGTTTACGTTGAG",

    # Blue white selection (lacZ alpha fragment)
    "lacZ_alpha": (
        "ATGACCATGATTACGGATTCACTGGCCGTCGTTTTACAACGTCGTG"
        "ACTGGGAAAACCCTGGCGTTACCCAACTTAATCGCCTTGCAGCAC"
        "ATCCCCCTTTCGCCAGCTGGCGTAATAGCGAAGAGGCCCGCACCG"
    ),

    "Blue_White_Selection": (
        "ATGACCATGATTACGGATTCACTGGCCGTCGTTTTACAACGTCGTG"
        "ACTGGGAAAACCCTGGCGTTACCCAACTTAATCGCCTTGCAGCAC"
        "ATCCCCCTTTCGCCAGCTGGCGTAATAGCGAAGAGGCCCGCACCG"
    )
}


# function to read fasta file
def read_fasta(path):
    seq = ""
    with open(path, "r") as f:
        for line in f:
            if not line.startswith(">"):
                seq += line.strip()
    return seq.upper()


# simple GC skew based ORI prediction
def find_ori(sequence, window=100):

    best_skew = -999
    best_pos = 0

    for i in range(len(sequence) - window):
        part = sequence[i:i+window]

        g = part.count("G")
        c = part.count("C")

        if g + c == 0:
            continue

        skew = (g - c) / (g + c)

        if skew > best_skew:
            best_skew = skew
            best_pos = i

    return best_pos


# find most frequent kmer near ORI
def get_dominant_kmer(sequence, start, k=9):

    region = sequence[start:start+200]
    count_dict = {}

    for i in range(len(region) - k):
        kmer = region[i:i+k]
        count_dict[kmer] = count_dict.get(kmer, 0) + 1

    dominant = max(count_dict, key=count_dict.get)
    return dominant


# read design file and collect sequences
def read_design_file(path):

    marker_seqs = []

    with open(path, "r") as f:
        for line in f:

            line = line.strip()

            if line == "" or line.startswith("#"):
                continue

            parts = line.split(",")

            if len(parts) < 2:
                continue

            marker = parts[1].strip()

            # this is conceptual so no sequence needed
            if marker == "High_Copy_Replication":
                print("High copy replication handled by ORI.")
                continue

            if marker not in MARKER_DICT:
                raise ValueError("Marker '" + marker + "' not recognized")

            marker_seqs.append(MARKER_DICT[marker])

    return marker_seqs


# write final fasta
def write_output(path, sequence):

    with open(path, "w") as f:
        f.write(">Synthetic_Plasmid\n")

        for i in range(0, len(sequence), 70):
            f.write(sequence[i:i+70] + "\n")


def main():

    folder = os.path.dirname(os.path.abspath(__file__))

    fasta_file = os.path.join(folder, "pUC19.fa")
    design_file = os.path.join(folder, "Design_pUC19.txt")
    output_file = os.path.join(folder, "Output.Fa")

    # read backbone
    backbone_seq = read_fasta(fasta_file)

    # predict ori
    ori_pos = find_ori(backbone_seq)
    print("Predicted ORI position:", ori_pos)

    dominant = get_dominant_kmer(backbone_seq, ori_pos)
    print("Dominant k-mer near ORI:", dominant)

    # take 500bp region around ori
    ori_seq = backbone_seq[ori_pos:ori_pos+500]

    # get marker sequences
    markers = read_design_file(design_file)

    # build plasmid
    final_seq = ori_seq

    for m in markers:
        final_seq += m

    print("Final plasmid length:", len(final_seq))

    # write file
    write_output(output_file, final_seq)

    print("Plasmid construction complete. Check Output.Fa")


if __name__ == "__main__":
    main()
