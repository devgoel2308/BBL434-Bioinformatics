#Dev Goel
import sys


# Read fadsta
# make DNa sequence as a single line string
# Ignoring line with > opening
def read_fasta(filename):
    seq = ""
    with open(filename) as f:
        for line in f:
            if not line.startswith(">"):
                seq += line.strip().upper()
    return seq


# Creating fasta file 
def write_fasta(filename, seq):
    """
    Writes a DNA sequence to a FASTA file in 60-character lines.
    """
    with open(filename, "w") as f:  # rewriting the file from start and emptying the previous file
        f.write(">Output_Plasmid\n")
        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")


# Finding ORI by minimum g-c skew
def find_ori(sequence, window=1000):
    min_skew = float("inf")
    min_pos = 0

    for i in range(len(sequence) - window):
        w = sequence[i:i+window]
        g = w.count("G")
        c = w.count("C")
        if g + c == 0:
            continue
        skew = (g - c) / (g + c)
        if skew < min_skew:   #basic comparing nd replacing method to findwhere is the  minimum g-c skew
            min_skew = skew
            min_pos = i

    return sequence[min_pos:min_pos + window]


# making file parser
def parse_design(filename):
    enzymes = []
    antibiotics = []

    known_enzymes = {
        "EcoRI", "BamHI", "HindIII", "PstI", "SphI",
        "SalI", "XbaI", "KpnI", "SacI", "SmaI"
    }

    with open(filename) as f:
        for line in f:
            if not line.strip():
                continue

            _, value = [x.strip() for x in line.split(",")]

            if value in known_enzymes:
                enzymes.append(value)
            else:
                antibiotics.append(value)

    return enzymes, antibiotics


# loading marker table 
def load_markers(filename="markers.tab"):
    markers = {}   #storing marker names nd seq
    with open(filename) as f:
        for line in f:
            line = line.strip()
            if not line or "\t" not in line:
                continue
            name, seq = line.split("\t")  #splitting
            markers[name] = seq.upper()
    return markers


# Restriction site labels/ matchups
RESTRICTION_SITES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "PstI": "CTGCAG",
    "SphI": "GCATGC",
    "SalI": "GTCGAC",
    "XbaI": "TCTAGA",
    "KpnI": "GGTACC",
    "SacI": "GAGCTC",
    "SmaI": "CCCGGG"
}


def remove_restriction_sites(seq, enzymes):
    for e in enzymes:
        if e in RESTRICTION_SITES:
            seq = seq.replace(RESTRICTION_SITES[e], "")
    return seq


# Main flow/output 
def main():
    if len(sys.argv) != 3:
        print("Usage: python3 code.py genome.fa design.txt")
        sys.exit(1)

    genome_file = sys.argv[1]
    design_file = sys.argv[2]

    genome = read_fasta(genome_file)

    ori = find_ori(genome)

    enzymes, antibiotics = parse_design(design_file)

    markers = load_markers()

    plasmid = ori + genome

    for ab in antibiotics:
        if ab in markers:
            plasmid += markers[ab]
        else:
            pass

    plasmid = remove_restriction_sites(plasmid, enzymes)

    write_fasta("Output.fa", plasmid)



if __name__ == "__main__":
    main()

