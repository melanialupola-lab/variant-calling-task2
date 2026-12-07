import random
import sys
from mutate import read_fasta

def reverse_complement(s):
    # Flip a DNA string to the opposite strand
    pairs = {"A": "T", "T": "A", "C": "G", "G": "C"}
    return "".join(pairs[b] for b in reversed(s))

if __name__ == "__main__":
    fasta_path = sys.argv[1]
    out_path = sys.argv[2]
    coverage = 30
    read_len = 100
    random.seed(1)

    name, seq = read_fasta(fasta_path)
    n_reads = len(seq) * coverage // read_len
    quality = "I" * read_len     # every base gets the same top quality

    with open(out_path, "w") as f:
        for i in range(n_reads):
            start = random.randrange(0, len(seq) - read_len + 1)
            read = seq[start : start + read_len]
            if random.random() < 0.5:        # half the reads come from the other strand
                read = reverse_complement(read)
            f.write("@read" + str(i) + "\n")
            f.write(read + "\n")
            f.write("+\n")
            f.write(quality + "\n")

    print("Reads written:", n_reads)