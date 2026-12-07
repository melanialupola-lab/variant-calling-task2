import random
import sys

def read_fasta(path):
    # Read a genome file and return the name and the DNA letters
    name = None
    pieces = []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
        else:
            pieces.append(line.upper())
    return name, "".join(pieces)

def make_variants(seq, n_snps, n_indels):
    # Make a list of changes. Each change is (position, ref, alt, type)
    # position is 0-based. ref = letters in the original, alt = letters that replace them.
    variants = []
    used = []
    kinds = ["SNP"] * n_snps + ["INDEL"] * n_indels
    random.shuffle(kinds)

    for kind in kinds:
        while True:
            pos = random.randrange(100, len(seq) - 100)
            # stay at least 50 letters away from every other change
            too_close = False
            for other in used:
                if abs(pos - other) < 50:
                    too_close = True
            if too_close:
                continue
            # make sure the letters around here are all A, C, G or T
            nearby = seq[pos - 1 : pos + 12]
            if set(nearby) - set("ACGT"):
                continue
            break

        used.append(pos)

        if kind == "SNP":
            old = seq[pos]
            new = random.choice([b for b in "ACGT" if b != old])
            variants.append((pos, old, new, "SNP"))
        else:
            length = random.randint(1, 10)          # 1 to 10 letters
            if random.random() < 0.5:
                # deletion: keep the letter at pos, remove the next 'length' letters
                ref = seq[pos : pos + 1 + length]
                alt = seq[pos]
                variants.append((pos, ref, alt, "DEL"))
            else:
                # insertion: keep the letter at pos, add 'length' random letters after it
                extra = "".join(random.choice("ACGT") for _ in range(length))
                ref = seq[pos]
                alt = seq[pos] + extra
                variants.append((pos, ref, alt, "INS"))
    return variants

def apply_variants(seq, variants):
    # Work from the END of the genome to the START, so that an insertion or
    # deletion never shifts the positions of changes we have not applied yet.
    new_seq = seq
    for pos, ref, alt, kind in sorted(variants, reverse=True):
        # safety check: the original letters must really be there
        assert new_seq[pos : pos + len(ref)] == ref, "ref mismatch!"
        new_seq = new_seq[:pos] + alt + new_seq[pos + len(ref):]
    return new_seq

def write_fasta(name, seq, path):
    # Save the genome, 80 letters per line
    with open(path, "w") as f:
        f.write(">" + name + "\n")
        for i in range(0, len(seq), 80):
            f.write(seq[i : i + 80] + "\n")

def write_vcf(name, seq, variants, path):
    # Save the answer key. VCF positions start at 1, so we add 1 to our 0-based position.
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##contig=<ID=" + name + ",length=" + str(len(seq)) + ">\n")
        f.write('##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant type">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos, ref, alt, kind in sorted(variants):
            f.write(name + "\t" + str(pos + 1) + "\t.\t" + ref + "\t" + alt + "\t.\t.\tTYPE=" + kind + "\n")

if __name__ == "__main__":
    fasta_path = sys.argv[1]
    out_fasta = sys.argv[2]
    out_vcf = sys.argv[3]
    random.seed(42)    # makes the "random" choices repeatable

    name, seq = read_fasta(fasta_path)
    variants = make_variants(seq, 300, 20)
    mutated = apply_variants(seq, variants)

    write_fasta(name, mutated, out_fasta)
    write_vcf(name, seq, variants, out_vcf)

    print("Variants written:", len(variants))
    print("Original length:", len(seq))
    print("Mutated length:", len(mutated))