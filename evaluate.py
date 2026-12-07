import sys

def read_vcf(path):
    # Return a set of (position, ref, alt) for every variant in the file
    found = set()
    for line in open(path):
        if line.startswith("#"):
            continue
        parts = line.strip().split("\t")
        pos = int(parts[1])
        ref = parts[3]
        alt = parts[4]
        found.add((pos, ref, alt))
    return found

def kind(variant):
    # A SNP has one letter in REF and one in ALT. Everything else is an indel.
    pos, ref, alt = variant
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    return "INDEL"

def report(label, truth, calls):
    tp = len(truth & calls)    # in both
    fp = len(calls - truth)    # called, but not planted
    fn = len(truth - calls)    # planted, but not called
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0
    print(label, "TP:", tp, "FP:", fp, "FN:", fn,
          "Precision:", round(precision, 4), "Recall:", round(recall, 4))

if __name__ == "__main__":
    truth_path = sys.argv[1]
    calls_path = sys.argv[2]
    truth = read_vcf(truth_path)
    calls = read_vcf(calls_path)

    report("ALL  ", truth, calls)
    report("SNPs ", {v for v in truth if kind(v) == "SNP"},
                    {v for v in calls if kind(v) == "SNP"})
    report("INDEL", {v for v in truth if kind(v) == "INDEL"},
                    {v for v in calls if kind(v) == "INDEL"})