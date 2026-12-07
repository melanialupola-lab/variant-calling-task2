import sys

def parse_info(text):
    d = {}
    for item in text.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
    return d

def evidence(info):
    # fraction of reads supporting the variant, and mapping quality (None if unknown)
    af, mq = None, None
    try:
        if "DP4" in info:
            a, b, c, d = [int(x) for x in info["DP4"].split(",")]
            if a + b + c + d > 0:
                af = (c + d) / (a + b + c + d)
        elif "AO" in info and "DP" in info:
            af = int(info["AO"].split(",")[0]) / int(info["DP"])
        if "MQ" in info:
            mq = float(info["MQ"])
        elif "MQM" in info:
            mq = float(info["MQM"].split(",")[0])
    except (ValueError, ZeroDivisionError):
        pass
    return af, mq

def read_vcf(path):
    out = {}
    for line in open(path):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        chrom, pos, ref, alt = p[0], int(p[1]), p[3], p[4]
        qual = 0.0 if p[5] == "." else float(p[5])
        af, mq = evidence(parse_info(p[7]))
        value = (qual, af, mq)
        if len(ref) == len(alt) and len(ref) > 1:
            # a multi-base change: split it into single-base SNPs
            for i in range(len(ref)):
                if ref[i] != alt[i]:
                    out[(chrom, pos + i, ref[i], alt[i])] = value
        else:
            out[(chrom, pos, ref, alt)] = value
    return out

if __name__ == "__main__":
    bcf_path, snippy_path, out_path = sys.argv[1:4]
    bcf = read_vcf(bcf_path)
    snippy = read_vcf(snippy_path)
    keys = sorted(set(bcf) | set(snippy))
    both = 0
    with open(out_path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write('##INFO=<ID=CALLERS,Number=.,Type=String,Description="Callers that found this variant">\n')
        f.write('##INFO=<ID=NCALLERS,Number=1,Type=Integer,Description="Number of callers that found it">\n')
        f.write('##INFO=<ID=AF,Number=1,Type=Float,Description="Fraction of reads supporting the variant (0.5 if unknown)">\n')
        f.write('##INFO=<ID=MQ,Number=1,Type=Float,Description="Mapping quality of supporting reads (30 if unknown)">\n')
        f.write('##INFO=<ID=TRUST,Number=1,Type=Float,Description="Trust score from 0 to 1">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for key in keys:
            callers, entries = [], []
            if key in bcf:
                callers.append("bcftools"); entries.append(bcf[key])
            if key in snippy:
                callers.append("snippy"); entries.append(snippy[key])
            if len(callers) == 2:
                both += 1
            qual = max(e[0] for e in entries)
            afs = [e[1] for e in entries if e[1] is not None]
            mqs = [e[2] for e in entries if e[2] is not None]
            af = min(1.0, sum(afs) / len(afs)) if afs else 0.5
            mq = sum(mqs) / len(mqs) if mqs else 30.0
            trust = (0.4 * len(callers) / 2
                     + 0.2 * min(1.0, qual / 200)
                     + 0.2 * af
                     + 0.2 * min(1.0, mq / 60))
            chrom, pos, ref, alt = key
            info = ("CALLERS=" + ",".join(callers) + ";NCALLERS=" + str(len(callers))
                    + ";AF=" + format(af, ".3f") + ";MQ=" + format(mq, ".1f")
                    + ";TRUST=" + format(trust, ".3f"))
            f.write(chrom + "\t" + str(pos) + "\t.\t" + ref + "\t" + alt + "\t" + str(qual) + "\t.\t" + info + "\n")
    print("bcftools:", len(bcf), "snippy:", len(snippy))
    print("found by both:", both, "union:", len(keys))