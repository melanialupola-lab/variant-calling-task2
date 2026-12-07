import sys
from mutate import read_fasta

# The three files to check: original genome, mutated genome, truth VCF
orig_path, mut_path, vcf_path = sys.argv[1:4]

name, orig = read_fasta(orig_path)
mut_name, mut = read_fasta(mut_path)

# Read the truth file into a list of (position, ref, alt)
variants = []
for line in open(vcf_path):
    if line.startswith("#"):
        continue
    parts = line.strip().split("\t")
    variants.append((int(parts[1]), parts[3], parts[4]))

snps = [v for v in variants if len(v[1]) == 1 and len(v[2]) == 1]
indels = [v for v in variants if len(v[1]) != len(v[2])]

# Test 1: the right number of each kind
assert len(snps) == 300, "should be 300 SNPs"
assert len(indels) == 20, "should be 20 indels"
print("Test 1 passed: 300 SNPs and 20 indels")

# Test 2: every SNP really changes the letter
for pos, ref, alt in snps:
    assert ref != alt, "SNP does not change the letter"
print("Test 2 passed: every SNP changes the base")

# Test 3: every indel is 1 to 10 letters, and starts with the anchor letter
for pos, ref, alt in indels:
    size = abs(len(ref) - len(alt))
    assert 1 <= size <= 10, "indel size out of range"
    assert ref[0] == alt[0], "indel is missing its anchor letter"
print("Test 3 passed: all indels are 1-10 letters with an anchor")

# Test 4: the REF letters in the truth file match the ORIGINAL genome
for pos, ref, alt in variants:
    assert orig[pos - 1 : pos - 1 + len(ref)] == ref, "REF does not match original"
print("Test 4 passed: every REF matches the original genome")

# Test 5: mutated length = original length + inserted - deleted
change = sum(len(alt) - len(ref) for pos, ref, alt in variants)
assert len(mut) == len(orig) + change, "length is wrong"
print("Test 5 passed: length changed by", change, "as expected")

# Test 6: go left to right and check each ALT is in the mutated genome.
# 'shift' tracks how far earlier indels have moved the positions.
shift = 0
for pos, ref, alt in sorted(variants):
    start = pos - 1 + shift
    assert mut[start : start + len(alt)] == alt, "ALT not found in mutated genome"
    shift += len(alt) - len(ref)
print("Test 6 passed: every ALT is found in the mutated genome")

# Test 7: mutations are at least 50 letters apart
positions = sorted(v[0] for v in variants)
for a, b in zip(positions, positions[1:]):
    assert b - a >= 50, "two mutations are too close"
print("Test 7 passed: all mutations are 50+ letters apart")

print("ALL TESTS PASSED")