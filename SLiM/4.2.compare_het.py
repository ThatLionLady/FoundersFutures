#!/usr/bin/env python3
"""
Compare vcftools .het output with the streaming script's summary table.

    python 4.2.compare_het.py --summary nonROH_het_summary.tsv \
                              --het "HET/noROH_indiv_A1_N0_5_*.het"

Compares the quantity step 5 consumes: vcftools (N_SITES - O(HOM)) against the
streaming script's N_HET, i.e. heterozygous sites outside ROH. For a
single-sample VCF vcftools counts only in-file polymorphic sites, so it reports
O(HOM) = 0 and N_SITES = the heterozygote count; comparing the N_SITES columns
directly would compare two different definitions. Exit status is 0 only if
every sample in both sets agrees exactly.
"""
import argparse, glob, sys


def read_het(path):
    with open(path) as fh:
        head = fh.readline().split()
        row = fh.readline().split()
    if not row:
        return None
    c = {n: i for i, n in enumerate(head)}
    return row[c["INDV"]], int(row[c["O(HOM)"]]), int(row[c["N_SITES"]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True)
    ap.add_argument("--het", required=True, help="glob of vcftools .het files")
    ap.add_argument("--max-print", type=int, default=15)
    a = ap.parse_args()

    stream = {}
    with open(a.summary) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        c = {n: i for i, n in enumerate(head)}
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            stream[f[c["Sample"]]] = (int(f[c["N_HET"]]), int(f[c["N_SITES"]]),
                                      int(f[c["O_HOM"]]))

    files = sorted(glob.glob(a.het))
    if not files:
        sys.exit("no .het files matched %r" % a.het)

    seen, bad, empty, nonzero_ohom = set(), [], 0, 0
    for p in files:
        r = read_het(p)
        if r is None:
            empty += 1
            continue
        s, o_hom, n_sites = r
        seen.add(s)
        if s not in stream:
            bad.append((s, "absent from summary", "", ""))
            continue
        # what 5.SLiM_nonROH-het-per-kb.R consumes is (N_SITES - O(HOM)):
        # the heterozygote count outside ROH
        vcf_het = n_sites - o_hom
        if o_hom:
            nonzero_ohom += 1
        if stream[s][0] != vcf_het:
            bad.append((s, "vcftools N_SITES-O(HOM)=%d" % vcf_het,
                        "stream N_HET=%d" % stream[s][0],
                        "diff %+d" % (stream[s][0] - vcf_het)))

    missing = sorted(set(stream) - seen)
    print("vcftools .het files : %d (%d empty)" % (len(files), empty))
    print("summary rows        : %d" % len(stream))
    print("compared            : %d" % len(seen))
    print("mismatches          : %d  (comparing heterozygote counts)" % len(bad))
    if nonzero_ohom:
        print("NOTE: vcftools reported a non-zero O(HOM) for %d samples, so it is"
              % nonzero_ohom)
        print("      not using the single-sample convention assumed here.")
    if missing:
        print("in summary but no .het: %d  e.g. %s" % (len(missing), missing[:5]))
    for row in bad[: a.max_print]:
        print("  " + " | ".join(x for x in row if x))
    if len(bad) > a.max_print:
        print("  ... %d more" % (len(bad) - a.max_print))
    ok = not bad and not missing and len(seen) == len(stream)
    print("IDENTICAL" if ok else "DIFFERENT")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
