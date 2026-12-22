#!/usr/bin/env python3
"""
Non-ROH heterozygosity per individual, one streaming pass per cycle VCF.

Replaces the per-sample vcftools route in 4.0.SLiM_nonROH-heterozygosity.
Generated with Claude Science from original 4.0.SLiM_nonROH-heterozygosity script
to speed up computing with increased cycles.

This writes the same per-sample vcftools .het files the old route produced, with
the same names, so 5.SLiM_nonROH-het-per-kb.R needs no change:

    HET/noROH_indiv_A1_<SIM><RUN>_<CYCLE>_<SAMPLE>.het
    INDV  O(HOM)  E(HOM)  N_SITES  F

The .het columns follow vcftools' convention for a single-sample VCF, as
verified against it on duoSupp Run0 cycle 5: vcftools --het counts only sites
that are polymorphic within the file it is given, and in a one-sample VCF the
only polymorphic sites are that animal's heterozygous ones. It therefore writes
O(HOM) = 0 and N_SITES = the number of heterozygous sites. Step 5 takes
(N_SITES - O(HOM)) / non_ROH_length, so that convention yields heterozygotes
per kb outside ROH, which is the intended quantity. These files reproduce it
exactly. E(HOM) and F are NA; step 5 does not read them.

The true site totals -- sites retained outside ROH, homozygotes among them --
are in the summary TSV instead, which is the more informative record.

ROH intervals come from the PLINK .hom directly (Length > 2 Mb, the same rule
3.SLiM_FRoH.fast.R uses to write the BEDs), and the roster from .hom.indiv, so
zero-ROH individuals are included with no sites excluded.

Dependencies: bcftools on PATH, numpy. No new libraries.
"""

import argparse, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

HOM_COLS = ["FID","ID","PHE","Chr","SNP1","SNP2","Start","End","KB","NSNP",
            "DENSITY","PHOM","PHET"]
CHUNK_VARIANTS = 50_000


def read_roster(stem):
    """One row per individual, from .hom.indiv (column 2 = IID)."""
    path = stem + ".hom.indiv"
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    with open(path) as fh:
        next(fh)
        return [ln.split()[1] for ln in fh if ln.strip()]


def read_intervals(stem, min_len):
    """{sample: [(start, end), ...]} for ROH longer than min_len, merged."""
    path = stem + ".hom"
    out = {}
    with open(path) as fh:
        header = fh.readline().split()
        idx = {c: header.index(c) for c in ("IID","POS1","POS2","KB")} \
              if "IID" in header else None
        for ln in fh:
            f = ln.split()
            if not f:
                continue
            if idx is None:
                sample, start, end, kb = f[1], f[6], f[7], f[8]
            else:
                sample, start, end, kb = (f[idx["IID"]], f[idx["POS1"]],
                                          f[idx["POS2"]], f[idx["KB"]])
            if float(kb) * 1000.0 > min_len:
                out.setdefault(sample, []).append((int(start), int(end)))
    for s, iv in out.items():
        iv.sort()
        merged = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[s] = [tuple(m) for m in merged]
    return out


def bcftools_lines(vcf, fmt):
    p = subprocess.Popen(["bcftools", "query", "-f", fmt, vcf],
                         stdout=subprocess.PIPE)
    return p


def sample_order(vcf):
    r = subprocess.run(["bcftools", "query", "-l", vcf],
                       stdout=subprocess.PIPE, check=True, text=True)
    return r.stdout.split()


def positions(vcf):
    p = bcftools_lines(vcf, "%POS\n")
    pos = np.array(p.stdout.read().split(), dtype=np.int64)
    if p.wait() != 0:
        raise RuntimeError("bcftools query -f '%POS' failed on " + vcf)
    return pos


def count_cycle(vcf, samples, intervals, pos, bed_start_is_zero_based=True):
    """Per sample: sites outside its ROH, and heterozygotes among them."""
    n_var, n_s = pos.size, len(samples)

    # variant index ranges covered by each sample's ROH
    ranges = {}
    for s in samples:
        iv = intervals.get(s, [])
        if not iv:
            ranges[s] = []
            continue
        starts = np.array([a for a, _ in iv], dtype=np.int64)
        ends   = np.array([b for _, b in iv], dtype=np.int64)
        side = "right" if bed_start_is_zero_based else "left"
        i0 = np.searchsorted(pos, starts, side=side)   # first excluded variant
        i1 = np.searchsorted(pos, ends, side="right")  # one past last excluded
        raw = sorted((int(a), int(b)) for a, b in zip(i0, i1) if b > a)
        merged = []
        for a, b in raw:                 # ROH may overlap; a variant inside two
            if merged and a <= merged[-1][1]:   # of them must be counted once
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        ranges[s] = [tuple(m) for m in merged]

    bounds = sorted({0, n_var} | {b for s in samples for r in ranges[s] for b in r})
    bounds = np.array(bounds, dtype=np.int64)
    n_seg = bounds.size - 1
    seg_het  = np.zeros((n_seg, n_s), dtype=np.int64)
    seg_miss = np.zeros((n_seg, n_s), dtype=np.int64)

    stride = None
    proc = bcftools_lines(vcf, "[%GT]\n")
    buf = b""
    first = 0
    while True:
        want = (stride or 4096) * CHUNK_VARIANTS - len(buf)
        data = proc.stdout.read(max(want, 1 << 20))
        if not data and not buf:
            break
        buf += data
        if stride is None:
            nl = buf.find(b"\n")
            if nl < 0:
                continue
            stride = nl + 1
            if (stride - 1) % n_s != 0:
                raise RuntimeError(
                    "GT field width %d not divisible by %d samples -- "
                    "genotypes are not fixed width" % (stride - 1, n_s))
        nfull = len(buf) // stride
        if nfull == 0:
            if not data:
                break
            continue
        block = np.frombuffer(buf[:nfull * stride], dtype=np.uint8)
        buf = buf[nfull * stride:]
        block = block[: nfull * stride].reshape(nfull, stride)[:, :stride - 1]
        w = (stride - 1) // n_s
        block = block.reshape(nfull, n_s, w)
        a0, a1 = block[:, :, 0], block[:, :, 2]
        miss = (a0 == ord(".")) | (a1 == ord("."))
        het  = (a0 != a1) & ~miss

        last = first + nfull
        lo = np.searchsorted(bounds, first, side="right") - 1
        hi = np.searchsorted(bounds, last, side="left")
        cuts = bounds[lo + 1: hi]
        pts = np.concatenate(([0], cuts - first)).astype(np.int64)
        ids = np.arange(lo, lo + pts.size)
        np.add.at(seg_het,  ids, np.add.reduceat(het,  pts, axis=0))
        np.add.at(seg_miss, ids, np.add.reduceat(miss, pts, axis=0))
        first = last
        if not data and not buf:
            break
    if proc.wait() != 0:
        raise RuntimeError("bcftools query -f '[%GT]' failed on " + vcf)
    if first != n_var:
        raise RuntimeError("read %d genotype rows but %d positions in %s"
                           % (first, n_var, vcf))

    cum_het  = np.vstack([np.zeros(n_s, np.int64), np.cumsum(seg_het,  axis=0)])
    cum_miss = np.vstack([np.zeros(n_s, np.int64), np.cumsum(seg_miss, axis=0)])
    seg_of = {int(b): i for i, b in enumerate(bounds)}

    res = {}
    for j, s in enumerate(samples):
        in_het = in_miss = in_n = 0
        for a, b in ranges[s]:
            ia, ib = seg_of[int(a)], seg_of[int(b)]
            in_het  += cum_het[ib, j]  - cum_het[ia, j]
            in_miss += cum_miss[ib, j] - cum_miss[ia, j]
            in_n    += b - a
        tot_het  = cum_het[-1, j]
        tot_miss = cum_miss[-1, j]
        out_n    = n_var - in_n - (tot_miss - in_miss)
        out_het  = tot_het - in_het
        res[s] = (int(out_n), int(out_n - out_het), int(out_het))
    return res


def write_het(hetdir, chrom, sim, run, cycle, res):
    os.makedirs(hetdir, exist_ok=True)
    for s, (_n_sites, _o_hom, het) in res.items():
        p = os.path.join(hetdir, "noROH_indiv_%s_%s%s_%s_%s.het"
                         % (chrom, sim, run, cycle, s))
        with open(p, "w") as fh:
            # vcftools convention for a single-sample VCF: only heterozygous
            # sites are polymorphic in the file, so O(HOM) is 0 and N_SITES is
            # the heterozygote count. Step 5's (N_SITES - O(HOM)) is then the
            # number of heterozygotes outside ROH.
            fh.write("INDV\tO(HOM)\tE(HOM)\tN_SITES\tF\n")
            fh.write("%s\t0\tNA\t%d\tNA\n" % (s, het))


def do_cycle(args):
    root, chrom, sim, run, cycle, vcf, hetdir, min_len, zero_based, write = args
    stem = os.path.join(root, "ROH", "ROH_%s_%s%s_%s" % (chrom, sim, run, cycle))
    if not os.path.exists(vcf):
        return (sim, run, cycle, "missing VCF", None)
    samples = sample_order(vcf)
    roster = read_roster(stem)
    if set(roster) != set(samples):
        return (sim, run, cycle,
                "roster/VCF mismatch: %d in .hom.indiv, %d in VCF"
                % (len(roster), len(samples)), None)
    intervals = read_intervals(stem, min_len)
    pos = positions(vcf)
    res = count_cycle(vcf, samples, intervals, pos, zero_based)
    if write:
        write_het(hetdir, chrom, sim, run, cycle, res)
    return (sim, run, cycle, None, res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--chr", default="A1")
    ap.add_argument("--sims", nargs="+", default=["N","W","R","D","O"])
    ap.add_argument("--runs", nargs="+", default=[str(i) for i in range(10)])
    ap.add_argument("--cycles", nargs="+",
                    default=[str(c) for c in range(5, 105, 5)])
    ap.add_argument("--outdir", default="Output")
    ap.add_argument("--hetdir", default="HET")
    ap.add_argument("--simdir", default=None,
                    help="explicit Output subdirectory when it is not <sim>")
    ap.add_argument("--vcf-template",
                    default="{root}/{outdir}/{simdir}/Run{run}/{cycle}_SLiM_output.T.m0.vcf")
    ap.add_argument("--min-roh", type=float, default=2e6)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--one-based-bed", action="store_true",
                    help="exclude a variant at POS == Start as well")
    ap.add_argument("--no-write", action="store_true")
    ap.add_argument("--summary", default="nonROH_het_summary.tsv")
    a = ap.parse_args()

    simdirs = {}
    outroot = os.path.join(a.root, a.outdir)
    for d in sorted(os.listdir(outroot)):
        if os.path.isdir(os.path.join(outroot, d)):
            simdirs.setdefault(d[0].upper(), d)

    jobs = []
    for sim in a.sims:
        sd = a.simdir or simdirs.get(sim)
        if sd is None:
            print("no Output/ subdirectory starting with %r" % sim, file=sys.stderr)
            continue
        for run in a.runs:
            for cycle in a.cycles:
                vcf = a.vcf_template.format(root=a.root, outdir=a.outdir,
                                            simdir=sd, run=run, cycle=cycle)
                jobs.append((a.root, a.chr, sim, run, cycle, vcf,
                             os.path.join(a.root, a.hetdir), a.min_roh,
                             not a.one_based_bed, not a.no_write))

    print("%d cycle-files, %d workers" % (len(jobs), a.jobs), flush=True)
    rows, bad = [], 0

    def collect(k, result):
        nonlocal bad
        sim, run, cycle, err, res = result
        if err:
            bad += 1
            print("  %s%s cycle %s: %s" % (sim, run, cycle, err), flush=True)
            return
        for s, (n_sites, o_hom, het) in res.items():
            rows.append((s, a.chr, sim, int(run), int(cycle), n_sites, o_hom, het))
        if k % 25 == 0:
            print("  %d/%d done" % (k, len(jobs)), flush=True)

    if a.jobs == 1:
        # no pool for a single worker: keeps validation runs free of the
        # multiprocessing temp-directory teardown noise
        for k, j in enumerate(jobs, 1):
            collect(k, do_cycle(j))
    else:
        with ProcessPoolExecutor(max_workers=a.jobs) as ex:
            futs = {ex.submit(do_cycle, j): j for j in jobs}
            for k, f in enumerate(as_completed(futs), 1):
                collect(k, f.result())

    with open(os.path.join(a.root, a.summary), "w") as fh:
        fh.write("Sample\tChromosome\tSimulation\tRun\tCycle\t"
                 "N_SITES\tO_HOM\tN_HET\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print("wrote %d rows to %s (%d cycle-files failed)"
          % (len(rows), a.summary, bad))


if __name__ == "__main__":
    main()
