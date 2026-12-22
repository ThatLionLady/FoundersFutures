# How To for 4.1.SLiM_nonROH-het-stream.py & 4.2.compare_het.py
# This does the same as 4.0.SLiM_nonROH-heterozygosity.singleCHR.sh but FASTER! 

# test small population run
python Working-Scripts/4.1.SLiM_nonROH-het-stream.py --root . --sims D --runs 0 --cycles 5 --jobs 1 --no-write --summary check_D0_5.tsv
python Working-Scripts/4.2.compare_het.py --summary check_D0_5.tsv --het "HET/noROH_indiv_A1_D0_5_*.het"

# test large population run
python Working-Scripts/4.1.SLiM_nonROH-het-stream.py --root . --sims D --runs 0 --cycles 100 --jobs 1 --no-write --summary check_D0_100.tsv
python Working-Scripts/4.2.compare_het.py --summary check_D0_100.tsv --het "HET/noROH_indiv_A1_D0_100_*.het"

# vcftools reference, now redundant
rm -f HET/noROH_indiv_A1_D0_5_*.het HET/noROH_indiv_A1_D0_100_*.het   

# full run
python Working-Scripts/4.1.SLiM_nonROH-het-stream.py --root . --jobs 12 
