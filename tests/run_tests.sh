#!/usr/bin/env bash
# run_tests.sh -- golden-file regression suite for divstats
#
#   ./tests/run_tests.sh              run every case
#   ./tests/run_tests.sh sites-basic  run named case(s)
#   ./tests/run_tests.sh --list       list case names
#   ./tests/run_tests.sh --regen      overwrite the goldens from the current binary
#   ./tests/run_tests.sh --bin PATH   test a specific binary (default src/divstats)
#   ./tests/run_tests.sh --keep       keep the scratch directory and print its path
#
# Numeric tables are compared COLUMN BY COLUMN: the header must match exactly,
# integer-looking columns must match exactly, floats must agree to DEFAULT_RTOL.
# A hash would tell you that something moved but never which statistic.
#
# Fixtures are derived at run time from tests/data/core.vcf.gz -- a 400-site
# excerpt of test/test.small.vcf, the only input committed to the repo. Cases
# needing the large unversioned files under test/ are skipped when absent.

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
BIN="$ROOT/src/divstats"
EXPECTED="$HERE/expected"
CORE="$HERE/data/core.vcf.gz"
FIXTURE="$HERE/data/fixture.vcf.gz"
POPMAP="$HERE/data/pops.tsv"
DEFAULT_RTOL="1e-6"
REGEN=0
KEEP=0
LIST=0
SELECT=()

while [ $# -gt 0 ]; do
  case "$1" in
    --regen) REGEN=1 ;;
    --keep)  KEEP=1 ;;
    --list)  LIST=1 ;;
    --bin)   shift; BIN="$1" ;;
    --rtol)  shift; DEFAULT_RTOL="$1" ;;
    -h|--help) sed -n '2,20p' "$BASH_SOURCE"; exit 0 ;;
    -*) echo "unknown option: $1" >&2; exit 2 ;;
    *)  SELECT+=("$1") ;;
  esac
  shift
done

# ---------------------------------------------------------------- portability
hash_file() { if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | cut -d' ' -f1
              else md5 -q "$1"; fi; }
GZCAT="gzip -dc"

PASS=0; FAIL=0; SKIP=0
FAILED_CASES=()

# ------------------------------------------------------------------ scratch
# mktemp can fail -- e.g. TMPDIR set to a relative or nonexistent path -- and a
# bare "rm -rf $SCRATCH" in the exit trap then targets whatever the variable
# expanded to. Validate before anything is registered for deletion, and have
# cleanup refuse any path that is not a scratch directory of ours.
SCRATCH="$(mktemp -d "${TMPDIR:-/tmp}/divstats-tests.XXXXXX" 2>/dev/null)" || SCRATCH=""
if [ -z "$SCRATCH" ] || [ ! -d "$SCRATCH" ]; then
  echo "error: could not create a scratch directory (TMPDIR='${TMPDIR:-unset}')" >&2
  exit 2
fi
SCRATCH="$(cd "$SCRATCH" && pwd -P)"
case "$SCRATCH" in
  */divstats-tests.??????) : ;;
  *) echo "error: unexpected scratch path '$SCRATCH'; refusing to run" >&2; exit 2 ;;
esac

cleanup() {
  case "${SCRATCH:-}" in
    */divstats-tests.??????) : ;;
    *) return 0 ;;                      #never remove anything else
  esac
  [ -d "$SCRATCH" ] || return 0
  if [ "$KEEP" = 1 ]; then
    echo "scratch kept: $SCRATCH"
  else
    rm -rf -- "$SCRATCH"
  fi
}
trap cleanup EXIT

# ------------------------------------------------------------ fixture build
# All transforms are deterministic -- no RNG -- so the goldens are stable.
build_fixtures() {
  $GZCAT "$CORE" > "$SCRATCH/core.vcf"

  # missing-data fixture: on every 3rd variant, blank every 7th sample.
  # Exercises the SFS subsampling path, which no shipped input covers with a
  # small enough file to keep the suite fast.
  awk 'BEGIN{OFS="\t"}
       /^#/ {print; next}
       {v++
        if (v%3==0) for (i=10;i<=NF;i++) if ((i-9)%7==0) $i="./."
        print}' "$SCRATCH/core.vcf" > "$SCRATCH/missing.vcf"

  # hemizygous fixture: keep the first allele of each genotype (cf. --hemi)
  awk 'BEGIN{OFS="\t"}
       /^#/ {print; next}
       {for (i=10;i<=NF;i++) $i=substr($i,1,1); print}' "$SCRATCH/core.vcf" \
       > "$SCRATCH/hemi.vcf"

  # 4-column map: <chr> <locusID> <genetic pos> <physical pos>.
  # Genetic position is a nominal 1 cM/Mb. Only --ehh-cm reads it; --ehh places
  # its subwindows by physical position whether or not a map is loaded.
  awk '!/^#/ {printf "%s\tsnp%d\t%.6f\t%d\n", $1, ++n, $2/1000000.0, $2}' \
      "$SCRATCH/core.vcf" > "$SCRATCH/core.map"

  # tests/data/covtail.vcf.gz is COMMITTED, not generated here. It used to be
  # built at run time by an awk program using srand(23)/rand(), and awk's rand()
  # is implementation-defined: the same program and seed produce a different
  # file under BWK awk (macOS), gawk, and mawk (the default awk on Ubuntu, and
  # so on the CI runners). The goldens were captured under BWK awk, and the two
  # covtail cases failed on Linux with a different resolved sample size -- and a
  # different set of output COLUMNS, since nSNPsUsed appears only when a site is
  # actually excluded. Every other fixture here is either committed or derived
  # deterministically from committed data; this one was the exception.
  #
  # What the file contains, which is what the two cases depend on: 2000 sites,
  # 8 samples, 3% missing genotypes except at four sites that are ~75%
  # uncalled. That gives a minimum per-site n of 4 and a 99.9% target of 6,
  # with 2 sites below it -- so the file is large enough for the quantile rule
  # to differ from "the n every site can reach". The 400-site fixtures cannot
  # exercise that: 0.1% of 400 rounds to index 0.

  # Same SNPs with a recombination hotspot: 1 cM/Mb outside [80kb,120kb] and
  # 20 cM/Mb inside. A fixed GENETIC width therefore covers far fewer base
  # pairs in the hotspot than the linear map does, which is the whole reason
  # --ehh-cm exists. Against core.map the two placements agree.
  awk '!/^#/ {p=$2; n++
         if (p<=80000)       g = p/1000000.0
         else if (p<=120000) g = 80000/1000000.0 + 20*(p-80000)/1000000.0
         else                g = 80000/1000000.0 + 0.8 + (p-120000)/1000000.0
         printf "%s\tsnp%d\t%.6f\t%d\n", $1, n, g, p}' \
      "$SCRATCH/core.vcf" > "$SCRATCH/hotspot.map"

  # TPED + map, to cover the --tped reader at all.
  # Note the encoding difference: the VCF reader takes "." for a missing
  # allele, the TPED reader requires "-9" (TPED_MISSING). Neither is
  # documented in --help.
  awk '!/^#/ {printf "%s\tsnp%d\t%.6f\t%d", $1, ++n, $2/1000000.0, $2
              for (i=10;i<=NF;i++) {
                 split($i, g, /[|\/]/)
                 a = (g[1]=="." ? "-9" : g[1]); b = (g[2]=="." ? "-9" : g[2])
                 printf "\t%s\t%s", a, b }
              printf "\n"}' "$SCRATCH/core.vcf" > "$SCRATCH/core.tped"

  gzip -c "$SCRATCH/missing.vcf" > "$SCRATCH/missing.vcf.gz"

  # missing.vcf with the 50th site uncalled in every sample. One site of 400
  # observed in no haplotype is enough to send the default target to n = 0,
  # which divstats must refuse rather than run (see the reject-default-n0 case).
  awk 'BEGIN{OFS="\t"} /^#/ {print; next}
       {v++; if (v==50) for (i=10;i<=NF;i++) $i="./."; print}' \
      "$SCRATCH/missing.vcf" | gzip -c > "$SCRATCH/onegap.vcf.gz"
  gzip -c "$SCRATCH/hemi.vcf"    > "$SCRATCH/hemi.vcf.gz"

  # Malformed inputs, for the reject cases. Both used to be accepted silently
  # and produce wrong windows.
  #   multichr : the second half of the records relabelled to another contig
  #              already declared in the header
  #   unsorted : the same records in reverse position order
  awk 'BEGIN{OFS="\t"} /^#/{print; next}
       {n++; if (n > 200) $1="chr10"; print}' "$SCRATCH/core.vcf" \
     | gzip -c > "$SCRATCH/multichr.vcf.gz"
  # The same SNPs shifted to start at 100 Mb. --bp windows used to start at
  # coordinate 0 whatever the data, so this emitted ~100,000 rows with no
  # SNPs in them before the first informative window. core.vcf.gz itself
  # starts at position 383, where the very first window already has data, so
  # nothing in the suite reached this path.
  awk 'BEGIN{OFS="\t"} /^#/{print; next} {$2=$2+100000000; print}' "$SCRATCH/core.vcf" \
     | gzip -c > "$SCRATCH/faroffset.vcf.gz"

  # Every SNP placed exactly on a --winsize 1000 window END (999, 1999, ...).
  # The inclusive-boundary walk used to stop ON such a SNP and then decrement
  # past it, so every window reported zero SNPs and the whole file was lost.
  awk 'BEGIN{OFS="\t"} /^#/{print; next}
       {n++; $2 = 1000*(n-1) + 999; print}' "$SCRATCH/core.vcf" \
     | gzip -c > "$SCRATCH/onboundary.vcf.gz"

  awk '/^#/{print; next} {rec[++n]=$0}
       END{for(i=n;i>=1;i--) print rec[i]}' "$SCRATCH/core.vcf" \
     | gzip -c > "$SCRATCH/unsorted.vcf.gz"

  # Per-population subsets of tests/data/fixture.vcf.gz, one VCF per population
  # in tests/data/pops.tsv (sample<TAB>population). Every record is kept; only
  # the sample columns of that population stay, in VCF order.
  $GZCAT "$FIXTURE" > "$SCRATCH/fixture.vcf"
  for pop in P1 P2 P3; do
    awk -v pop="$pop" 'BEGIN{FS=OFS="\t"}
         NR==FNR {p[$1]=$2; next}
         /^##/ {print; next}
         /^#CHROM/ {for (i=10;i<=NF;i++) keep[i]=(p[$i]==pop)}
         {line=$1; for (i=2;i<=9;i++) line=line OFS $i
          for (i=10;i<=NF;i++) if (keep[i]) line=line OFS $i
          print line}' "$POPMAP" "$SCRATCH/fixture.vcf" > "$SCRATCH/fixture_$pop.vcf"
  done

  # Population maps for the 2.2.0 cases, all derived from tests/data/pops.tsv.
  # CRLF line endings, a blank line, a whitespace-only line and no final newline.
  awk '{if (NR>1) printf "\r\n"; if (NR==4) printf "\r\n  \t \r\n"; printf "  %s \t %s", $1, $2}' \
      "$POPMAP" > "$SCRATCH/pops_crlf.tsv"
  printf 'P1_1\tP1\nP1_2\n'                          > "$SCRATCH/pops_fields.tsv"
  printf 'P1_1\tP1\nP1_2\tP:x\n'                     > "$SCRATCH/pops_colon.tsv"
  printf 'P1_1\tP1\n\nP1_2\tP,1\n'                   > "$SCRATCH/pops_comma.tsv"
  printf 'P1_1\tP1\nP1_2\tP=1\n'                     > "$SCRATCH/pops_equals.tsv"
  printf 'P1_1\tP1\nP1_2\tP1\nP1_1\tP2\n'            > "$SCRATCH/pops_dup.tsv"
  printf '\n  \n'                                    > "$SCRATCH/pops_empty.tsv"
  printf 'nobody\tPZ\nP1_1\tP1\nP1_2\tP1\n'          > "$SCRATCH/pops_nosample.tsv"
  # the samples of core.bcf in two populations, alternating (for bcf-popmap)
  awk '/^#CHROM/ {for (i=10;i<=NF;i++) printf "%s\tB%d\n", $i, (i%2)+1; exit}' \
      "$SCRATCH/core.vcf" > "$SCRATCH/core_pops.tsv"
  # existing write-only output files (mode 0200) for reject-keep-writeonly and
  # toy-map-writeonly; run_one makes them readable again after the run
  printf 'kept\n' > "$SCRATCH/reject-keep-writeonly.divstats.out"
  printf 'stale\n' > "$SCRATCH/toy-map-writeonly.divstats.out"
  chmod 200 "$SCRATCH/reject-keep-writeonly.divstats.out" "$SCRATCH/toy-map-writeonly.divstats.out"
  # a label error on a line whose sample is not in the VCF is still an error
  printf 'P1_1\tP1\nghost\tPX:\n'                    > "$SCRATCH/pops_ghost_colon.tsv"

  # The toy with its first record moved to position 0.
  awk 'BEGIN{OFS="\t"} /^#/{print; next} {if (++n==1) $2=0; print}' "$HERE/data/toy.vcf" > "$SCRATCH/toy_pos0.vcf"

  # Where an output file should go, a directory instead: the file cannot be
  # created. Each name is that of the reject case that uses it.
  mkdir -p "$SCRATCH/reject-out-main.divstats.out" \
           "$SCRATCH/reject-out-sites.sites.out" \
           "$SCRATCH/reject-out-populations.populations.out" \
           "$SCRATCH/reject-out-sites-nomap.sites.out"
}

# --------------------------------------------------------------- comparators
# compare_table <expected.tsv.gz> <actual.tsv> <rtol> [tol_col_regex] [max_frac] [abs_floor]
# A float cell also matches when it is within abs_floor (default 0: none) of the
# golden; only the comparisons of <out>.pairwise.out set one (1e-12), because a
# pairwise value that is an exact zero can come out as 1e-17 with another order
# of summation.
# Splits on any whitespace so it works both before and after the header
# delimiter fix (the header used to be space-joined while rows were tabs).
compare_table() {
  local exp="$1" act="$2" rtol="${3:-$DEFAULT_RTOL}" tolcol="${4:-}" maxfrac="${5:-0}" afloor="${6:-0}"
  $GZCAT "$exp" > "$SCRATCH/.exp" 2>/dev/null || { echo "    no golden: $exp"; return 1; }
  awk -v rtol="$rtol" -v tolcol="$tolcol" -v maxfrac="$maxfrac" -v afloor="$afloor" '
    function abs(x){ return x<0 ? -x : x }
    function isnum(s){ return s ~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/ }
    function isint(s){ return s ~ /^[+-]?[0-9]+$/ }
    # nan/inf must be handled EXPLICITLY, before any use of == or <, and the
    # comparison must be forced to strings. awk parses "nan" with strtod and
    # then compares numerically through a three-way (a<b ? -1 : a>b ? 1 : 0);
    # both tests are false for NaN, so "nan" compares EQUAL to every number.
    # Without this the suite silently passes a build that emits nan for every
    # statistic -- which is exactly what a cohort past the nCk overflow
    # threshold produces, and exactly what the log-space weights fix.
    function nonfinite(s){ return tolower(s) ~ /^[+-]?(nan|inf|infinity)$/ }
    NR==FNR {
      n=split($0, f, /[ \t]+/); erows++
      for (i=1;i<=n;i++) E[erows,i]=f[i]
      ecols[erows]=n
      next
    }
    {
      n=split($0, f, /[ \t]+/); arows++
      if (arows==1) {                                  # header: exact, in order
        if (n!=ecols[1]) { printf "    header: %d fields, golden has %d\n", n, ecols[1]; bad=1 }
        for (i=1;i<=n && i<=ecols[1];i++) {
          name[i]=f[i]
          if (f[i]!=E[1,i]) { printf "    header field %d: %s, golden %s\n", i, f[i], E[1,i]; bad=1 }
        }
        next
      }
      if (arows>erows) { extra++; next }
      for (i=1;i<=n;i++) {
        a=f[i]; e=E[arows,i]
        if (nonfinite(a) || nonfinite(e)) {
          # identical tokens (nan vs nan) match; anything else is a difference
          if (("" a) != ("" e)) { diff[i]++; md[i]=-1 }
          continue
        }
        if (("" a) == ("" e)) continue
        if (isnum(a) && isnum(e)) {
          if (isint(a) && isint(e)) { diff[i]++; if (1>md[i]) md[i]=1; continue }
          if (abs(a-e) <= afloor) continue
          d = abs(a-e) / (abs(e)>1e-300 ? abs(e) : 1)
          if (d > rtol) { diff[i]++; if (d>md[i]) md[i]=d }
        } else { diff[i]++; md[i]=-1 }
      }
    }
    END {
      if (arows!=erows) { printf "    row count: %d, golden has %d\n", arows-0, erows-0; bad=1 }
      ndata = (erows>1 ? erows-1 : 1)
      for (i in diff) {
        frac = diff[i]/ndata
        tolerated = (tolcol!="" && name[i] ~ tolcol && frac <= maxfrac+1e-12)
        if (md[i] < 0)
          printf "    column %-14s %4d/%d rows differ, non-numeric (nan/inf or text)%s\n",
                 name[i], diff[i], ndata, (tolerated ? "  [tolerated]" : "")
        else
          printf "    column %-14s %4d/%d rows differ, max rel dev %.3g%s\n",
                 name[i], diff[i], ndata, md[i], (tolerated ? "  [tolerated]" : "")
        if (!tolerated) bad=1
      }
      exit (bad ? 1 : 0)
    }
  ' "$SCRATCH/.exp" "$act"
}

compare_hash() {
  local exp="$1" act="$2"
  local want have
  want="$(cat "$exp" 2>/dev/null)" || { echo "    no golden: $exp"; return 1; }
  have="$(hash_file "$act")"
  [ "$want" = "$have" ] && return 0
  echo "    hash $have, golden $want"
  return 1
}

# ------------------------------------------------------------------ case run
# run_case <name> <output-kind> <golden-basename> -- <divstats args...>
# output-kind: table | stdout | smoke:<expected-row-count>
declare -a CASE_NAMES=()
declare -a CASE_KIND=()
declare -a CASE_ARGS=()
declare -a CASE_TOLCOL=()
declare -a CASE_MAXFRAC=()

define_case() {           # define_case <name> <kind> [tolcol] [maxfrac] -- args...
  local name="$1" kind="$2"; shift 2
  local tolcol="" maxfrac=0
  if [ "${1:-}" != "--" ]; then tolcol="$1"; maxfrac="$2"; shift 2; fi
  shift                   # the --
  CASE_NAMES+=("$name"); CASE_KIND+=("$kind")
  CASE_TOLCOL+=("$tolcol"); CASE_MAXFRAC+=("$maxfrac")
  #each argument is shell-quoted, so run_one gets back exactly the words given
  #(a path with a space stays one word)
  if [ $# -gt 0 ]; then CASE_ARGS+=("$(printf '%q ' "$@")"); else CASE_ARGS+=(""); fi
}

# ============================== CASE LIST ==================================
# Covers: both window units (--sites/--bp), tiling and sliding windows, every
# statistic, all three missing-data modes, partitions in both window units,
# both EHH map sources, both input formats, --hemi, the SweepFinder export,
# and thread invariance.
C="$SCRATCH/core.vcf"
M="$SCRATCH/missing.vcf.gz"
H="$SCRATCH/hemi.vcf.gz"

# Hand-computable fixture: 4 diploid samples, 6 sites, one missing genotype at
# site 4, so the window's target sample size is H = 6 while five sites carry
# n = 8. The hypergeometric projection is small enough to evaluate exactly:
#
#   projected SFS  0.5, 1.714286, 1.071429, 2.071429, 0.535714, 0.107143, 0
#   pi = 2.707143   S = 5.5   Tajima's D = 1.322279 (at S = 5.5: 0.701735)
#
# Before the population-size fix divstats reported pi = 2.6, matching a
# projection from n+1 chromosomes. This case is the arithmetic check on the
# subsampler; the numbers above are independent of the implementation.
define_case subsample-toy     table -- --vcf "$HERE/data/subsample-toy.vcf.gz" --sites --winsize 6 --winstep 6 --pi --s --d
# 1200 haplotypes, 5% missing. The old weights formed each binomial
# coefficient separately, and it is the PRODUCT nCk(i,j)*nCk(n-i,H-j) that
# overflows first -- two mid-range coefficients near C(600,300) ~ 1e179
# multiply to inf long before C(n,H) itself is large. inf/inf is nan, so every
# SFS statistic came back nan on this fixture.
#
# Measured with the pre-fix build (pi for a single 20-site window):
#     1040 haplotypes,  1% missing -> nan
#     1040 haplotypes,  5% missing -> 4.96285
#     1040 haplotypes, 10% missing -> 4.94862
#     1200 haplotypes,  1% missing -> nan
#     1200 haplotypes,  5% missing -> nan
# So the trigger is NOT monotone in the missing-data rate: what matters is
# where H (the per-window minimum sample size) lands relative to the per-site
# sample sizes, which decides how close j and H-j get to the middle of their
# ranges. This fixture was chosen empirically, not derived.
#
# Threshold is platform-dependent -- with 80-bit long double it is far higher
# -- so on x86-64 this case guards the arithmetic without necessarily
# reproducing the original failure.
define_case large-n-subsample table -- --vcf "$HERE/data/large-n.vcf.gz" --sites --winsize 20 --winstep 20 --pi --s --d --h
# Tajima's D with no segregating sites in the window: 119 of the 200 windows
# here have S = 0, where the numerator and the variance estimate are both 0.
# This pins the result at the na-string rather than 0, inf, or whatever
# 0.0/0.0 happens to produce. Also exercises --na-string itself.
define_case tinywin-undef    table -- --vcf "$C" --sites --winsize 2 --winstep 2 --pi --s --d --h
define_case na-string-NA     table -- --vcf "$C" --sites --winsize 10 --winstep 10 --pik 4 --na-string NA
# Tajima's D in windows holding LESS THAN ONE expected segregating site.
# Subsampling makes S fractional, so 0 < S < 1 is reachable -- an integer
# count cannot produce it -- and D is attenuated there by about sqrt(S)
# rather than merely noisy. Eight of these 80 windows are in that regime;
# D is the na-string in exactly those, while S, pi and H are still reported
# so the windows stay distinguishable from empty ones. Fails against any
# build that emits the attenuated value.
define_case subone-s          table -- --vcf "$C" --sites --winsize 5 --winstep 5 --pi --s --d --h
define_case sites-basic       table -- --vcf "$C" --sites --winsize 100 --winstep 100 --pi --s --d --h
# Same arguments as sites-basic against the same variants stored as BCF, and
# it shares sites-basic's golden -- so it asserts that the binary format gives
# identical statistics to the text one, not merely that BCF parses.
define_case bcf-basic         table -- --vcf "$HERE/data/core.bcf" --sites --winsize 100 --winstep 100 --pi --s --d --h
define_case sites-pi-only     table -- --vcf "$C" --sites --winsize 100 --winstep 100 --pi
define_case sites-sliding     table -- --vcf "$C" --sites --winsize 100 --winstep 25  --pi --s --d --h
# SNPs sitting exactly on a window end -- see build_fixtures. Against the
# previous build every window here reports 0 SNPs and the statistics are all
# undefined; the boundary is inclusive at both ends, as findInclusiveSNPIndicies
# is named for.
define_case bp-far-offset     table -- --vcf "$SCRATCH/faroffset.vcf.gz" --bp --winsize 10000 --winstep 1000 --pi --s
define_case bp-on-boundary   table -- --vcf "$SCRATCH/onboundary.vcf.gz" --bp --winsize 1000 --winstep 1000 --pi --s --d --h
define_case bp-basic          table -- --vcf "$C" --bp --winsize 200000 --winstep 200000 --pi --s --d --h
define_case bp-sliding        table -- --vcf "$C" --bp --winsize 200000 --winstep 50000 --pi --s
define_case missing-default   table -- --vcf "$M" --sites --winsize 100 --winstep 100 --pi --s --d --h
define_case missing-nosub     table -- --vcf "$M" --sites --winsize 100 --winstep 100 --pi --s --d --h --no-sfs-sub
# --const-n-sub is a no-op from 2.0.0: a constant n across windows is the
# default. Sharing missing-default's golden is the assertion -- if the flag
# ever starts doing something again, this fails.
define_case missing-constn    table -- --vcf "$M" --sites --winsize 100 --winstep 100 --pi --s --d --h --const-n-sub
# The pre-2.0.0 sampling: each window projected to its own minimum, so nhaps
# varies between windows and the statistics are not comparable across them.
# The 99.9% default on a file big enough for it to matter: the two worst sites
# are excluded rather than dragging every window down to the n they can reach.
# covtail-strict asks for n = 4, the exclude-nothing target this file reports,
# and must differ: lower n, no site dropped, and no nSNPsUsed column at all
# since nothing can be excluded at that target.
define_case covtail-default   table -- --vcf "$HERE/data/covtail.vcf.gz" --sites --winsize 200 --winstep 200 --pi --s --d --h
define_case covtail-strict    table -- --vcf "$HERE/data/covtail.vcf.gz" --sites --winsize 200 --winstep 200 --pi --s --d --h --target-n 4
define_case window-n-sub      table -- --vcf "$M" --sites --winsize 100 --winstep 100 --pi --s --d --h --window-n-sub
# An explicit target above the global minimum. Sites too sparse to reach it are
# excluded, which is what nSNPsUsed reports -- a column that appears only here.
define_case target-n          table -- --vcf "$M" --sites --winsize 100 --winstep 100 --pi --s --d --h --target-n 14
# A target equal to the full sample size (16 haplotypes here). Every site with
# a missing genotype must be excluded, not added with its missing alleles
# counted as ancestral, which 2.0.0 did whenever the target equalled nhaps.
define_case target-n-full     table -- --vcf "$M" --sites --winsize 100 --winstep 100 --pi --s --d --h --target-n 16
# pi, S and H in target-n and covtail-default are rescaled by nSNPs/nSNPsUsed;
# D is computed from the raw sums and matches the pre-rescaling goldens. The
# partition columns get the same rescaling from their own usable-site counts.
define_case partition-target-n table -- --vcf "$M" --sites --winsize 100 --winstep 100 --partition 25 50 25 --pi --s --d --h --target-n 14
# A default target below 2 used to fall silently into --window-n-sub mode and
# report pi, D and H as nan and S as 0 in nearly every window. Now refused,
# as is an explicit --target-n below 2.
define_case reject-default-n0 reject "default sample size resolves to n = 0" 0 -- --vcf "$SCRATCH/onegap.vcf.gz" --sites --winsize 100 --winstep 100 --pi --s
define_case reject-target-n1  reject "target-n must be at least 2"           0 -- --vcf "$M" --sites --winsize 100 --winstep 100 --pi --target-n 1
# --window-n-sub on the same file: the first window's minimum n is 0, and every
# spectrum statistic there, S included, must be nan rather than 0.
define_case window-n-sub-gap  table -- --vcf "$SCRATCH/onegap.vcf.gz" --sites --winsize 100 --winstep 100 --pi --s --d --h --window-n-sub
# Statistics that do not use the spectrum are not refused on a sparse file.
define_case onegap-ehh        table -- --vcf "$SCRATCH/onegap.vcf.gz" --sites --winsize 100 --winstep 100 --ehh 20 --pmap
define_case ehh-pmap          table -- --vcf "$C" --sites --winsize 100 --winstep 100 --ehh 20 50 --pmap
define_case ehh-mapfile       table -- --vcf "$C" --sites --winsize 100 --winstep 100 --ehh 20 50 --map "$SCRATCH/core.map"
# EHH subwindows placed by genetic distance. The two cases run the SAME cM
# width over the SAME SNPs, differing only in the map: core.map is linear at
# 1 cM/Mb, hotspot.map is 20x that between 80kb and 120kb. Windows outside the
# hotspot must agree between them and the hotspot window must not -- which is
# what makes the genetic map load-bearing rather than parsed and ignored.
define_case ehhcm-linear      table -- --vcf "$C" --bp --winsize 40000 --winstep 40000 --ehh-cm 0.02 --map "$SCRATCH/core.map"
define_case ehhcm-hotspot     table -- --vcf "$C" --bp --winsize 40000 --winstep 40000 --ehh-cm 0.02 --map "$SCRATCH/hotspot.map"
# --ehh no longer requires a map at all; this must equal ehh-pmap exactly.
define_case ehh-nomap         table -- --vcf "$C" --sites --winsize 100 --winstep 100 --ehh 20 50
define_case ehhk              table -- --vcf "$C" --sites --winsize 100 --winstep 100 --ehh 20 50 --ehhk 2 4 --pmap
define_case pik               table -- --vcf "$C" --sites --winsize 50  --winstep 50  --pik 2
# These two reach the pi_k2 path that used to read past the end of
# hfs->sortedCount (review finding B2). The over-read needs
# distinct-counts < k <= distinct-haplotypes, which is the small-window /
# moderate-k regime -- a large k on a wide window breaks out on the first
# iteration and never overflows. Confirmed with ASan on the pre-fix build.
define_case pik-narrow-window table -- --vcf "$C" --sites --winsize 10  --winstep 10  --pik 4
define_case pik-multi-k       table -- --vcf "$C" --sites --winsize 50  --winstep 50  --pik 2 3 4 5 6 7 8
# The three cases above only ever reach the tie-averaging branch with t=2,
# m=1 -- the trivial tie, where one haplotype is drawn from a class of two.
# Confirmed by instrumenting the branch with a counter. These two reach
# t=4, m=2 and t=4, m=3, which is where the closed form's third term
# (tied x tied pairs, coefficient m(m-1)/(t(t-1))) is actually nonzero.
# Without them the closed form's interesting case would be uncovered.
define_case pik-tie-m2        table -- --vcf "$C" --sites --winsize 200 --winstep 200 --pik 2
define_case pik-tie-m3        table -- --vcf "$C" --sites --winsize 200 --winstep 200 --pik 3
define_case partition-sites   table -- --vcf "$C" --sites --winsize 100 --winstep 100 --partition 25 50 25 --pi --s --d
# --ehh-part was unreachable before the validation order was fixed (B7):
# it was tested against DO_PARTITION before --partition had been parsed.
define_case ehh-part          table -- --vcf "$C" --sites --winsize 100 --winstep 100 --partition 25 50 25 --ehh 20 --ehh-part --pi --pmap
define_case partition-bp      table -- --vcf "$C" --bp --winsize 200000 --winstep 200000 --partition 50000 100000 50000 --pi --s
define_case tped-basic        table -- --tped "$SCRATCH/core.tped" --sites --winsize 100 --winstep 100 --pi --s --d --h
define_case hemi              table -- --vcf "$H" --hemi --sites --winsize 100 --winstep 100 --pi --s --d --h
# --sweepfinder writes <out>.sweepfinder.out, and n is the number of
# haplotypes observed AT EACH SITE. Run on the file with missing genotypes so
# that n actually varies: against a build that writes the full sample size at
# every site, every row of the n column differs.
define_case sweepfinder       sweep -- --vcf "$M" --sites --winsize 100 --winstep 100 --sweepfinder
# Thread invariance: compared against the SINGLE-THREADED sites-basic golden,
# so this asserts a property (results independent of --threads), not just
# self-consistency.
# Reject cases: the argument after the kind is a regex the diagnostic must
# match. Both of these inputs used to be accepted silently -- the
# multi-chromosome file was merged into one coordinate space and labelled with
# the last chromosome seen, and the unsorted file produced windows containing
# a subset of the sites with -999 statistics in the first one.
# The command-line surface. A bare invocation used to print four validation
# errors instead of the usage, and --help exited 1 because param_t signalled
# it with the same throw it uses for a bad flag.
# The run-metadata sidecar. Partition suffixes are undecodable from the table
# alone and mean different things in the two window modes.
define_case log-partition     log "^  _B  SNPs 26 to 75 of each window"  0 -- --vcf "$C" --sites --winsize 100 --winstep 100 --partition 25 50 25 --pi --s
define_case log-partition-bp  log "^  _B  base pairs 20000 to 39999 after the window start" 0 -- --vcf "$C" --bp --winsize 60000 --winstep 60000 --partition 20000 20000 20000 --pi
define_case log-command       log "^command:.*--winsize 100"             0 -- --vcf "$C" --sites --winsize 100 --winstep 100 --pi
# --precision changes how many significant digits each statistic carries.
define_case precision-12      table -- --vcf "$C" --sites --winsize 100 --winstep 100 --pi --s --d --h --precision 12
define_case usage-bare        usage "USAGE:"            1 --
define_case usage-help        usage "EXAMPLES"          0 -- --help
define_case usage-version     usage "^[0-9]+\\.[0-9]+\\.[0-9]+$" 0 -- --version
define_case usage-sections    usage "Sample size and missing data" 0 -- --help
define_case reject-multichr   reject "more than one chromosome" 0 -- --vcf "$SCRATCH/multichr.vcf.gz" --bp --winsize 5000 --winstep 5000 --pi
define_case reject-unsorted   reject "not sorted by position"   0 -- --vcf "$SCRATCH/unsorted.vcf.gz" --bp --winsize 5000 --winstep 5000 --pi
define_case threads-4         table -- --vcf "$C" --sites --winsize 100 --winstep 100 --pi --s --d --h --threads 4
# ===========================================================================

# Per-population lock (one run computing every population must equal a run on
# each population's subset VCF). fixture-all is the whole file. 2.1.0 did not
# write the window holding the last site; these goldens are 2.1.0's results
# with that window added (40 rows).
define_case fixture-all table -- --vcf "$FIXTURE" --bp --winsize 50000 --winstep 50000 --pi --s --d --h --target-n 20
define_case fixture-p1  table -- --vcf "$SCRATCH/fixture_P1.vcf" --bp --winsize 50000 --winstep 50000 --pi --s --d --h --target-n 8
define_case fixture-p2  table -- --vcf "$SCRATCH/fixture_P2.vcf" --bp --winsize 50000 --winstep 50000 --pi --s --d --h --target-n 8
define_case fixture-p3  table -- --vcf "$SCRATCH/fixture_P3.vcf" --bp --winsize 50000 --winstep 50000 --pi --s --target-n 2

# ----------------------------------------------------------------------------
# 2.2.0: population map, per-population statistics, last window, --length,
# --win-anchor, --nsites, --missing. Every input is tests/data (the simulated
# fixture: VCF and map, and the five-record toy example).
TOY="$HERE/data/toy.vcf"
TOYPOPS="$HERE/data/toy_pops.tsv"
FXB="--bp --winsize 50000 --winstep 50000 --pi --s --d --h"
# argument groups holding paths are arrays, used as "${NAME[@]}", so a checkout
# path with a space stays one word
FXPV=(--vcf "$FIXTURE" --popmap "$POPMAP")
FXP=("${FXPV[@]}" --populations P1,P2,P3)
TNL="--target-n P1=8,P2=8,P3=2"
TOYB=(--vcf "$TOY" --popmap "$TOYPOPS" --bp --winsize 10 --winstep 10 --pi --s --d --h --target-n 2)

# one run, three populations, a --target-n list, and both new files. The last
# window (1950000-1999999) is written; 2.1.0 drops it.
define_case map-target-n-list table -- "${FXP[@]}" $FXB $TNL --nsites --missing
# the same run with a fourth population (P4)
MAP4=("${FXPV[@]}" --populations P1,P2,P3,P4 $FXB --target-n P1=8,P2=8,P3=2,P4=2 --nsites --missing)
define_case map-four-pops     table -- "${MAP4[@]}"
# the same run from a map with CRLF endings, blank lines, mixed whitespace and no
# final newline: shares map-target-n-list's golden
define_case map-crlf          table -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_crlf.tsv" --populations P1,P2,P3 $FXB $TNL --nsites --missing
# thread invariance with a map: byte-for-byte the same table, shares the golden
define_case map-threads-4     table -- "${FXP[@]}" $FXB $TNL --nsites --missing --threads 4
# sites excluded in ONE population only (P3 lacks position 9): nSNPsUsed appears
# for every population
define_case toy-map           table -- "${TOYB[@]}" --nsites --missing
define_case toy-map-length    table -- "${TOYB[@]}" --nsites --length 40
# map mode on BCF input (the ploidy comes from the samples read only): the
# samples of core.bcf split into two populations, alternating
define_case bcf-popmap        table -- --vcf "$HERE/data/core.bcf" --popmap "$SCRATCH/core_pops.tsv" --sites --winsize 100 --winstep 100 --pi --s --d --h --target-n 4 --nsites --missing
# overlapping windows: the added row is the first window that reaches the last site
define_case map-overlap       table -- "${FXP[@]}" --bp --winsize 100000 --winstep 25000 --pi --s --d --h $TNL --nsites
# T > W with the last site in a gap: no row is added
define_case map-gap           table -- "${FXP[@]}" --bp --winsize 30000 --winstep 70000 --pi --s $TNL
# empty windows at both ends: 100 before the first site, one after the last
define_case length-both-ends  table -- --vcf "$SCRATCH/faroffset.vcf.gz" --bp --winsize 1000000 --winstep 1000000 --length 102000000 --pi --s --nsites
define_case fixture-length    table -- "${FXP[@]}" $FXB $TNL --length 2100000 --nsites
# the last window under --sites holds the remaining records only
define_case sites-partial     table -- --vcf "$C" --sites --winsize 150 --winstep 150 --pi --s --d --h --partition 50 50 50 --ehh 20 --ehh-part --pmap --nsites
define_case sites-overlap     table -- --vcf "$C" --sites --winsize 100 --winstep 40 --pi --s --nsites
# --missing and --nsites without a map: one population, "all"
define_case nomap-nsites      table -- --vcf "$C" --bp --winsize 200000 --winstep 200000 --pi --nsites --missing
# --win-anchor 1: sites 6 and 9 of the toy lie on 3-bp window boundaries
define_case toy-anchor1-w3    table -- --vcf "$TOY" --popmap "$TOYPOPS" --bp --winsize 3 --winstep 3 --win-anchor 1 --pi --s --d --h --target-n 2 --nsites
define_case toy-anchor0-w3    table -- --vcf "$TOY" --popmap "$TOYPOPS" --bp --winsize 3 --winstep 3 --pi --s --d --h --target-n 2 --nsites
define_case toy-anchor1-len20 table -- --vcf "$TOY" --popmap "$TOYPOPS" --bp --winsize 10 --winstep 10 --win-anchor 1 --length 20 --pi --s --d --h --target-n 2 --nsites
define_case fixture-anchor1   table -- "${FXP[@]}" $FXB $TNL --win-anchor 1 --length 2000000 --nsites
# --partition fix: the first record lies outside the first partition. 2.1.0 gave
# P1 pi_B = nan on the toy and P3 pi_B = 31.6226 (not 31.5) on the fixture.
define_case toy-partition     table -- "${TOYB[@]}" --partition 2 8
define_case fixture-partition table -- "${FXP[@]}" $FXB $TNL --partition 50 49950
define_case toy-anchor1-partition table -- "${TOYB[@]}" --win-anchor 1 --partition 2 8

# run log of a map run
define_case log-map          log "^  P3	1	2	2	0	1" 0 -- "${TOYB[@]}"
define_case log-anchor       log "^window anchor: 1"        0 -- "${TOYB[@]}" --win-anchor 1
define_case log-length       log "^region length: 20"       0 -- "${TOYB[@]}" --length 20

# every error added in 2.2.0; none may leave an output file
RJ=(--vcf "$TOY" --bp --winsize 10 --winstep 10 --pi --target-n 2)
RM=(--vcf "$TOY" --popmap "$TOYPOPS" --bp --winsize 10 --winstep 10 --pi)
define_case reject-popmap-tped     reject "--popmap needs --vcf; a TPED file has no sample names" 0 -- --tped "$SCRATCH/core.tped" --popmap "$TOYPOPS" --sites --winsize 10 --winstep 10 --pi
define_case reject-popmap-sweep    reject "--sweepfinder cannot be combined with --popmap" 0 -- --vcf "$TOY" --popmap "$TOYPOPS" --sites --winsize 2 --winstep 2 --sweepfinder
define_case reject-sweep-length    reject "--sweepfinder writes no windows and cannot be combined with --length, --nsites, --missing or --win-anchor 1" 0 -- --vcf "$TOY" --bp --winsize 10 --winstep 10 --sweepfinder --length 40
define_case reject-sweep-nsites    reject "--sweepfinder writes no windows" 0 -- --vcf "$TOY" --sites --winsize 2 --winstep 2 --sweepfinder --nsites
define_case reject-sweep-anchor    reject "--sweepfinder writes no windows" 0 -- --vcf "$TOY" --bp --winsize 10 --winstep 10 --sweepfinder --win-anchor 1
define_case reject-populations-nomap reject "--populations needs --popmap" 0 -- "${RJ[@]}" --populations P1
define_case reject-tn-list-nomap   reject "--target-n with population names needs --popmap" 0 -- --vcf "$TOY" --bp --winsize 10 --winstep 10 --pi --target-n P1=2
define_case reject-populations-empty reject "--populations has an empty population name" 0 -- "${RM[@]}" --populations P1,,P2
define_case reject-populations-dup reject "--populations lists P1 more than once" 0 -- "${RM[@]}" --populations P1,P1
define_case reject-tn-noeq         reject "--target-n entry \"P2\" is not of the form POP=N" 0 -- "${RM[@]}" --target-n P1=2,P2
define_case reject-tn-two-eq       reject "--target-n entry \"a=b=8\" is not of the form POP=N" 0 -- "${RM[@]}" --target-n a=b=8
define_case reject-tn-badint       reject "x is not a valid integer" 0 -- "${RM[@]}" --target-n P1=x
define_case reject-tn-lt2          reject "--target-n for population P1 must be at least 2" 0 -- "${RM[@]}" --target-n P1=1
define_case reject-tn-dup          reject "--target-n lists P1 more than once" 0 -- "${RM[@]}" --target-n P1=2,P1=3
define_case reject-tn-abc          reject "abc is not a valid integer" 0 -- "${RM[@]}" --target-n abc
define_case reject-length-neg      reject "--length must be greater than 0" 0 -- "${RJ[@]}" --length -5
define_case reject-length-sites    reject "--length needs --bp; with --sites, windows are counted in sites" 0 -- --vcf "$TOY" --sites --winsize 2 --winstep 2 --pi --length 40
define_case reject-anchor-x        reject "x is not a valid integer" 0 -- "${RJ[@]}" --win-anchor x
define_case reject-anchor-2        reject "--win-anchor must be 0 or 1 \\(got 2\\)" 0 -- "${RJ[@]}" --win-anchor 2
define_case reject-anchor-sites    reject "--win-anchor 1 needs --bp; with --sites, windows are counted in sites" 0 -- --vcf "$TOY" --sites --winsize 2 --winstep 2 --pi --win-anchor 1
define_case reject-dup-popmap      reject "Duplicate --popmap found" 0 -- "${RM[@]}" --popmap "$TOYPOPS"
define_case reject-map-missing     reject "Failed to open .*no-such-map.tsv for reading" 0 -- --vcf "$TOY" --popmap "$SCRATCH/no-such-map.tsv" --bp --winsize 10 --winstep 10 --pi
define_case reject-map-fields      reject "pops_fields.tsv line 2 has 1 fields; expected 2 \\(sample name, population\\)" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_fields.tsv" --bp --winsize 50000 --winstep 50000 --pi
define_case reject-label-colon     reject "pops_colon.tsv line 2: population label P:x contains ':'; labels may not contain" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_colon.tsv" --bp --winsize 50000 --winstep 50000 --pi
define_case reject-label-comma     reject "pops_comma.tsv line 3: population label P,1 contains ','" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_comma.tsv" --bp --winsize 50000 --winstep 50000 --pi
define_case reject-label-equals    reject "pops_equals.tsv line 2: population label P=1 contains '='" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_equals.tsv" --bp --winsize 50000 --winstep 50000 --pi
define_case reject-label-ghost     reject "pops_ghost_colon.tsv line 2: population label PX: contains ':'" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_ghost_colon.tsv" --populations P1 --bp --winsize 50000 --winstep 50000 --pi
define_case reject-sample-dup      reject "sample P1_1 is listed more than once in .*pops_dup.tsv \\(lines 1 and 3\\)" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_dup.tsv" --bp --winsize 50000 --winstep 50000 --pi
define_case reject-map-empty       reject "pops_empty.tsv lists no samples" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_empty.tsv" --bp --winsize 50000 --winstep 50000 --pi
define_case reject-pop-not-in-map  reject "population X is not in .*pops.tsv" 0 -- "${FXPV[@]}" --populations P1,P2,P3,X $FXB $TNL
define_case reject-pop-no-sample   reject "population PZ has no sample in the VCF" 0 -- --vcf "$FIXTURE" --popmap "$SCRATCH/pops_nosample.tsv" --bp --winsize 50000 --winstep 50000 --pi --target-n 2
define_case reject-tn-not-in-map   reject "--target-n names population X, which is not in .*pops.tsv" 0 -- "${FXP[@]}" $FXB --target-n P1=8,X=2
define_case reject-tn-not-chosen   reject "--target-n names population P4, which is not among the chosen populations" 0 -- "${FXP[@]}" $FXB --target-n P1=8,P4=2
define_case reject-tn-exceeds      reject "--target-n 8 exceeds the 4 haplotypes of population P3" 0 -- "${FXP[@]}" $FXB --target-n 8
define_case reject-default-n-pop   reject "The default sample size for population P4 resolves to n = 0" 0 -- "${FXPV[@]}" $FXB
define_case reject-default-n-hint  reject "Choose n with --target-n P4=N" 0 -- "${FXPV[@]}" $FXB
define_case reject-length-short    reject "--length 1000000 is shorter than the position of the last site \\(1:1999966\\)" 0 -- "${FXP[@]}" $FXB $TNL --length 1000000
define_case reject-anchor1-N-plus1 reject "--length 1999965 is shorter than the position of the last site \\(1:1999966\\)" 0 -- "${FXP[@]}" $FXB $TNL --win-anchor 1 --length 1999965
# an option given twice, for the options added in 2.2.0 as well
define_case reject-dup-target-n    reject "Duplicate --target-n found" 0 -- "${RM[@]}" --target-n P1=2 --target-n P1=2
define_case reject-dup-anchor      reject "Duplicate --win-anchor found" 0 -- "${RJ[@]}" --win-anchor 1 --win-anchor 1
# a record at position 0 cannot be placed with --win-anchor 1 (--win-anchor 0 accepts it)
define_case reject-anchor1-pos0    reject "the record at toy:0 cannot be placed with --win-anchor 1" 0 -- --vcf "$SCRATCH/toy_pos0.vcf" --popmap "$TOYPOPS" --bp --winsize 10 --winstep 10 --win-anchor 1 --pi --target-n 2
define_case toy-pos0-anchor0       table -- --vcf "$SCRATCH/toy_pos0.vcf" --popmap "$TOYPOPS" --bp --winsize 10 --winstep 10 --pi --s --d --h --target-n 2 --nsites --missing
# an output file that cannot be created is reported before any data are read,
# and no output file of the run is left behind (the cases' own directories sit
# where the named file would go)
define_case reject-out-main        reject "Failed to open .*reject-out-main.divstats.out for writing" 0 -- "${RM[@]}" --target-n 2
define_case reject-out-sites       reject "Failed to open .*reject-out-sites.sites.out for writing" 0 -- "${RM[@]}" --target-n 2 --nsites
define_case reject-out-populations reject "Failed to open .*reject-out-populations.populations.out for writing" 0 -- "${RM[@]}" --target-n 2 --missing
define_case reject-out-sites-nomap reject "Failed to open .*reject-out-sites-nomap.sites.out for writing" 0 -- "${RJ[@]}" --nsites
# an existing output file that can be written but not read (mode 0200) is not
# deleted by the writability probe: a run refused later (the last site is past
# --length) leaves it as it was, and a successful run writes the new table to it
define_case reject-keep-writeonly  reject "--length 5 is shorter than the position of the last site" 0 -- "${RM[@]}" --target-n 2 --length 5
define_case toy-map-writeonly      table -- "${TOYB[@]}" --nsites --missing
# --target-n list order is independent of --populations order (nhaps in the
# table, target_n in the log)
TNO=("${FXPV[@]}" $FXB)
define_case map-tn-reordered  table -- "${TNO[@]}" --populations P2,P1,P3 --target-n P1=8,P2=10,P3=2
define_case map-tn-partial    table -- "${TNO[@]}" --populations P1,P2 --target-n P2=10
define_case map-tn-reversed   table -- "${TNO[@]}" --populations P3,P1,P2 --target-n P1=8,P2=8,P3=2
define_case log-tn-reordered  log $'^  P2\t15\t30\t10\t' 0 -- "${TNO[@]}" --populations P2,P1,P3 --target-n P1=8,P2=10,P3=2
define_case log-tn-reordered-p1 log $'^  P1\t7\t14\t8\t' 0 -- "${TNO[@]}" --populations P2,P1,P3 --target-n P1=8,P2=10,P3=2
define_case log-tn-partial    log $'^  P1\t7\t14\t12\t' 0 -- "${TNO[@]}" --populations P1,P2 --target-n P2=10
define_case log-tn-reversed   log $'^  P1\t7\t14\t8\t' 0 -- "${TNO[@]}" --populations P3,P1,P2 --target-n P1=8,P2=8,P3=2
# the help shows no placeholder default for the two map options
define_case usage-popmap-nodefault usage "!__popmapfile|__allpopulations" 0 -- --help
# usage text for the new options
define_case usage-popmap     usage "--popmap <string>"   0 -- --help
define_case usage-populations-section usage "^Populations$" 0 -- --help
define_case usage-win-anchor usage "--win-anchor <int>"  0 -- --help

# ----------------------------------------------------------------------------
# 2.3.0: pairwise statistics (dxy, fst, dmin, dminG, dminH, dminGc), --pairs and
# <out>.pairwise.out. Inputs: the fixture and toy example, and the small VCFs
# in tests/data/pairwise. A table case compares <out>.pairwise.out with
# <case>.pairwise.tsv.gz as well as the 2.2.0 tables. The goldens were checked
# against independently computed values to 1e-9 (at --precision 17) when they
# were made.
#
# A "same" case (below) must write files BYTE FOR BYTE equal to those of another
# case; the table comparison would let differences under DEFAULT_RTOL through.
PWDATA="$HERE/data/pairwise"
PWALL="--dxy --fst --dmin --dmin-geno --dmin-hap-geno --dmin-geno-called"
PWTOY=(--vcf "$TOY" --popmap "$TOYPOPS" --populations P1,P2,P3 --bp --winsize 10 --winstep 10)
PWFX=("${FXP[@]}" --bp --winsize 50000 --winstep 50000)
define_case pw-toy            table -- "${PWTOY[@]}" $PWALL --pairs all --nsites
# the same pairs listed: every file byte for byte as pw-toy's
define_case pw-toy-pairs-listed same pw-toy 0 -- "${PWTOY[@]}" $PWALL --pairs P1:P2,P1:P3,P2:P3 --nsites
define_case pw-toy-reversed   table -- "${PWTOY[@]}" $PWALL --pairs P2:P1,P3:P1,P3:P2
define_case pw-toy-anchor1-length-40 table -- "${PWTOY[@]}" --win-anchor 1 --length 40 $PWALL --pairs all --nsites
# windowing options: overlapping windows, sites on window boundaries under both
# anchorings, a window past the last site
PWTOYB=(--vcf "$TOY" --popmap "$TOYPOPS" --populations P1,P2,P3 --bp)
define_case toy-slide-w10-s5  table -- "${PWTOYB[@]}" --winsize 10 --winstep 5 $PWALL --pairs all --nsites
define_case toy-w3-anchor0    table -- "${PWTOYB[@]}" --winsize 3 --winstep 3 $PWALL --pairs all --nsites
define_case toy-w3-anchor1    table -- "${PWTOYB[@]}" --winsize 3 --winstep 3 --win-anchor 1 $PWALL --pairs all --nsites
define_case toy-length-45     table -- "${PWTOYB[@]}" --winsize 10 --winstep 10 --length 45 $PWALL --pairs all --nsites
# full precision and an NA string on data with nan cells (miss); the same
# windows and pairs as pw-miss
define_case pw-miss-p17-na    table -- --vcf "$PWDATA/miss.vcf" --popmap "$PWDATA/miss_pops.tsv" --populations A,B,C --bp --winsize 10 --winstep 10 --length 40 $PWALL --pairs A:B,A:C,B:C,C:A --precision 17 --na-string NA
define_case pw-toy-sites-2   table -- --vcf "$TOY" --popmap "$TOYPOPS" --populations P1,P2,P3 --sites --winsize 2 --winstep 2 $PWALL --pairs all
define_case pw-toy-hemi       table -- "${PWTOY[@]}" --hemi $PWALL --pairs all
define_case pw-miss           table -- --vcf "$PWDATA/miss.vcf" --popmap "$PWDATA/miss_pops.tsv" --populations A,B,C --bp --winsize 10 --winstep 10 --length 40 $PWALL --pairs A:B,A:C,B:C,C:A
define_case pw-ohom           table -- --vcf "$PWDATA/ohom.vcf" --popmap "$PWDATA/ohom_pops.tsv" --populations A,B --bp --winsize 10 --winstep 10 $PWALL --pairs A:B,B:A
define_case pw-ohom-nocall    table -- --vcf "$PWDATA/ohom_nocall.vcf" --popmap "$PWDATA/ohom_pops.tsv" --populations A,B --bp --winsize 10 --winstep 10 $PWALL --pairs A:B,B:A
define_case pw-ohom-unphased  table -- --vcf "$PWDATA/ohom_unphased.vcf" --popmap "$PWDATA/ohom_pops.tsv" --populations A,B --bp --winsize 10 --winstep 10 $PWALL --pairs A:B,B:A
define_case pw-phase          table -- --vcf "$PWDATA/phase.vcf" --popmap "$PWDATA/phase_pops.tsv" --populations A,B --bp --winsize 10 --winstep 10 $PWALL --pairs A:B,B:A
define_case pw-phase-swapped  table -- --vcf "$PWDATA/phase-swapped.vcf" --popmap "$PWDATA/phase_pops.tsv" --populations A,B --bp --winsize 10 --winstep 10 $PWALL --pairs A:B,B:A
define_case pw-phase-unphased table -- --vcf "$PWDATA/phase-unphased.vcf" --popmap "$PWDATA/phase_pops.tsv" --populations A,B --bp --winsize 10 --winstep 10 $PWALL --pairs A:B,B:A
# a typical call plus --dmin and --dmin-hap-geno: 40 windows x 3 pairs
define_case pw-fixture        table -- "${PWFX[@]}" --pairs all --pi --s --d --h $TNL --dxy --fst --dmin --dmin-geno --dmin-hap-geno --dmin-geno-called --nsites --missing
define_case pw-fixture-reversed table -- "${PWFX[@]}" $PWALL --pairs P2:P1,P3:P1,P3:P2
define_case pw-fixture-4pop   table -- "${FXPV[@]}" --populations P1,P2,P3,P4 --bp --winsize 50000 --winstep 50000 $PWALL --pairs P1:P2,P1:P3,P1:P4,P2:P3,P2:P4,P3:P4,P4:P1
define_case pw-fixture-sites  table -- "${FXP[@]}" --sites --winsize 1000 --winstep 1000 $PWALL --pairs all
define_case pw-fixture-threads-4 same pw-fixture 0 -- "${PWFX[@]}" --pairs all --pi --s --d --h $TNL --dxy --fst --dmin --dmin-geno --dmin-hap-geno --dmin-geno-called --nsites --missing --threads 4
# --threads 4 writes the same bytes as pw-fixture (one thread)
# map-four-pops with pairwise flags: the 2.2.0 tables are byte for byte those of
# map-four-pops, and the pairwise table (its own golden) has 6 pairs. The command
# is that of map-four-pops (MAP4) plus the pairwise flags only, so the two cannot
# drift apart. The byte-for-byte pairwise golden is exact only for this order of
# arithmetic (a value that is zero up to rounding, such as the fst of P3:P4 in
# window 300000-349999, is 1.25e-17 here); it is not a claim about other builds.
define_case map-four-pops-pairwise same map-four-pops 0 -- "${MAP4[@]}" $PWALL --pairs all
# the run log: pairwise block, unphased count, output line
LOGBLOCK=$'  P3\t.*\n\npairwise statistics: dxy fst dminG dminGc\npairs: 3 \\(all\\)\n  pop1\tpop2\n  P1\tP2\n  P1\tP3\n  P2\tP3\n\noutput: .*\\.divstats\\.out\noutput: .*\\.sites\\.out\noutput: .*\\.populations\\.out\noutput: .*\\.pairwise\\.out'
define_case log-pairwise      logblock "$LOGBLOCK" 0 -- "${FXP[@]}" --bp --winsize 50000 --winstep 50000 --pi --s --d --h $TNL --dxy --fst --dmin-geno --dmin-geno-called --pairs all --nsites --missing
# --pairs all and the same pairs listed: the run log differs only in the pairs: line
define_case log-pairs-all-vs-listed logdiff "pw-toy|pairs: 3 (all)|pairs: 3 (listed)" 0 -- "${PWTOY[@]}" $PWALL --pairs P1:P2,P1:P3,P2:P3 --nsites
define_case log-pairwise-pairs log $'^pairs: 3 \\(all\\)$' 0 -- "${FXP[@]}" --bp --winsize 50000 --winstep 50000 --dxy --pairs all
define_case log-pairwise-listed log $'^pairs: 2 \\(listed\\)$' 0 -- "${FXP[@]}" --bp --winsize 50000 --winstep 50000 --dxy --pairs P1:P3,P3:P1
define_case log-pairwise-output log "^output: .*pairwise.out$" 0 -- "${FXP[@]}" --bp --winsize 50000 --winstep 50000 --dxy
define_case log-phase-unphased log $'^unphased heterozygous genotypes: 2 \\(A 2\\)$' 0 -- --vcf "$PWDATA/phase-unphased.vcf" --popmap "$PWDATA/phase_pops.tsv" --bp --winsize 10 --winstep 10 --dmin --dmin-hap-geno
define_case log-ohom-unphased log $'^unphased heterozygous genotypes: 5 \\(A 3, B 2\\)$' 0 -- --vcf "$PWDATA/ohom_unphased.vcf" --popmap "$PWDATA/ohom_pops.tsv" --bp --winsize 10 --winstep 10 --dmin --dmin-hap-geno --pairs A:B,B:A
PWUNPH=(--vcf "$PWDATA/phase-unphased.vcf" --popmap "$PWDATA/phase_pops.tsv" --bp --winsize 10 --winstep 10 --dmin --dmin-hap-geno)
# the whole block with the unphased line, between the population table and the output lines
define_case log-pairwise-unphased-block logblock $'  B\t.*\n\npairwise statistics: dmin dminH\npairs: 1 \\(all\\)\n  pop1\tpop2\n  A\tB\nunphased heterozygous genotypes: 2 \\(A 2\\)\n\noutput: .*\\.divstats\\.out\noutput: .*\\.pairwise\\.out' 0 -- "${PWUNPH[@]}"
# stderr of a run that succeeds: the warning comes after the Population lines and before the Calculating lines
define_case err-unphased-warning errblock $'Population B: .*\nWARNING: 2 heterozygous genotypes in A are unphased \\(\'/\'\\); --dmin and --dmin-hap-geno use their alleles in the order written\\.\nCalculating 0 statistics in 1 windows\\.\nCalculating 2 pairwise statistics for 1 pairs in 1 windows\\.' 0 -- "${PWUNPH[@]}"
define_case log-phase-none   log $'^unphased heterozygous genotypes: none$' 0 -- --vcf "$PWDATA/phase.vcf" --popmap "$PWDATA/phase_pops.tsv" --bp --winsize 10 --winstep 10 --dmin
# the help gains the pairwise options, in their own section
define_case usage-pairwise-section usage "^Pairwise statistics$" 0 -- --help
# ... placed between "Statistics" and "Sample size and missing data", in that order
define_case usage-pairwise-order usageorder $'^Statistics$\n^Pairwise statistics$\n^Sample size and missing data$' 0 -- --help
define_case usage-dxy         usage "--dxy <bool>"             0 -- --help
define_case usage-fst         usage "--fst <bool>"             0 -- --help
define_case usage-dmin        usage "--dmin <bool>"            0 -- --help
define_case usage-dmin-geno   usage "--dmin-geno <bool>"       0 -- --help
define_case usage-dmin-hap-geno usage "--dmin-hap-geno <bool>" 0 -- --help
define_case usage-dmin-geno-called usage "--dmin-geno-called <bool>" 0 -- --help
define_case usage-pairs       usage "--pairs <string>"         0 -- --help
define_case usage-pairwise-note usage "Pairwise statistics use every called gene copy; --target-n does not apply to them\\." 0 -- --help
define_case usage-pairwise-example usage "--dxy --fst --dmin-geno --dmin-geno-called" 0 -- --help
# every pairwise error
RP=(--vcf "$TOY" --popmap "$TOYPOPS" --bp --winsize 10 --winstep 10)
define_case reject-pw-no-popmap     reject "ERROR: pairwise statistics \\(--dxy, --fst, --dmin, --dmin-geno, --dmin-hap-geno, --dmin-geno-called\\) need --popmap\\." 0 -- --vcf "$TOY" --bp --winsize 10 --winstep 10 --dxy
define_case reject-pw-tped          reject "ERROR: pairwise statistics .* need --popmap\\." 0 -- --tped "$SCRATCH/core.tped" --sites --winsize 10 --winstep 10 --dxy
define_case reject-pairs-no-stat    reject "ERROR: --pairs needs a pairwise statistic \\(--dxy, --fst, --dmin, --dmin-geno, --dmin-hap-geno, --dmin-geno-called\\)\\." 0 -- "${RP[@]}" --pi --target-n 2 --pairs all
define_case reject-pairs-empty      reject "ERROR: --pairs has an empty entry\\." 0 -- "${RP[@]}" --dxy --pairs P1:P2,,P2:P3
define_case reject-pairs-trailing-comma reject "ERROR: --pairs has an empty entry\\." 0 -- "${RP[@]}" --dxy --pairs P1:P2,
define_case reject-pairs-malformed  reject "ERROR: --pairs entry \"P1\" is not of the form POP:POP or all\\." 0 -- "${RP[@]}" --dxy --pairs P1
define_case reject-pairs-colons     reject "ERROR: --pairs entry \"P1:P2:P3\" is not of the form POP:POP or all\\." 0 -- "${RP[@]}" --dxy --pairs P1:P2:P3
define_case reject-pairs-empty-side reject "ERROR: --pairs entry \":P2\" is not of the form POP:POP or all\\." 0 -- "${RP[@]}" --dxy --pairs :P2
define_case reject-pairs-all-in-list reject "ERROR: --pairs entry \"all\" is not of the form POP:POP or all\\." 0 -- "${RP[@]}" --dxy --pairs all,P1:P2
define_case reject-pairs-self       reject "ERROR: --pairs entry \"P1:P1\" pairs a population with itself\\." 0 -- "${RP[@]}" --dxy --pairs P1:P1
define_case reject-pairs-dup        reject "ERROR: --pairs lists P1:P3 more than once\\." 0 -- "${RP[@]}" --dxy --pairs P1:P3,P2:P3,P1:P3
define_case reject-pairs-partition  reject "ERROR: --partition cannot be combined with pairwise statistics\\." 0 -- "${RP[@]}" --dxy --partition 5 5
define_case reject-pairs-not-in-map reject "ERROR: --pairs names population P9, which is not in .*toy_pops.tsv\\." 0 -- "${RP[@]}" --dxy --pairs P1:P9
define_case reject-pairs-not-chosen reject "ERROR: --pairs names population P3, which is not among the chosen populations\\." 0 -- "${RP[@]}" --populations P1,P2 --dxy --pairs P1:P3
define_case reject-pairs-one-pop    reject "ERROR: pairwise statistics need at least two populations; only P1 is chosen\\." 0 -- "${RP[@]}" --populations P1 --dxy

golden_for() {   # thread-invariance shares sites-basic's golden
  case "$1" in threads-4|bcf-basic) echo "sites-basic" ;; ehh-nomap) echo "ehh-pmap" ;; missing-constn) echo "missing-default" ;; map-crlf|map-threads-4) echo "map-target-n-list" ;; toy-map-writeonly) echo "toy-map" ;; *) echo "$1" ;; esac
}

run_one() {
  local idx="$1" name="${CASE_NAMES[$1]}" kind="${CASE_KIND[$1]}"
  local -a argv
  eval "argv=(${CASE_ARGS[$1]})"
  local tolcol="${CASE_TOLCOL[$1]}" maxfrac="${CASE_MAXFRAC[$1]}"
  local gold; gold="$(golden_for "$name")"
  local out="$SCRATCH/$name"
  local rc

  case "$kind" in
    stdout)
      # shellcheck disable=SC2086
      "$BIN" "${argv[@]}" --out "$out" > "$out.stdout" 2>"$out.err"; rc=$?
      ;;
    usage|usageorder)
      # No --out: these cases are about what the tool says when asked for
      # help, given nothing, or asked its version -- adding an output flag
      # would defeat the bare-invocation case entirely.
      # shellcheck disable=SC2086
      "$BIN" ${argv[@]+"${argv[@]}"} > "$out.stdout" 2>"$out.err"; rc=$?
      ;;
    *)
      # shellcheck disable=SC2086
      "$BIN" "${argv[@]}" --out "$out" > /dev/null 2>"$out.err"; rc=$?
      ;;
  esac

  # a pre-existing output file made write-only by build_fixtures (the keep-*
  # cases) must be readable again before it is inspected
  chmod u+r "$out.divstats.out" 2>/dev/null || true

  # A logblock case checks that the run log contains a BLOCK of consecutive
  # lines, and an errblock case the same of stderr on a run that succeeds. The
  # pattern (tolcol) is one extended regular expression per line, each matched
  # against the whole line; an empty line in it must be an empty line in the
  # file. So the blank lines around a block are part of what is pinned.
  if [ "$kind" = "logblock" ] || [ "$kind" = "errblock" ]; then
    local src="$out.divstats.log"
    [ "$kind" = "errblock" ] && src="$out.err"
    if [ $rc -ne 0 ]; then
      printf "  FAIL  %-18s exited %d\n" "$name" $rc
      sed 's/^/    /' "$out.err" | tail -2
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    if [ ! -s "$src" ]; then
      printf "  FAIL  %-18s %s is empty or missing\n" "$name" "$(basename "$src")"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    if ! PAT="$tolcol" awk 'BEGIN { n = split(ENVIRON["PAT"], P, "\n") }
         { L[NR] = $0 }
         END { for (s = 1; s + n - 1 <= NR; s++) {
                 ok = 1
                 for (k = 1; k <= n; k++) if (L[s + k - 1] !~ ("^(" P[k] ")$")) { ok = 0; break }
                 if (ok) exit 0 }
               exit 1 }' "$src"; then
      printf "  FAIL  %-18s %s has no block matching the %d-line pattern\n" "$name" "$(basename "$src")" \
             "$(printf '%s\n' "$tolcol" | wc -l | tr -d ' ')"
      sed 's/^/    /' "$src" | tail -14
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    printf "  ok    %-18s %s holds the %d-line block\n" "$name" "$(basename "$src")" \
           "$(printf '%s\n' "$tolcol" | wc -l | tr -d ' ')"
    PASS=$((PASS+1)); return
  fi

  # A logdiff case runs the command of another case as well as its own and
  # compares the two run logs. tolcol is "<case>|<line>|<line>": after the
  # lines "command:", "run:" and "output:" are dropped from both logs (they
  # hold the time and the paths), the log of the named case and this case's log
  # must differ in exactly one line, the first text there and the second here.
  if [ "$kind" = "logdiff" ]; then
    local ref oldl newl ri="" k
    IFS='|' read -r ref oldl newl <<< "$tolcol"
    for k in "${!CASE_NAMES[@]}"; do [ "${CASE_NAMES[$k]}" = "$ref" ] && ri="$k"; done
    if [ -z "$ri" ]; then
      printf "  FAIL  %-18s no case named %s\n" "$name" "$ref"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    local -a rargv; eval "rargv=(${CASE_ARGS[$ri]})"
    local rout="$SCRATCH/$name.ref" rrc
    "$BIN" "${rargv[@]}" --out "$rout" > /dev/null 2>"$rout.err"; rrc=$?
    if [ $rc -ne 0 ] || [ $rrc -ne 0 ] || [ ! -s "$out.divstats.log" ] || [ ! -s "$rout.divstats.log" ]; then
      printf "  FAIL  %-18s exited %d (reference %s exited %d), or a log is missing\n" "$name" $rc "$ref" $rrc
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    grep -v -e '^command: ' -e '^run: ' -e '^output: ' "$rout.divstats.log" > "$rout.log.kept"
    grep -v -e '^command: ' -e '^run: ' -e '^output: ' "$out.divstats.log" > "$out.log.kept"
    local got want
    got="$(diff "$rout.log.kept" "$out.log.kept" | grep '^[<>]')"
    want="< $oldl
> $newl"
    if [ "$got" = "$want" ]; then
      printf "  ok    %-18s log differs from that of %s only in: %s -> %s\n" "$name" "$ref" "$oldl" "$newl"
      PASS=$((PASS+1))
    else
      printf "  FAIL  %-18s log differs from that of %s, expected only < %s / > %s; got:\n" "$name" "$ref" "$oldl" "$newl"
      printf '%s\n' "${got:-(no difference)}" | sed 's/^/    /'
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name")
    fi
    return
  fi

  # A same case runs the command of another case (tolcol names it) as well as
  # its own, and requires the files of the two runs to be identical BYTE FOR
  # BYTE: <out>.divstats.out, .sites.out, .populations.out and .pairwise.out.
  # That is the claim of "the same pairs listed", "any thread count" and "the
  # 2.2.0 tables do not change", which the rtol comparison of a table case
  # cannot make. Each file is also compared byte for byte with the decompressed
  # golden of the referenced case (tests/expected/<ref>.tsv.gz, .sites.tsv.gz,
  # .populations.tsv.gz, .pairwise.tsv.gz), when that exists. A file only the
  # same case writes (the pairwise table of map-four-pops-pairwise) is compared
  # byte for byte with its own golden, if it has one.
  if [ "$kind" = "same" ]; then
    local ref="$tolcol" ri="" k
    for k in "${!CASE_NAMES[@]}"; do [ "${CASE_NAMES[$k]}" = "$ref" ] && ri="$k"; done
    if [ -z "$ri" ]; then
      printf "  FAIL  %-18s no case named %s\n" "$name" "$ref"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    local -a rargv; eval "rargv=(${CASE_ARGS[$ri]})"
    local rout="$SCRATCH/$name.ref" rrc
    "$BIN" "${rargv[@]}" --out "$rout" > /dev/null 2>"$rout.err"; rrc=$?
    if [ $rc -ne 0 ] || [ $rrc -ne 0 ]; then
      printf "  FAIL  %-18s exited %d (reference %s exited %d)\n" "$name" $rc "$ref" $rrc
      sed 's/^/    /' "$out.err" | tail -2
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    local x xm pgold="$EXPECTED/$name.pairwise.tsv.gz"
    if [ "$REGEN" = 1 ]; then
      if [ -s "$out.pairwise.out" ] && [ ! -e "$rout.pairwise.out" ]; then
        mkdir -p "$EXPECTED"
        gzip -9c "$out.pairwise.out" > "$pgold"
        printf "  REGEN %-18s %s\n" "$name" "$name.pairwise.tsv.gz"
      else
        printf "  ----  %-18s must match %s byte for byte; no golden\n" "$name" "$ref"
      fi
      return
    fi
    local bad=""
    for x in divstats sites populations pairwise; do
      if [ -e "$rout.$x.out" ]; then
        if [ ! -e "$out.$x.out" ]; then bad="$bad
    $x output: not written (the reference wrote it)"
        elif ! cmp -s "$rout.$x.out" "$out.$x.out"; then
          bad="$bad
    $x output differs from that of $ref ($(cmp "$rout.$x.out" "$out.$x.out" 2>&1 | head -1))"
        fi
      elif [ -e "$out.$x.out" ]; then
        if [ "$x" = "pairwise" ] && [ -e "$pgold" ]; then
          :                              #its own golden, compared byte for byte below
        else
          bad="$bad
    $x output: written, but not by $ref, and no golden"
        fi
      fi
      # The golden of the file, if there is one, byte for byte: the goldens of
      # the referenced case (so that "the 2.2.0 tables do not change" is
      # measured against the committed 2.2.0 goldens, not only against a fresh
      # run of the reference) or, for a file only this case writes, its own.
      local g=""
      case "$x" in
        divstats) g="$EXPECTED/$(golden_for "$ref").tsv.gz" ;;
        pairwise) if [ -e "$rout.pairwise.out" ]; then g="$EXPECTED/$ref.pairwise.tsv.gz"; else g="$pgold"; fi ;;
        *)        g="$EXPECTED/$(golden_for "$ref").$x.tsv.gz" ;;
      esac
      # A missing golden is a failure, not a skip: the main table must always
      # have one, and so must any other file the run wrote.
      if [ ! -e "$g" ]; then
        if [ "$x" = "divstats" ] || [ -e "$out.$x.out" ]; then
          bad="$bad
    no golden $(basename "$g") for the $x output"
        fi
      elif [ -e "$out.$x.out" ] && ! $GZCAT "$g" | cmp -s - "$out.$x.out"; then
        bad="$bad
    $x output differs from the golden $(basename "$g") byte for byte"
      fi
    done
    if [ -z "$bad" ]; then
      printf "  ok    %-18s byte-identical to %s\n" "$name" "$ref"; PASS=$((PASS+1))
    else
      printf "  FAIL  %-18s\n%s\n" "$name" "${bad#?}"; FAIL=$((FAIL+1)); FAILED_CASES+=("$name")
    fi
    return
  fi

  # A log case asserts that the run-metadata sidecar records something a
  # reader needs. The partition legend is the reason it exists: _A/_B/_C are
  # otherwise undecodable from the table, and their meaning DIFFERS by window
  # mode -- SNP counts under --sites, base pairs under --bp -- so both are
  # pinned. A golden comparison will not work here: the file carries a
  # timestamp and the full command line, including the scratch path.
  if [ "$kind" = "log" ]; then
    if [ $rc -ne 0 ]; then
      printf "  FAIL  %-18s exited %d\n" "$name" $rc
      sed 's/^/    /' "$out.err" | tail -2
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    if [ ! -s "$out.divstats.log" ]; then
      printf "  FAIL  %-18s no .divstats.log written\n" "$name"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    if ! grep -qE -e "$tolcol" "$out.divstats.log"; then
      printf "  FAIL  %-18s .divstats.log does not match /%s/\n" "$name" "$tolcol"
      sed 's/^/    /' "$out.divstats.log" | head -4
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    printf "  ok    %-18s .divstats.log matches /%s/\n" "$name" "$tolcol"
    PASS=$((PASS+1)); return
  fi

  # A usageorder case: the help must contain a line matching each pattern of
  # tolcol (one per line, each against a whole line), in that order, with other
  # lines allowed in between. The exit status is exact, as for usage.
  if [ "$kind" = "usageorder" ]; then
    if [ "$rc" -ne "$maxfrac" ]; then
      printf "  FAIL  %-18s exit %d, expected %d\n" "$name" "$rc" "$maxfrac"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    if ! cat "$out.stdout" "$out.err" 2>/dev/null | PAT="$tolcol" awk 'BEGIN { n = split(ENVIRON["PAT"], P, "\n"); k = 1 }
         (k <= n) { if ($0 ~ P[k]) k++ }
         END { exit (k > n ? 0 : 1) }'; then
      printf "  FAIL  %-18s output lacks these lines, in this order: %s\n" "$name" "$(printf '%s' "$tolcol" | tr '\n' ' ')"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    printf "  ok    %-18s exit %d, output has the lines in order\n" "$name" "$rc"
    PASS=$((PASS+1)); return
  fi

  # A usage case pins the command-line surface: an EXACT exit status plus a
  # pattern that must appear on stdout or stderr. Exit status is the half
  # that matters and the half that was wrong -- asking for help is not an
  # error and must exit 0, while a bare invocation is one and must not.
  if [ "$kind" = "usage" ]; then
    if [ "$rc" -ne "$maxfrac" ]; then
      printf "  FAIL  %-18s exit %d, expected %d\n" "$name" "$rc" "$maxfrac"
      sed 's/^/    /' "$out.err" | head -3
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    # a pattern starting with "!" must NOT appear
    if [ "${tolcol:0:1}" = "!" ]; then
      if cat "$out.stdout" "$out.err" 2>/dev/null | grep -qE -e "${tolcol:1}"; then
        printf "  FAIL  %-18s exit %d as expected, but output matches /%s/\n" "$name" "$rc" "${tolcol:1}"
        FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
      fi
    elif ! cat "$out.stdout" "$out.err" 2>/dev/null | grep -qE -e "$tolcol"; then
      printf "  FAIL  %-18s exit %d as expected, but output does not match /%s/\n" "$name" "$rc" "$tolcol"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    printf "  ok    %-18s exit %d, output matches /%s/\n" "$name" "$rc" "$tolcol"
    PASS=$((PASS+1)); return
  fi

  # A reject case asserts that bad input is REFUSED, which is the whole point
  # of the multi-chromosome and sort-order checks -- there is no output table
  # to compare, so the assertion is the exit status plus a diagnostic that
  # names the problem. Without this kind, a regression that silently went back
  # to accepting these files would look like a pass.
  if [ "$kind" = "reject" ]; then
    if [ $rc -eq 0 ]; then
      printf "  FAIL  %-18s expected rejection, exited 0\n" "$name"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    if [ $rc -ge 128 ]; then
      printf "  FAIL  %-18s died on signal (exit %d), expected a clean refusal\n" "$name" $rc
      sed 's/^/    /' "$out.err" | tail -2
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    if ! grep -qE -e "$tolcol" "$out.err"; then
      printf "  FAIL  %-18s refused, but stderr does not match /%s/\n" "$name" "$tolcol"
      sed 's/^/    /' "$out.err" | head -2
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    # a refused run leaves no output file behind
    # (directories are skipped: some cases plant one where an output file would go)
    left="$(find "$SCRATCH" -maxdepth 1 -type f -name "$name.*.out" | head -1)"
    # a reject-keep-* case planted a write-only <out>.divstats.out holding "kept";
    # a refused run must leave it in place and untouched (the writability probe
    # once deleted such a file)
    case "$name" in
      reject-keep-*)
        if [ "$(cat "$out.divstats.out" 2>/dev/null)" != "kept" ]; then
          printf "  FAIL  %-18s the existing write-only output file was removed or changed\n" "$name"
          FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
        fi
        left="" ;;
    esac
    if [ -n "$left" ]; then
      printf "  FAIL  %-18s refused, but wrote %s\n" "$name" "$left"
      FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
    fi
    printf "  ok    %-18s refused cleanly (exit %d)\n" "$name" $rc
    PASS=$((PASS+1)); return
  fi

  if [ $rc -ne 0 ]; then
    printf "  FAIL  %-18s exited %d\n" "$name" $rc
    sed 's/^/    /' "$out.err" | tail -3
    FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
  fi

  local produced golden_path
  case "$kind" in
    stdout) produced="$out.stdout";            golden_path="$EXPECTED/$gold.md5" ;;
    sweep)  produced="$out.sweepfinder.out";   golden_path="$EXPECTED/$gold.tsv.gz" ;;
    *)      produced="$out.divstats.out";      golden_path="$EXPECTED/$gold.tsv.gz" ;;
  esac

  if [ ! -s "$produced" ]; then
    printf "  FAIL  %-18s produced no output\n" "$name"
    FAIL=$((FAIL+1)); FAILED_CASES+=("$name"); return
  fi

  # <out>.sites.out (--nsites) and <out>.populations.out (--missing) are
  # compared against <golden>.sites.tsv.gz and <golden>.populations.tsv.gz.
  local extras="sites populations"

  if [ "$REGEN" = 1 ]; then
    case "$name" in
      threads-4|bcf-basic) printf "  ----  %-18s shares sites-basic golden\n" "$name"; return ;;
      ehh-nomap)           printf "  ----  %-18s shares ehh-pmap golden\n" "$name"; return ;;
      missing-constn)      printf "  ----  %-18s shares missing-default golden\n" "$name"; return ;;
      map-crlf|map-threads-4) printf "  ----  %-18s shares map-target-n-list golden\n" "$name"; return ;;
      toy-map-writeonly)   printf "  ----  %-18s shares toy-map golden\n" "$name"; return ;;
    esac
    mkdir -p "$EXPECTED"
    case "$kind" in
      stdout) hash_file "$produced" > "$golden_path" ;;
      *)      gzip -9c "$produced" > "$golden_path" ;;
    esac
    printf "  REGEN %-18s %s\n" "$name" "$(basename "$golden_path")"
    if [ "$kind" = "table" ]; then
      for x in $extras; do
        if [ -s "$out.$x.out" ]; then
          gzip -9c "$out.$x.out" > "$EXPECTED/$gold.$x.tsv.gz"
          printf "  REGEN %-18s %s\n" "$name" "$gold.$x.tsv.gz"
        fi
      done
      if [ -s "$out.pairwise.out" ]; then
        gzip -9c "$out.pairwise.out" > "$EXPECTED/$name.pairwise.tsv.gz"
        printf "  REGEN %-18s %s\n" "$name" "$name.pairwise.tsv.gz"
      fi
    fi
    return
  fi

  local msg
  case "$kind" in
    stdout) msg="$(compare_hash  "$golden_path" "$produced")" ; rc=$? ;;
    *)      msg="$(compare_table "$golden_path" "$produced" "$DEFAULT_RTOL" "$tolcol" "$maxfrac")" ; rc=$? ;;
  esac
  if [ "$kind" = "table" ]; then
    local xm
    for x in $extras; do
      if [ -e "$out.$x.out" ] || [ -e "$EXPECTED/$gold.$x.tsv.gz" ]; then
        if [ ! -e "$out.$x.out" ]; then
          msg="$msg
    no $x output was written"; rc=1
        else
          xm="$(compare_table "$EXPECTED/$gold.$x.tsv.gz" "$out.$x.out" "$DEFAULT_RTOL")" || { msg="$msg
    $x output:
$xm"; rc=1; }
        fi
      fi
    done
  fi
  # <out>.pairwise.out (2.3.0): compared with <case>.pairwise.tsv.gz; a case
  # with no golden of that name must not write one
  if [ "$kind" = "table" ]; then
    local pg="$EXPECTED/$name.pairwise.tsv.gz"
    if [ -e "$out.pairwise.out" ] || [ -e "$pg" ]; then
      if [ ! -e "$out.pairwise.out" ]; then
        msg="$msg
    no pairwise output was written"; rc=1
      else
        xm="$(compare_table "$pg" "$out.pairwise.out" "$DEFAULT_RTOL" "" 0 1e-12)" || { msg="$msg
    pairwise output:
$xm"; rc=1; }
      fi
    fi
  fi
  if [ $rc -eq 0 ]; then
    printf "  ok    %-18s\n" "$name"; PASS=$((PASS+1))
  else
    printf "  FAIL  %-18s\n" "$name"; [ -n "$msg" ] && echo "$msg"
    FAIL=$((FAIL+1)); FAILED_CASES+=("$name")
  fi
}

# ---------------------------------------------------------------------- main
if [ "$LIST" = 1 ]; then printf '%s\n' "${CASE_NAMES[@]}"; exit 0; fi

# A MinGW build is divstats.exe -- mingw-w64's g++ appends the suffix whatever
# -o says, and src/Makefile names its target to match. Fall back only when the
# plain name is absent, so a Unix build and an explicit --bin are unaffected.
if [ ! -x "$BIN" ] && [ -x "$BIN.exe" ]; then BIN="$BIN.exe"; fi

if [ ! -x "$BIN" ]; then echo "no binary at $BIN (run make first)" >&2; exit 2; fi
if [ ! -f "$CORE" ]; then echo "missing fixture $CORE" >&2; exit 2; fi

echo "divstats regression suite"
echo "  binary : $BIN"
echo "  rtol   : $DEFAULT_RTOL"
build_fixtures

for i in "${!CASE_NAMES[@]}"; do
  if [ ${#SELECT[@]} -gt 0 ]; then
    keep=0; for s in "${SELECT[@]}"; do [ "$s" = "${CASE_NAMES[$i]}" ] && keep=1; done
    [ $keep = 1 ] || continue
  fi
  run_one "$i"
done

echo "  ---"
printf "  %d passed, %d failed, %d skipped\n" "$PASS" "$FAIL" "$SKIP"
if [ "$FAIL" -gt 0 ]; then printf "  failed: %s\n" "${FAILED_CASES[*]}"; exit 1; fi
exit 0
