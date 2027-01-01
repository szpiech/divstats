# divstats
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24692415.svg)](https://doi.org/10.5281/zenodo.24692415)

Window-based diversity statistics for genetic data analysis.

Computes nucleotide diversity, segregating sites, Tajima's *D*, Fay & Wu's
*H*, extended haplotype homozygosity and *k*-haplotype variants of π and EHH,
in windows defined either by a number of SNPs or by physical distance.

## Version

    divstats --version        # prints e.g. 2.3.0 on stdout, exits 0

## Build

    cd src && make

Requires a C++ compiler and zlib. Nothing in the Makefile needs editing — the
platform is detected from `uname`, and the x86 codegen flags are applied only
on x86. Other targets:

    make check      build, then run the regression suite
    make clean      remove objects and the binary
    make install    install to $(PREFIX)/bin   (default /usr/local)
    make info       print the detected platform and flags

Any variable can be overridden on the command line:

    make CXX=clang++ OPT="-O2 -g"
    make install PREFIX=$HOME/.local

### Windows (MSYS2 / MinGW64)

divstats builds as a native Windows binary with the MinGW-w64 toolchain under
[MSYS2](https://www.msys2.org/). From a **MINGW64** shell:

    pacman -S --needed make gawk gzip tar bzip2 curl diffutils coreutils \
                       mingw-w64-x86_64-gcc mingw-w64-x86_64-zlib \
                       mingw-w64-x86_64-libsystre mingw-w64-x86_64-libtre
    cd src && make

`uname -s` reports `MINGW64_NT-…` there, which selects `lib/mingw64` and
produces **`divstats.exe`**. zlib and threads come from the toolchain, and
libgcc/libstdc++ are linked statically so the executable runs from `cmd.exe`
or PowerShell with MSYS2's `bin` off `PATH`.

libsystre is not optional. mingw-w64 ships no `regex.h`, and htslib's
`hts_expr.c` includes it unconditionally — the first Windows build stopped
there. divstats does reach those symbols (`hts_expr.o` is pulled into the
link), so `-lsystre -ltre` is on the link line, along with `-lws2_32` for the
`recv`/`send` htslib references even with libcurl disabled.

No archive is committed for this platform yet, so the first build will stop
and ask for one:

    ./lib/build_htslib.sh        # detects mingw64; needs curl and tar

Two things worth knowing:

- **Output is always LF**, on Windows as elsewhere. A stream in text mode
  would write CRLF and the same input would then produce byte-different
  results on different platforms, which is not a property a tool should have
  when its output *is* the result. Input files may use either convention.
- `.gitattributes` pins the working tree to LF. Without it a Windows checkout
  can convert the shell scripts to CRLF, and bash then fails on the test
  harness itself with `$'\r': command not found`.

### htslib

htslib is vendored as a prebuilt static archive, one per platform, at
`lib/<platform>/libhts.a`. An archive is committed for each platform it has
been built on so far; to see whether yours is covered:

    make info          # prints the detected platform and whether libhts.a is there
    ls lib/*/libhts.a  # what is committed

If it is missing, `make` stops with that path and the command to produce it
rather than a page of undefined symbols:

    ./lib/build_htslib.sh              # platform detected from uname
    ./lib/build_htslib.sh linux 1.21   # or state it explicitly

The script fetches the htslib **release tarball** (the GitHub tag archive
lacks the generated `configure`), builds it with `-fPIC` and without
bzip2/lzma/libcurl/libdeflate — CRAM features divstats does not use, so
nothing beyond zlib is needed — writes `lib/<platform>/libhts.a` and refreshes
`include/htslib/`. Commit the result so nobody on that platform has to repeat
it.

`-fPIC` matters even though the archive is static: current Linux toolchains
link executables as PIE by default, and a PIE link rejects the absolute 32-bit
relocations that non-PIC code emits, with an error naming htslib objects
rather than the cause.

Either script can check an existing archive:

    ./lib/check_htslib.sh lib/linux/libhts.a

which verifies both properties — nothing needed beyond zlib, and no absolute
relocations outside debug sections. `build_htslib.sh` runs it on what it
produces and CI runs it on what is committed, because those are different
claims. It reads ELF on any host, so a Linux archive can be checked from
macOS; `llvm-readelf` is enough where `readelf` is absent.

A committed archive is tied to the toolchain and C library it was built
against. If one is present for your platform but linking fails, rebuild it
locally with the same script; the headers are platform-independent and do not
need regenerating.

## Input

One chromosome per run, sorted by position, biallelic sites.

- `--vcf FILE` — VCF, bgzipped VCF, or BCF. The format is detected from the
  file; there is no separate flag. `GT` may sit anywhere in `FORMAT`.
- `--tped FILE` — transposed PLINK. Note the missing-allele encodings differ
  between the two readers: VCF uses `.`, TPED uses `-9`.
- `--hemi` — one haplotype per sample instead of two.

Multi-chromosome and unsorted input are refused with a diagnostic rather than
analysed incorrectly.

## Populations

    --popmap pops.tsv                    # sample name, population label
    --populations P1,P2,P3               # which populations, in this order

`--popmap` assigns the samples of a VCF to populations, and every requested
statistic is computed for each population **as if divstats had been run on a VCF
holding only that population's samples**. The table gains a leading
`population` column, with one row per window and population, by window and then
in the order of `--populations`. Windows are shared by all populations, and
`nSNPs` counts every record of the window for every population, including
records where that population is monomorphic or entirely missing.

The map has one sample per line, name then label, separated by spaces or tabs,
no header. CRLF and LF line endings are both accepted, blank lines are skipped,
and `#` and `"` are ordinary characters. A line with other than two fields, a
sample listed twice, and a map with no sample are errors, reported with the file
name and line number. A label may contain anything except whitespace and the
characters `,`, `=` and `:` — they separate the values of `--populations` and
`--target-n`, and `:` is kept for naming pairs of populations later. Every line
of the map is checked, including samples that are not in the VCF.

Samples of the VCF that are not in the map are ignored; the run log gives their
number. Samples of the map that are not in the VCF give one warning. The
genotypes of samples that are not computed are not examined. Without
`--populations` every population of the map is computed, in order of first
appearance; a population that is computed and has no sample in the VCF is an
error.

`--popmap` needs `--vcf` (a TPED file has no sample names) and cannot be
combined with `--sweepfinder`. `--hemi`, `--partition`, `--ehh`, `--pik`,
`--window-n-sub`, `--no-sfs-sub` and `--threads` work as without a map, per
population; the output is the same for any number of threads. `--map` serves all
populations.

Two optional files describe the data without a statistic:

- `--nsites` writes `<out>.sites.out` (`chr start end nsites`): the number of
  records in each window, whatever their genotypes; 0 in an empty window.
- `--missing` writes `<out>.populations.out` (`population n_individuals
  missing_fraction`): the samples of each population found in the VCF, and the
  fraction of its gene copies that are missing over all records of the input.
  Without `--popmap` there is one row, `all`. The fraction has 10 significant
  digits, or `--precision` digits when that is more.

Example, with each population given its own sample size:

    divstats --vcf region.vcf --popmap pops.tsv --populations P1,P2,P3 \
             --bp --winsize 50000 --winstep 50000 --length 20000000 \
             --pi --s --d --h --target-n P1=8,P2=8,P3=2 --nsites --missing --out region

## Pairwise statistics

    --dxy --fst --dmin --dmin-geno --dmin-hap-geno --dmin-geno-called
    --pairs all                          # or --pairs P1:P3,P2:P3

Six statistics between two populations of the `--popmap` map. They are written
to `<out>.pairwise.out`, one row per window per pair, and need `--popmap` and
`--vcf`. Nothing in `<out>.divstats.out`, `<out>.sites.out` or
`<out>.populations.out` changes when they are added.

**Every called gene copy is used.** Pairwise statistics are not projected:
`--target-n` (and `--window-n-sub`, `--no-sfs-sub`) do not apply to them, and
they never change the sample size, the `nSNPsUsed` column or the windows of the
other statistics. A population with one diploid individual is allowed.

For a pair A:B and a window with records *i* (each record counts, including
those that are monomorphic or missing in the pair), n<sub>A</sub> is the number
of called copies of A at the record and ℓ the window length in bp:

| flag | column | definition |
|---|---|---|
| `--dxy` | `dxy` | Σ<sub>i</sub> d<sub>i</sub> / ℓ, where d<sub>i</sub> is the mean number of differences between a called copy of A and one of B (0 when either has no called copy) |
| `--fst` | `fst` | Hudson's *F*<sub>ST</sub> as a ratio of window sums, (Σ between − within) / (Σ between), as scikit-allel's `windowed_hudson_fst`. A record adds to the numerator only if both populations have at least two called copies, and to the denominator if both have at least one. Can be negative |
| `--dmin` | `dmin` | smallest, over every pair (copy of A, copy of B), of the number of records where both are called and differ, divided by ℓ. Depends on phase |
| `--dmin-geno` | `dminG` | smallest, over every pair of individuals, of the number of records where they are opposite homozygotes (0/0 and 1/1), divided by ℓ. Needs no phase |
| `--dmin-hap-geno` | `dminH` | smallest, over every pair (copy of A, individual of B), of the number of records where the copy's allele is absent from the individual's genotype, divided by ℓ. Phase of A only |
| `--dmin-geno-called` | `dminGc` | as `dminG`, but each pair's count is divided by the number of records where both genotypes are called, and the smallest such fraction is reported. A fraction of records, not per bp |

A genotype is called when both alleles are called; `0/.`, `./1`, `.` and a
haploid call in a diploid sample are missing genotypes, but their called copy
still counts for `dxy`, `fst`, `dmin` and, as a copy of the first population,
`dminH`. With `--hemi` each individual has one copy, and in the dmin family it
is treated as homozygous for that allele, so `dmin`, `dminG` and `dminH` are
equal.

**Windows and ℓ.** Rows use exactly the windows of `<out>.divstats.out`,
including the last window, empty windows, `--length` and `--win-anchor 1`. Under
`--bp`, ℓ is `--winsize` for every window (including a partly filled last
window); under `--sites`, ℓ is `end` − `start` + 1. A window with no record
gives `dxy`, `dmin`, `dminG` and `dminH` 0, and `fst` and `dminGc` `nan` (or
the `--na-string` token). `fst` is also `nan` when the denominator sum is 0,
and `dminGc` when no pair of individuals has a record where both genotypes are
called.

**Pairs.** `--pairs all` (the default) is every pair of the chosen
populations, the earlier one first: for `--populations P1,P2,P3`, P1:P2, P1:P3
and P2:P3. A list, `--pairs P1:P3,P2:P3`, gives the pairs in that order; both
orders of a pair may be listed. Only `dminH` depends on the order within a pair:
`dxy`, `fst`, `dmin`, `dminG` and `dminGc` of A:B and B:A are equal. A
population paired with itself, a pair listed twice, a population that is not
in the map or not chosen, and `all` inside a list are errors; `--pairs` needs a
pairwise statistic, and `all` needs at least two chosen populations.

**Phase.** `dmin` and `dminH` read the copies of a genotype in the order the
VCF writes them, whatever the separator (`|` or `/`), as `--pik` and EHH do.
When they are requested and the input has heterozygous genotypes written with
`/` in the populations they use, divstats warns once on stderr, gives the count
in the run log, and computes the values as above; the exit status stays 0.

**`--partition`** cannot be combined with pairwise statistics (an error;
`--partition 0` is fine).

**`<out>.pairwise.out`**

    chr  start  end  pop1  pop2  <requested columns, in the order dxy fst dmin dminG dminH dminGc>

Tab-separated, LF endings, rows by window and then by pair. `start` and `end`
are those of `<out>.divstats.out`. Numbers are printed with `%g` and
max(10, `--precision`) significant digits, trailing zeros dropped (so `0.125`
stays `0.125`), and an exact zero is written `0`.

A typical call:

    divstats --vcf region.vcf --popmap pops.tsv --populations P1,P2,P3 --pairs all \
             --bp --winsize 50000 --winstep 50000 --pi --s --d --h \
             --target-n P1=8,P2=8,P3=2 --dxy --fst --dmin-geno --dmin-geno-called \
             --nsites --missing --out region

The run log gets a `pairwise statistics:` block (the columns, the pairs, and the
count of unphased heterozygous genotypes when `--dmin` or `--dmin-hap-geno` is
requested) and an `output:` line for the file.

## Performance

Parsing dominates a typical run, and it is mostly the cost of turning VCF
text into records — work that does not divide across threads. **BCF input is
substantially faster and produces byte-identical output.** On a 400-haplotype
× 50,000-site file, 500 windows of 100 SNPs, 4 threads:

| input | parse | total |
|---|---|---|
| plain gzip VCF | 0.222 s | 0.348 s |
| bgzipped VCF | 0.222 s | 0.328 s |
| BCF | 0.067 s | 0.203 s |

Convert once with `bcftools view -O b -o data.bcf data.vcf.gz`.

`--pik` cost per window scales with the square of the number of *distinct*
haplotypes in that window, so it is far cheaper on data with missing
genotypes (which exclude a haplotype from the spectrum) than on complete
data, and it grows quickly with window width.

Genotypes are held two bits per site rather than one byte, so the matrix is
`nhaps × nloci / 4` bytes: 4.8 MB for 400 haplotypes × 50,000 sites, and
4.7 GB rather than 18.6 GB for 2,000 haplotypes × 10M sites. `--threads`
covers both the statistics and htslib's decoder, but the decoder only
parallelises BGZF inflation — it does nothing for a plain-gzip VCF, and even
for BGZF it is a few percent, because the text parse is serial.

The `--dmin` family (`--dmin`, `--dmin-geno`, `--dmin-hap-geno`,
`--dmin-geno-called`) works on bit masks over the records of one window, and
each thread holds the masks of every population that takes part in a pair.
One population with *c* gene copies (2 per diploid individual, 1 with `--hemi`),
*n* individuals and *r* records in the window takes

    (2·c + 3·n) × ⌈r / 64⌉ words of 8 bytes

so very long windows of many samples need a lot of memory: a population of
2,000 diploids (c = 4,000, n = 2,000) over a window of 10<sup>6</sup> records
takes 14,000 × 15,625 × 8 bytes ≈ 1.75 GB (1.6 GiB), per thread, for that
population alone. Use fewer `--threads` or narrower windows if this is a
limit. `--dxy` and `--fst` need no masks.

The time of the `--dmin` family is proportional to (copies of A) × (copies of B) ×
records per window, summed over windows, for each pair, so strongly overlapping
windows (a `--winstep` much smaller than `--winsize`) cost proportionally more.

## Windows

    --sites --winsize 100 --winstep 100     # 100 SNPs, tiling
    --bp --winsize 10000 --winstep 1000     # 10 kb, sliding

### Where `--bp` windows start: `--win-anchor`

Window *k* starts at *k*·`--winstep` + *A*, where *A* is `--win-anchor`, and
covers `--winsize` positions from there:

| `--winsize 50000 --winstep 50000` | window 0 | window 1 | site 49999 | site 50000 | site 50001 |
|---|---|---|---|---|---|
| `--win-anchor 0` (default) | 0–49999 | 50000–99999 | window 0 | window 1 | window 1 |
| `--win-anchor 1` | 1–50000 | 50001–100000 | window 0 | **window 0** | window 1 |

Anchor 0 is what every earlier version did. Anchor 1 is the convention of ADZE
and DSTAR: a site at a multiple of the window size is in the window that ends
there. The two put a site in different windows only when it lies on a window
boundary, at a multiple of `--winstep` or at a multiple of `--winstep` plus
`--winsize` (for equal size and step: a multiple of the window size). `start`
and `end` show the window's first and last position either way. Anchor 1 is
exactly anchor 0 on the input with every position reduced by 1; it needs
`--bp`. A record at position 0 (which anchor 0 accepts) is an error with anchor
1, since it lies before the first window. With the same call and
`--win-anchor 1`, the example above writes the same 400 rows, windows 1–50000,
…, 19950001–20000000.

For example, to use the ADZE/DSTAR convention on a 20 Mb region:

    divstats --vcf region.vcf --bp --winsize 50000 --winstep 50000 \
             --length 20000000 --win-anchor 1 --pi --s --d --out region

### The last window and `--length`

The window holding the last record is written, so a table can have one row more
than 2.1.0 wrote (at most one; every earlier row is unchanged):

- under `--bp` the last window has its full width, even when the data stop
  before its end, and the first window that reaches the last site is the one
  added: with overlapping windows (`--winstep` < `--winsize`) later windows that
  also contain the last site are not written, and with `--winstep` > `--winsize`
  nothing is added when the last site falls between two windows;
- under `--sites` the added window holds the records that remain, so `nSNPs` and
  `nbps` can be smaller than the others; drop it with `nSNPs < winsize` if only
  full windows are wanted. Partitions and EHH sub-windows keep their places in
  the full window and use the records that exist;
- one record gives one row.

Without `--length`, windows before the first site are not written.
**`--length N`** (with `--bp`) writes every window of the region from position 0
(1 with anchor 1) to `N`, so empty windows before the first and after the last
site are written too: with 50 kb windows `--length 20000000` gives 400 rows. If
`N` is not a multiple of the step the last window runs past the region with its
full width. A site at exactly `N` is accepted with anchor 0 (it adds a window)
and lies in the last window with anchor 1; a site past `N` is an error.

Results made with and without the last window must not be mixed.

### Genetic distance

`--ehh` places its sub-windows by physical position, and does **not** need a
genetic map — earlier versions required `--map` or `--pmap` for any EHH
calculation and then ignored the map entirely. `--ehh-cm` is the placement that
uses it: widths are in the map's own units (normally cM), so they are
comparable between regions of differing recombination rate, and a fixed genetic
width covers fewer base pairs inside a recombination hotspot.

The two centre their sub-windows differently: `--ehh` on the window's
coordinate midpoint, `--ehh-cm` on the genetic midpoint of the window's first
and last SNP. `--ehh-cm` is not computed per partition.

`--partition a b c` splits each window into sub-windows. The values are in
the same units as `--winsize` — SNP counts under `--sites`, base pairs under
`--bp` — and must sum to `--winsize` in both modes. Sub-windows tile the
window with no gap or overlap, in order, and the statistic columns are
suffixed `_A`, `_B`, … in that order. The span each suffix covers is written
to `<out>.divstats.log`. Under `--bp`, partition *j* of a window holds exactly
the records at its own positions, whatever the anchoring. (Before 2.2.0 the
partition columns of a window holding the first record of the input outside its
first partition could be `nan` or wrong.)

## Statistics

| flag | column(s) | meaning |
|---|---|---|
| `--pi` | `pi` | mean pairwise differences, summed over the window's sites (not per bp) |
| `--s` | `S` | segregating sites (fractional when subsampling) |
| `--d` | `D` | Tajima's *D*; `nan` where `S` < 1, see below |
| `--h` | `H` | Fay & Wu's *H* |
| `--pik k [k…]` | `pik` | π among the *k* most frequent haplotypes |
| `--ehh w [w…]` | `ehh<w>` | EHH in sub-windows of *w* SNPs (`--sites`) or *w* bp (`--bp`) |
| `--ehhk k w [w…]` | `ehhk<k>_<w>` | EHH among the *k* most frequent haplotypes |
| `--ehh-cm w [w…]` | `ehhcm_<w>` | EHH in sub-windows *w* wide in genetic distance; requires `--map` |

With `--partition`, each statistic also appears per partition, suffixed `_A`,
`_B`, … in partition order. What each suffix covers is recorded in
`<out>.divstats.log` — it is not recoverable from the table.

### Tajima's *D* requires at least one segregating site

`D` is written as the na-string in any window whose `S` is below 1.

Subsampling makes `S` an *expected* count — the number of sites still
polymorphic after projecting to the run's sample size — so a window can report
`0 < S < 1`, which a whole-number count cannot produce. `D` is not merely
noisy there. Its numerator is linear in `S` while its denominator grows as
`sqrt(S)`, so the value is systematically shrunk toward zero by

    D(S) / D(S=1) = sqrt(S) * sqrt(e1 / (e1 - e2*(1 - S)))

exactly — the allele-frequency terms cancel, so the attenuation depends only
on `S` and the sample size. A window holding a third of an expected
segregating site would otherwise report a `D` at about 58% of what that one
site gives, in the same column as windows carrying hundreds of sites.

`S`, `pi` and `H` are still reported for these windows, so they remain
distinguishable from empty ones — filter on `S` if you want them back. Nothing
changes without subsampling, where `S` is a whole number and `S < 1` means
`S = 0`. On projected data the rule is rare: roughly 0.1% of windows at 5%
missing genotypes and 1.1% at 25%, and none once windows average ten or more
segregating sites.

`H` here is the unnormalised *π* − *θ*<sub>H</sub> and `pi` does not involve
`S`, so neither is affected by this rule.

## SweepFinder2 export

    --sweepfinder

Writes `<out>.sweepfinder.out` (`position`, `x`, `n`, `folded`) and exits. `n`
is the number of haplotypes observed at each site, so it varies with local
missingness. `folded` is always 0, meaning the ALT allele is assumed to be
derived — divstats has no outgroup and cannot check this. Sites with no called
genotype are omitted.

## Sample size

Every window's spectrum is projected to **one sample size shared by the whole
run**, reported in the `nhaps` column. Before 2.0.0 each window was projected
to its own minimum observed sample size, so `n` varied with local missingness
and π, S, *D* and *H* were not comparable between windows — and `n` was not in
the output, so nothing downstream could detect it.

The default is the largest `n` reachable by **99.9% of sites**. Taking the
largest reachable by *every* site instead lets the single worst-covered site
set `n` for the whole run — on data with a coverage tail that can cost more
than half the sample for the sake of a handful of sites. Up to 0.1% of sites
are therefore excluded, and the exclude-nothing value is printed so it can be
restored exactly:

    Projecting every window to n = 6 haplotypes (1998 of 2000 sites usable, 99.90%).
      n = 4 would exclude no site; --target-n sets either explicitly.

Files with fewer than 1000 sites are unaffected — 0.1% rounds to zero sites, so
nothing is dropped on a fraction too small to resolve.

`--target-n N` projects to `N` instead and excludes sites observed in fewer
than `N` haplotypes — they cannot be projected upward. Whenever any site is
excluded, including under the default, the number that actually contributed
appears in an `nSNPsUsed` column.

With `--popmap` each population has its own sample size: `--target-n N` applies
to every population (and is an error if a population has fewer than `N`
haplotypes), and `--target-n P1=8,P2=8,P3=2` gives each its own, `N` at least 2;
a population not listed gets the default rule, applied to its own called
copies. `nSNPsUsed` appears for every row when any population has a site
excluded, and equals `nSNPs` for a population with none. If the default rule
gives fewer than 2 for any population, the run stops and names it — list it
explicitly (`--target-n P4=2`).

The sample size must be at least 2, since no spectrum statistic is defined
for fewer haplotypes. If more than 0.1% of sites are observed in fewer than 2
haplotypes, the default resolves to 0 or 1 and divstats stops with an error
that lists the fraction of sites usable at several values of `n`. Choose one
with `--target-n`. Up to 2.0.0 such a run went ahead: a default of 0 was
treated as `--window-n-sub`, nearly every window held a site with nothing
called, and π, *D* and *H* were `nan` and `S` was 0 in almost every window.
`--target-n` below 2 is refused for the same reason. This applies only when
`--pi`, `--s`, `--d` or `--h` is requested.

`pi`, `S` and `H` are sums over the sites of a window. When sites are
excluded, each is multiplied by `nSNPs / nSNPsUsed`, so it estimates the sum
over every site in the window and does not fall as missingness rises. This
assumes the excluded sites resemble the kept ones, which holds when
missingness is unrelated to genotype. The value before rescaling is
`pi * nSNPsUsed / nSNPs`. Tajima's *D* is not rescaled. It is computed from
the raw π and `S`, because its variance term treats `S` as the number of
segregating sites actually observed. Partition columns are rescaled by
their own usable-site counts.

`--window-n-sub` restores the pre-2.0.0 per-window minimum. It maximises each
window's `n` in isolation, but the windows are then not comparable.
`--const-n-sub` is accepted and does nothing; it is the default.

With `--no-sfs-sub` nothing is projected and `nhaps` reports the full sample
size. For statistics that do not use the spectrum (EHH and its variants),
`nhaps` is likewise the full sample size, since those use every haplotype.

## Missing data

Per-site sample size varies with missingness, so windows are not directly
comparable unless the sample size is held fixed. divstats projects each
site's spectrum to one sample size for the whole run by hypergeometric
subsampling (see [Sample size](#sample-size)).

- default: project to the largest `n` reached by 99.9% of sites
- `--target-n N`: project to `N`, excluding sites observed in fewer than `N`
  haplotypes, with `pi`, `S` and `H` rescaled for the excluded sites
- `--window-n-sub`: project each window to its own minimum (the pre-2.0.0
  default), so windows are not comparable
- `--no-sfs-sub`: no projection. Each site's derived-allele count is placed
  in a spectrum of the full sample size. This treats missing alleles as
  ancestral, which lowers the derived-allele frequency at every site with a
  missing genotype and distorts π, `S`, *D* and *H*
- `--const-n-sub`: accepted and does nothing (it is the default)

Only `pi`, `S`, `D` and `H` are affected. EHH and `pik` are not, but `pik`
uses only haplotypes with no missing allele anywhere in the window, so it is
undefined in most windows once missingness is high.

## Output

Tab-separated, to `<out>.divstats.out`:

    [population]  chr  start  end  nbps  nSNPs  nhaps  [nSNPsUsed]  <statistic columns…>

Under `--bp`, `start`/`end` are the window's bounds (not the positions of its
first and last SNP) and `nbps` is the window width; under `--sites` they are the
positions of the window's first and last SNP. `nSNPs` is the number of records
in the window. `population` is present only with `--popmap`. Undefined
statistics are written as `nan` (see `--na-string`). `--nsites` and `--missing`
add `<out>.sites.out` and `<out>.populations.out` (see
[Populations](#populations)); both have a header line and LF endings.

## Run log

Every run writes `<out>.divstats.log` alongside the table: version, timestamp,
the full command line, input and window parameters, the subsampling target,
and — when `--partition` is used — a legend giving the span each column suffix
covers:

    partitions: --partition 25 50 25
      Column suffixes _A, _B, ... index the partitions below, in order.
      Spans are relative to the start of each window, not to the chromosome.
      _A  SNPs 1 to 25 of each window  (width 25)
      _B  SNPs 26 to 75 of each window  (width 50)
      _C  SNPs 76 to 100 of each window  (width 25)

With `--popmap` the log also holds a table of the populations (individuals,
haplotypes, target `n`, the largest `n` every site reaches, and the sites
excluded), the number of samples in the VCF but not in the map and in the map
but not in the VCF, and each extra file written. `--win-anchor 1` and `--length`
are recorded.

This is a separate file rather than `#` comment lines in the table so that
`pd.read_csv(path, sep='\t')` keeps working with no extra arguments.

## Precision

    --precision 12

Significant digits per statistic. The default, 6, is what every previous
version emitted, so output is unchanged unless you ask. Accepts 1–17; a
double carries at most 17.

## Getting help

    divstats --help        # grouped option list with examples; exits 0
    divstats --version     # version to stdout; exits 0
    divstats               # usage; exits 1

Options are grouped under *Input*, *Populations*, *Windows*, *Statistics*,
*Pairwise statistics*, *Sample size and missing data*, *Output* and *Other*,
in that order, with worked examples after the list.

## Progress

Runs print a line to stderr at each 10% of windows completed, but only once a
run has been going for two seconds — short runs stay quiet. Output goes to
stdout and the output file, so progress can be discarded with `2>/dev/null`
without losing anything.

## Reproducibility

Statistics changed in 2.0.0 for any input with missing genotypes — see
`CHANGELOG.md`. Do not pool output across that boundary. In 2.1.0, π, `S`
and *H* changed again wherever the projection excludes sites, and *D* where
the target equals the full sample size. In 2.2.0 tables gain the window of the
last site, and the partition columns of windows that hold the first record
outside the first partition changed; do not pool output across that boundary.
`divstats --version`
prints the version on stdout, and every run also records it in
`<out>.divstats.log`, so keep one or the other with your results.

## License

GPLv3. See `LICENSE.md`.
