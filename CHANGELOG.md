# Changelog

## 2.3.0

Pairwise statistics between populations. No existing output changes.

### New

- **`--dxy`, `--fst`, `--dmin`, `--dmin-geno`, `--dmin-hap-geno` and
  `--dmin-geno-called`** compute absolute divergence, Hudson's *F*<sub>ST</sub>
  and the minimum-distance family (`dmin`, `dminG`, `dminH`, `dminGc`) between
  two populations of the `--popmap` map.
- **`--pairs all`, or `--pairs POP:POP,...`**, chooses the population pairs used
  by every pairwise statistic. Only `dminH` depends on the order within a pair.
- **`<out>.pairwise.out`** holds the values, one row per window per pair
  (`chr start end pop1 pop2` and one column per requested statistic). The run
  log gains a `pairwise statistics:` block, and divstats warns when `--dmin` or
  `--dmin-hap-geno` read heterozygous genotypes written with `/`.
- **Command-line errors** for the new flags are all reported before divstats
  exits, not just the first; for one `--pairs` value they come in the order of
  its entries.

### Cost

- **Memory of the `dmin` family** (`--dmin`, `--dmin-geno`, `--dmin-hap-geno`,
  `--dmin-geno-called`) grows with the number of records in a window, per
  thread: (2·c + 3·n) × ⌈r / 64⌉ words of 8 bytes for a population of *c* gene
  copies and *n* individuals over *r* records. See "Performance" in the README
  for the formula and an example; use fewer `--threads` or narrower windows for
  very long windows of many samples. `--dxy` and `--fst` need no masks.
- **Time of the `dmin` family** is proportional to (copies of A) × (copies of
  B) × records per window, summed over windows, for each pair, so strongly
  overlapping windows (`--winstep` much smaller than `--winsize`) cost
  proportionally more.

### Compatibility

- No existing output changes: `<out>.divstats.out`, `<out>.sites.out` and
  `<out>.populations.out` are byte for byte those of 2.2.0 with or without the
  new flags, and a command line without them behaves as in 2.2.0.
- Pairwise statistics use every called gene copy and ignore `--target-n`
  (and `--window-n-sub`, `--no-sfs-sub`). `--partition` is refused with them.

## 2.2.0

Populations, and the window of the last site. Without `--popmap`, every 2.1.0
command line works and writes the same rows, plus at most one added last row.

### New

- **`--popmap FILE`** assigns samples to populations (two columns, sample and
  label), and **`--populations A,B,C`** chooses which are computed and in what
  order. Every statistic is computed for each chosen population exactly as if
  divstats had been run on a VCF holding only that population's samples; the
  table gains a leading `population` column, with one row per window and
  population. Labels may not contain `,`, `=` or `:`.
- **`--target-n POP=N,...`** gives each population its own sample size; a
  population not listed gets the default rule, applied to its own called
  copies. A plain integer still applies to every population.
- **`--nsites`** writes the number of records in each window to
  `<out>.sites.out`. **`--missing`** writes the individuals and the fraction of
  missing gene copies of each population to `<out>.populations.out`.
- **`--length N`** makes `--bp` windows cover a whole region, including empty
  windows before the first and after the last site.
- **`--win-anchor 1`** starts `--bp` windows at 1 instead of 0, as ADZE and
  DSTAR do, so a site at a multiple of the window size is in the window that
  ends there. `start` and `end` are the input's coordinates either way. A
  record at position 0 is an error with anchor 1 (anchor 0 accepts it).

### Changed

- **The window holding the last site is now written.** 2.1.0 wrote only
  windows ending before the last site, so the last window was usually dropped.
  A run now has at most one added row and every earlier row is unchanged. With
  overlapping windows (`--winstep` < `--winsize`) only the first window that
  reaches the last site is added, not every later window that also contains it.
  Under `--sites` the added window holds the records that remain, so its
  `nSNPs` can be below `--winsize`; drop it with `nSNPs < winsize` if you need
  full windows only. With `--winstep` > `--winsize` no row is added when the
  last site falls between two windows. An input of one record now gives one row.
- **A refused run leaves existing output files untouched.** Output files are
  now created only after every check has passed, and whether each can be
  written is tested before any data are read (without truncating it). 2.1.0
  opened `<out>.divstats.out` early, so a run that stopped on an error before
  the computation (a bad option, an unreadable or inconsistent input, an
  unwritable `--out`) truncated or emptied a file of that name from an earlier
  run, or left a new empty one. Scripts should check the exit status (1 on an
  error) and not the presence of a file. `--sweepfinder` likewise no longer
  leaves an empty `<out>.divstats.out`.
- A record at position 0 is refused under `--win-anchor 1` (listed above);
  the error text of an output file that cannot be opened is as in 2.1.0.

### Fixed

- **`--partition` under `--bp` could report `nan` or a wrong value in the
  partition columns** of a window that holds the first site of the input
  outside its first partition, and the result could differ between runs. The
  search for a partition's records restarted from index -1 after an empty
  partition and read outside the data. Whole-window columns were never
  affected.

### Compatibility

- This is 2.2.0 rather than 3.0.0 because no value that 2.1.0 writes changes,
  except the partition columns of the windows where 2.1.0 read outside its
  data; existing tables gain a row, and options are added. 2.1.0 itself
  changed statistic values in a minor release.
- Do not mix results made with and without the last window, or partition
  columns from before and after the fix.

## 2.1.0

**`pi`, `S` and `H` change value whenever the projection excludes sites**, that
is, under `--target-n` above the smallest per-site sample size, and under the
default when it drops its 0.1% of sites. Tajima's *D* does not change. Output
on data with no missing genotypes, or where no site is excluded, is unchanged.

### Changed

- **Window sums are rescaled for excluded sites.** `pi`, `S` and `H` are sums
  over the sites of a window, so excluding sites below the target sample size
  lowered them in proportion to local missingness. Each is now multiplied by
  `nSNPs / nSNPsUsed`, and partition columns by their own usable-site counts.
  *D* is computed from the raw π and `S` before rescaling, because its
  variance term treats `S` as the number of segregating sites observed.
  Rescaling the inputs would push *D* away from zero, by up to a factor of
  about √(`nSNPs / nSNPsUsed`) in windows with few segregating sites.
  On the regression fixtures the change is at most 0.5% (`covtail-default`)
  and 12.4% (`target-n`), and every rescaled value equals the 2.0.0 value
  times `nSNPs / nSNPsUsed` to the printed precision.

### Fixed

- **A target equal to the full sample size did not exclude sites.**
  `sfs_window` used the filtered site list only when the target differed from
  the number of haplotypes. At a target equal to it, every site in the window
  went into the spectrum, including those excluded for missing genotypes,
  with their missing alleles counted as ancestral, while `nSNPsUsed` reported
  them as dropped. This affected `--target-n` set to the full sample size and
  the default whenever 0.1% or fewer of sites have a missing genotype. On the
  `missing` fixture at `--target-n 16`, π moved by up to 17% in either
  direction. The new `target-n-full` case checks it against a direct
  calculation.
- **A default sample size below 2 ran silently.** When more than 0.1% of sites
  are observed in fewer than 2 haplotypes, the default target resolves to 0 or
  1. Because `TARGET_N == 0` is also how `--window-n-sub` requests the
  per-window minimum, a default of 0 switched the run into that mode, and the
  startup message reported all sites as usable. Under heavy missingness nearly
  every window then held a site with nothing called, so π, *D* and *H* were
  `nan` and `S` was 0 in almost every window. divstats now stops with an error
  listing the fraction of sites usable at several values of `n`, and asks for
  `--target-n`. An explicit `--target-n` below 2 is refused too. Runs that
  request none of `--pi`, `--s`, `--d` and `--h` are not affected.
- **`S` was 0, not undefined, for fewer than 2 haplotypes.** π, θ_H, *D* and
  *H* returned `nan` for a spectrum with n < 2, but `S` returned 0, which reads
  as a measured absence of variation. All five are now undefined there. This
  can still occur under `--window-n-sub`.

### Documentation

- README "Missing data" described the 1.x behaviour (per-window minimum as the
  default, `--const-n-sub` as an option) and contradicted "Sample size". It now
  matches 2.0.0. It also said `--no-sfs-sub` lets each site contribute at its
  own sample size. In fact each site's derived count goes into a spectrum of
  the full sample size, which treats missing alleles as ancestral, as the
  `--help` text says.
- README "Output" said undefined statistics are written as `-999`. They are
  written as `nan` (see `--na-string`).
- `--help` for `--target-n` described the exclude-nothing default replaced in
  2.0.0. A comment in `divstats-main.cpp` described it too.
- The `--pi` entry in README "Statistics" now says π is summed over sites, not
  given per bp.

## 2.0.0

**Statistics computed on data with missing genotypes have changed value.**
Do not pool output from 1.0.0 with output from 2.0.0. If you have published
or archived divstats results, they were computed with the defects below and
should be regenerated.

The affected statistics are the SFS-derived ones — `pi`, `S`, Tajima's `D`,
Fay & Wu's `H`, and their partition columns. They change only when the SFS
subsampler runs, which is whenever an input has missing genotypes and
`--no-sfs-sub` was not given (subsampling is on by default). EHH statistics
(`ehh*`) and `pik` are unaffected. Output on data with no missing genotypes
at all is unchanged.

Measured on the regression fixtures, comparing each fix against the commit
before it, as maximum relative deviation per column:

| fix | π | S | D | H |
|---|---|---|---|---|
| hypergeometric population size | 18.8% | 16.7% | 69.6% | 6792% |
| fractional segregating sites | — | 10.0% | 58.4% | — |
| log-space subsampling weights | 12.6% | 14.1% | 55.4% | 534% |

The very large `D` and `H` figures are windows where the statistic sits near
zero, so a small absolute shift is a large relative one. Nucleotide diversity
moving by up to roughly 19% is the more representative headline.

### Fixed — correctness

- **Hypergeometric population size was off by one.** `subsample_sfs` took the
  population size from `sfs->size`, but the array spans indices `0..n`, so
  that value is `n+1`. Every weight was computed as if one extra ancestral
  chromosome were present, and projecting `n` onto `H = n` was not the
  identity. Fixing it requires two coupled changes — the population size and
  the loop bound, which was expressed in terms of it.
- **Fractional segregating-site counts were truncated to `int`.** When the
  SFS is subsampled its bin counts are fractional expectations, so `S` is
  fractional. The truncation discarded up to a whole site from the reported
  `S` column and from the value fed into Tajima's `D` as both numerator and
  variance term.
- **Subsampling weights are now computed in log space.** Forming each
  binomial coefficient separately was wrong twice over. It overflowed to
  `inf` for large cohorts — the *product* of two mid-range coefficients
  overflows long before `C(n,H)` does, and `inf/inf` is `nan`, so every SFS
  statistic came back `nan` at 1200 haplotypes with 5% missing data. It also
  invented probability mass: `nCk` rounds, and outside the hypergeometric
  support it returns 1 where the true coefficient is 0, so one 100-site
  window projected to 101.65 sites. The overflow threshold is
  platform-dependent (`long double` is 8 bytes on arm64 macOS, 80-bit on
  x86-64 Linux), which is why this reproduced on some machines and not
  others.

### Fixed — crashes and memory safety

- **A clean build of 1.0.0 segfaults on its most basic invocation.**
  `calc_stats` declared `sfs`, `partition_sfs` and `pik_hfs` uninitialized,
  assigned them inside conditional branches, and released all three
  unconditionally on every window iteration. The binary distributed with
  1.0.0 does not crash only because the indeterminate values happened to be
  benign under the compiler that produced it.
- **Heap over-read in `pi_k2`.** The loop collecting haplotype frequency
  classes was bounded by `k`, but `hfs->sortedCount` holds `hfs->size`
  entries — the number of distinct *counts*, which is generally far smaller
  than the number of distinct haplotypes that `k` is checked against. Any
  window where the distinct-count cardinality fell below `k` read past the
  allocation. Also fixes a `string[]` leak on one early-return path and a
  test of an uninitialized pointer in the same function.
- **The Makefile declared no header dependencies**, so editing a header left
  stale objects linked against the old declarations. This is not cosmetic:
  changing `segsites()` from `int` to `double` against a stale object
  produced a binary that read the return value out of the integer register
  and printed `S = 5.66e+07`. If you have built this tree incrementally
  after a header edit, assume your binary was mislinked.

### Fixed — interface

- **`--ehh-part` could never be used.** Its consistency check ran before the
  block that parses `--partition`, so it tested a variable that still held
  its initializer and always failed. The error message also named the wrong
  flag.
- The `--partition` count error reported the wrong variable in its "maximum
  allowed" message.

### Added

- **`make check`** — a golden-file regression suite (`tests/run_tests.sh`),
  23 cases, comparing numeric output column by column so a failure names the
  statistic that moved. Fixtures derive at run time from three small
  committed inputs, so it runs in a fresh clone; `test/` and `testing/` are
  untracked and absent from clones.

### Added -- input formats and performance

- **BCF support**, plus a single-pass reader. VCF, bgzipped VCF and BCF now
  read through htslib, which detects the format from the file itself. The old
  pair of functions read every input four times -- each counted records, closed
  the file and reopened it, and the map pass re-parsed CHROM and POS off lines
  the genotype pass had already read. Parsing is about 2.6x faster
  (1.02 s -> 0.40 s on 50,000 sites x 400 haplotypes) with byte-identical
  output. `GT` may now sit anywhere in `FORMAT`; it was previously assumed to
  be first, and `FORMAT=DP:GT` failed with a misleading allele-coding error.
- **Multi-chromosome and unsorted input are refused**, naming the offending
  record, instead of being analysed incorrectly.
- **Subsampling is about 44x cheaper.** The projection evaluated a weight for
  every input frequency bin, almost all of which are empty; it now visits only
  the bins that hold sites, which makes the cost independent of sample size.
  On 500 windows of 400 haplotypes with 2% missing data, the subsampling cost
  above the no-subsampling baseline falls from 12.23 s to 0.28 s -- total
  runtime 13.31 s to 1.36 s. Output is bit-identical.
- **`--pik k` is now usable for k >= 3.** Tie averaging enumerated every
  C(t,m) choice of tied haplotypes, which is intractable when most haplotypes
  in a window are unique. It has a closed form, so the cost no longer depends
  on k: on 40 haplotypes over 10 windows, k=5 goes from 10.09 s to 0.063 s,
  with identical output.

### Changed -- build

- **GSL is no longer required.** `gsl_combination` was its only use, in the
  tie enumeration the closed form replaces. 52 MB of vendored static libraries
  and 1.4 MB of headers are gone from the repository.
- **The vendored htslib is built `-fPIC`**, and an archive that is not is
  rejected. Current Linux toolchains link executables as PIE by default, and a
  PIE link cannot use the absolute 32-bit relocations non-PIC code emits — so
  a static archive built without `-fPIC` fails to link with an error naming
  htslib objects rather than the cause. `lib/check_htslib.sh` verifies both
  that and the zlib-only dependency; `build_htslib.sh` runs it on what it
  builds and CI on what is committed. Dropping `-g` at the same time took the
  macOS archive from 4.5 MB to 1.3 MB.
- **htslib is vendored** in its place, configured without
  bzip2/lzma/libcurl/libdeflate so it needs nothing beyond the zlib divstats
  already linked. A prebuilt `lib/<platform>/libhts.a` is committed for each
  platform it has been built on; on any other, `make` stops with the expected
  path and the `lib/build_htslib.sh` command that produces it. `make info`
  reports whether the current platform is covered.
- Malformed input now exits 1 with its diagnostic. The readers signal failure
  by throwing, but only command-line parsing was wrapped, so these aborted on
  SIGABRT (exit 134) after printing the error.

### Added -- genetic distance

- **`--ehh-cm w [w…]`** places EHH sub-windows by genetic distance, in the
  map's own units. A fixed genetic width covers fewer base pairs where
  recombination is high, so values are comparable between regions in a way a
  width in base pairs is not. Columns are `ehhcm_<w>`. Not computed per
  partition.
- **`--ehh` no longer requires a genetic map.** It demanded `--map` or
  `--pmap` for any EHH calculation and then placed its sub-windows by physical
  position regardless, so the map was parsed, stored and never read -- users
  produced a recombination map for a computation that ignored it. Physical
  placement is now the default and `--ehh-cm` is the only consumer of
  `geneticPos`. `--pmap` is kept but is only needed to force physical
  placement while a map is loaded for something else, and is refused together
  with `--ehh-cm`.

### Changed -- one sample size for the whole run

- **Windows are now comparable.** Each window used to be projected to its own
  minimum observed sample size, so `n` varied with local missingness while the
  output gave no way to tell. Every window is now projected to a single `n`,
  and that `n` is reported in a new **`nhaps`** column. This changes π, S, *D*
  and *H* for any input with missing genotypes -- on the test fixture,
  74 of 200 windows move at `--winsize 2`, by up to a factor of 2.5 where the
  old per-window `n` happened to be high.
- The default `n` is the largest reachable by **99.9% of sites**, so up to 0.1%
  of sites are excluded. Requiring every site to reach it instead lets the
  single worst-covered site set `n` for the whole run: simulating 400
  haplotypes at 2% missing with 0.1% of sites at 50% missing, that rule gives
  `n = 168` against a median site `n` of 392 — a 57% loss of sample for 50
  sites out of 50,000. Startup prints the exclude-nothing value so
  **`--target-n N`** can restore it, or raise `n` further; whenever any site is
  excluded the contributing count appears in **`nSNPsUsed`**. Files with fewer
  than 1000 sites are unaffected, since 0.1% of them rounds to no site.
- **`--window-n-sub`** restores the previous per-window behaviour.
  **`--const-n-sub` is now a no-op**: it selected what is now the default, and
  its regression case shares the default's expected output to assert that.

### Added -- `--version`

- `divstats --version` prints the version to stdout and exits 0. It was
  previously reachable only in the stderr banner, mixed with progress output,
  which conda recipes and pipeline version-capture cannot use.

### Fixed -- output and parsing

- **Undefined statistics are `nan`, not `-999`.** A numeric sentinel is
  absorbed by anything that averages a column. `--na-string` chooses the token
  (`NA`, empty, or `-999` to reproduce 1.x).
- **The header is tab-separated** like the data rows. It joined statistic names
  with spaces, so the header had 6 tab-delimited fields where rows had 9 and
  both `read.table(header=TRUE)` and `pandas.read_csv(sep='\t')` mis-aligned.
- **The header no longer depends on a worker thread.** Column names were
  appended while thread 0 processed window 0, so a run with zero windows wrote
  a header with no statistic columns.
- **SNPs sitting exactly on a window boundary are included.** With `--bp
  --winsize 1000` and SNPs at 999, 1999, ... every window previously reported
  zero SNPs.
- **Tajima's D no longer divides 0 by 0** where a window has no segregating
  sites.
- **`--sweepfinder` reports the sample size observed at each site**, not the
  full cohort size, and writes `<out>.sweepfinder.out` rather than stdout. It
  is now documented in `--help`.
- **Command-line parsing**: boolean flags are set rather than toggled; `""`,
  `"-"` and `"."` are no longer accepted as numbers; integer overflow is
  detected; and every bad flag is reported in one run instead of only the
  first.

### Changed -- Tajima's D in sub-one-site windows

- **`D` is now undefined when `S < 1`**, written as the na-string. With SFS
  subsampling `S` is an expected count, so `0 < S < 1` is reachable; `D` is
  attenuated there by `sqrt(S) * sqrt(e1/(e1 - e2*(1-S)))`, exactly and
  independently of allele frequency, so a window with a third of an expected
  segregating site reported a `D` shrunk to about 58% of one site's value in
  the same column as fully populated windows. The attenuation is conservative
  — it shrinks toward zero and cannot manufacture a selection signal — but it
  is not a value worth reporting.

  `S`, `pi` and `H` are unchanged and still written for these windows. `D` is
  the only statistic that reads `S`: `H` is the unnormalised *pi* - *theta_H*
  and `pi` does not involve `S`.

  No effect without subsampling, where `S` is a whole number. With
  subsampling this changed 22 of 200 windows at `--winsize 2` and 8 of 80 at
  `--winsize 5` on the 400-site test fixture, and none at `--winsize 100`.

### Added -- usable command line

- **`--help` is grouped, with a usage line and examples.** It was a flat
  alphabetical dump in `std::map` order, so I/O, windowing, statistics and
  missing-data options interleaved, with no usage line and `PREAMBLE` set to
  the empty string. Options now print under *Input*, *Windows*, *Statistics*,
  *Sample size and missing data*, *Output* and *Other*, followed by three
  worked examples and a note on the sample-size and na-string behaviour.

  `param_t` gained `setSectionOrder()` and `setEpilogue()`. The section key is
  the `label` argument `addFlag` already took and which only `printHelp` ever
  read, so no call-site signature changed. A flag whose label is not in the
  declared order still prints, under a trailing *Uncategorised* heading, so
  forgetting to section a new flag cannot hide it. With no order set,
  `printHelp` reproduces the old flat listing.

- **`--help` exits 0.** It exited 1, because `param_t` signals a help request
  with the same `throw 0` it uses for a bad flag and `main` could not tell
  them apart. Both `--help` and `--version` are now handled in `main` before
  parsing, so they work alongside otherwise-invalid arguments.

- **A bare `divstats` prints the usage and exits 1.** It used to reach
  validation and print four errors -- no window mode, window size 0, window
  step 0, no data file -- which is an unhelpful first contact with the tool.

- **Progress on long runs.** Nothing was printed between "Calculating N
  statistics in M windows." and the output file, so a multi-hour run gave no
  sign of life; the progress-bar plumbing in `work_order_t` had been
  commented out. Worker threads now share a counter under a mutex and report
  each 10% of windows to stderr, but only once the run has taken two seconds,
  so short runs stay silent. Measured cost of the lock is +0.3% at one thread
  and +0.4% at four, taking it once per window.

### Changed -- the build

- **The Makefile detects the platform.** It carried three blocks selected by
  commenting and uncommenting, plus a second near-duplicate file
  (`Makefile.lin`) holding the same content with different lines commented,
  so a build change had to be made twice and the default block was wrong for
  most readers. Platform now comes from `uname -s` / `uname -m`; nothing
  needs editing. `Makefile.lin` is deleted.

- **x86 codegen flags are applied only on x86.** `-m64 -mmmx -msse -msse2`
  were unconditional. They do not break an ARM build — clang accepts and
  ignores them — but they emitted "argument unused during compilation" on
  every translation unit.

- **An explicit `-std=c++11`.** There was no `-std=` flag at all, so the
  dialect was whatever the compiler defaulted to, which drifts between
  compiler versions.

- **`make clean`, `install`, `info`.** `clean` removed only `*.o`, leaving
  the binary; it now removes both. `install` takes `PREFIX` and `DESTDIR`.
  `info` prints the detected platform and flags, for bug reports.

- **A missing vendored `libhts.a` says so.** It used to surface as a wall of
  undefined symbols from the linker; `make` now stops with the expected path,
  the detected platform, and the `lib/build_htslib.sh` command that produces
  it.

- **The build is warning-free.** Beyond the x86 flags, seven uses of
  `sprintf` into fixed buffers were deprecated on this toolchain and are now
  `snprintf`. Two of those buffers were genuinely undersized for their
  format: `param_t`'s `char[100]` with `%f` overflows at 1e92 and above
  (101 bytes needed), and `int2str`'s `char[10]` is one byte short of `INT_MIN`
  (`"-2147483648"` plus terminator). Neither is reachable from user input
  today — both take values set in code — but the buffers now fit what the
  types can hold.

- **Stale tracked files removed.** `src/outfile.divstats.out2`, a result file
  in the pre-2.0.0 space-separated header format, and `Makefile.lin`.
  `.gitignore` now also covers `*.divstats.out*` and `*.sweepfinder.out`.

### Added -- run log and output precision

- **Every run writes `<out>.divstats.log`.** Version, timestamp, the full
  command line, input and window parameters, the subsampling target, and a
  partition legend. The legend is the point: statistic columns are suffixed
  `_A`, `_B`, `_C` with nothing recording what each covers, and the answer is
  not recoverable from the table — under `--sites` a partition is a count of
  SNPs, under `--bp` a width in base pairs, and the output does not say which
  mode produced it.

  Written as a sidecar rather than as `#` comment lines above the header, so
  that a bare `pd.read_csv(path, sep='\t')` keeps working. (The code already
  anticipated a log: `work_order_t` carried a commented-out `ofstream *flog`.)

- **`--precision N`.** Statistics were written at the iostream default of 6
  significant digits with no way to change it. The default remains 6, so
  output is unchanged unless asked; 1–17 accepted, and out-of-range is
  refused rather than silently clamped.

### Fixed -- documentation

- **`--partition` units were documented wrongly.** The README said the values
  were percentages under `--sites` and base pairs under `--bp`, summing to
  100 or to `--winsize`. They are in the same units as `--winsize` in both
  modes — SNP counts under `--sites` — and must sum to `--winsize` in both.
  The "100" was an artifact of every example using `--winsize 100`;
  `--sites --winsize 200 --partition 25 50 25` is refused with "Window
  partitions sum to 100 but must sum to 200 instead."

### Changed -- parsing

- **The genotype matrix is accumulated site-major and transposed once.** It
  was appended per haplotype — one `push_back` into each of `nhaps` separate
  buffers at every record, so 20 million scattered appends on a
  400-haplotype × 50,000-site file, each landing on a different cache line,
  with `nhaps` independent growth schedules. Records now write one contiguous
  run of `nhaps` bytes (one `resize` per record, then plain stores), and the
  matrix is transposed at the end in cache-sized blocks of loci. divstats'
  own share of the parse fell from 0.133 s to 0.039 s, a factor of 3.4.

- **`--threads` is handed to htslib's decoder.** This parallelises BGZF block
  inflation, so it does something for a bgzipped VCF or a BCF and nothing for
  plain gzip. Measured at 3–7% of the parse: the dominant cost in the text
  path is `vcf_parse`, which is serial.

Parse time, 400 haplotypes × 50,000 sites, 4 threads: plain gzip VCF 0.347 →
0.288 s, bgzipped VCF 0.331 → 0.272 s, BCF 0.230 → 0.148 s. End to end over
500 windows: 13.5%, 15.5% and 25.4% faster respectively. Output is
byte-identical in all three formats at one and four threads, and under
`--hemi`.

The largest lever is the input format, not the code: BCF cuts htslib's share
from 0.183 s to 0.032 s, because it removes the text parse entirely. This is
now documented in the README.

### Fixed -- empty leading windows in `--bp` mode

- **`--bp` windows started at coordinate 0 regardless of where the data
  begin.** A region starting at 100 Mb with `--winstep 1000` emitted roughly
  100,000 rows containing no SNPs before the first informative window, each
  one calling `findInclusiveSNPIndicies`. Scanning now starts at the earliest
  window on the same grid that still reaches the first SNP.

  The grid stays anchored at 0, so every window that contains data keeps the
  coordinates it had; only all-empty leading rows disappear. Because windows
  overlap when `--winstep` is smaller than `--winsize`, the start is the first
  multiple of `--winstep` at or after `firstPos - winsize + 1`, not the window
  containing `firstPos` — any earlier window provably ends before the first
  SNP. On a 300-SNP region at 100 Mb with `--winsize 10000 --winstep 1000`:
  100,080 rows to 89, the 89 data-bearing rows byte-identical, 0.12 s to
  0.04 s.

### Changed -- genotype storage

- **Alleles are stored two bits per site, four to a byte.** There are exactly
  four values — `-` missing, `0`, `1`, and the `9` fill written before a
  reader overwrites it — so they fit a 2-bit field with no spare state. The
  matrix drops from `nhaps × nloci` bytes to a quarter of that: 19.1 MB to
  4.8 MB on a 400-haplotype × 50,000-site file, and 18.6 GB to 4.7 GB at
  2,000 haplotypes × 10M sites, which is the scale it matters at.

  It is also **faster**, not slower as a packing change usually is: peak RSS
  73.8 → 53.1 MB, and π/S/D/H 18% faster, `--pik` 26% faster, a sliding EHH
  scan 4% faster. The per-site shift and mask cost less than the cache misses
  they remove.

  Output is byte-identical. `hfs_window` unpacks each window into the same
  character string the haplotype map has always been keyed on, so the map
  ordering — which `pi_k2` reads back through `count2hap`, making it
  observable in `--pik` output — cannot move. The codes are nonetheless
  assigned in ascending ASCII order of the characters they replace, with
  sites laid out most-significant-first, so that byte-wise comparison of
  equal-length packed rows already orders identically to the unpacked
  strings; that was verified exhaustively over 17.9M ordered pairs and leaves
  the door open to keying the map on packed bytes directly.

- **Three dead readers removed.** `readHaplotypeData`, `readHaplotypeDataVCF`
  and `readMapDataVCF` had no callers once htslib took over, and the two
  `hamming_dist_ptr` overloads had none once distances were computed on
  packed rows. Leaving the latter would have been a trap: both compile
  against a packed row and silently compare four sites per byte.

### Changed -- the pairwise-difference loops

- **Haplotype counts are hoisted out of the O(k²) pair loops.** Each pair
  evaluated `hap2count[haps[i]] * hap2count[haps[j]]` *inside* the inner
  loop: two red-black tree descents per pair, every node comparison an O(L)
  string compare, for values that do not change — and the `i`-side lookup did
  not even depend on `j`. They are now looked up once per haplotype.

- **`hamming_dist_str` takes its strings by const reference.** It took both
  by value, copying two window-length strings on every call, and nearly every
  call comes from those inner loops.

- **The spectrum is passed by const reference.** `operator[]` on a non-const
  `std::map` *inserts* a zero entry for a key it does not find, so a lookup
  miss would have silently added a zero-count haplotype to the spectrum
  rather than being noticed. `const` makes that impossible to write, and the
  lookup now reports a miss instead. The three `nhaps +=` sums outside the
  pair loops were converted for the same reason.

On 400 haplotypes with no missing data, where every haplotype in a window is
distinct and `pi_numerator` runs 79,800 pairs per call: `--pik 2` over 200
windows 0.769 → 0.244 s, `--pik 2 3 4 5` 2.784 → 0.655 s, `--pik 2` over 500-site
windows 0.447 → 0.241 s. A parse-only control is unchanged, confirming the gain
is in the statistics. Output is byte-identical.

### Added -- Windows support (MSYS2 / MinGW64)

- **divstats builds as a native Windows binary** with the MinGW-w64 toolchain
  under MSYS2, producing `divstats.exe`. `uname -s` is matched on `MINGW*`,
  `MSYS*` and `CYGWIN*`, selecting `lib/mingw64`; zlib and winpthreads come
  from the toolchain, and libgcc/libstdc++ are linked statically so the
  executable runs outside the MSYS2 shell. A CI job builds it and runs the
  full regression suite there, and the release workflow ships a
  `windows-x86_64` asset as a `.zip`.

  The release build links `-static`, so the `.exe` carries no MSYS2 runtime
  dependency, and the workflow refuses to publish one that does: it reads the
  import table with `objdump` rather than running the binary, because inside
  MSYS2 a dynamically linked exe runs perfectly and fails only on the
  downloader's machine.

- **Output is LF on every platform.** The output table, the SweepFinder2
  export and the `.divstats.log` sidecar are written to streams opened in
  binary mode. In text mode Windows would translate every newline to CRLF, so
  the same input would give byte-different output than on Linux or macOS. No
  change on POSIX. Input files may use either convention.

- **`.gitattributes` pins the working tree to LF.** Without it a Windows
  checkout can convert the shell scripts to CRLF, and bash then fails on the
  test harness itself. The vendored archives, VCF/BCF fixtures and gzipped
  goldens are declared binary.

- **Library link order corrected on every platform.** `libhts.a` now precedes
  `-lz -pthread` on the link line. The old order worked on Unix only because
  libz is a shared library there and stays in the linker's symbol table; a
  fully static link, which the Windows release build uses, resolves an
  archive member's undefined symbols only from libraries named *later* on the
  command line and would have failed. No effect on the Unix builds — the
  binary is byte-identical.

- Fixed along the way: the Windows settings in `src/Makefile` were the
  catch-all `else`, so any unrecognised platform was silently given Windows
  library paths; such a platform now gets a path that names it and a message
  saying to pass `L_PATH`. The old branch's `-static-libgcc` and
  `-DPTW32_STATIC_LIB` were dead code, since `OPT ?=` had already been
  resolved above it. And `check_htslib.sh`'s dependency check reported "ok"
  when `nm` could not read the archive at all -- a false pass that a new
  object format was liable to hit -- and now reports "skipped".

### Known issues carried forward



## 1.0.0

Initial version.
