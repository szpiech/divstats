/* divstats -- a program to calculate window-based diversity statistics
   Copyright (C) 2015  Zachary A Szpiech

   This program is free software; you can redistribute it and/or modify
   it under the terms of the GNU General Public License as published by
   the Free Software Foundation; either version 3 of the License, or
   (at your option) any later version.

   This program is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   You should have received a copy of the GNU General Public License
   along with this program; if not, write to the Free Software Foundation,
   Inc., 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301  USA
*/
#include <iostream>
#include <fstream>
#include <string>
#include "param_t.h"
#include "divstats-wintools.h"
#include "divstats-hts.h"
#include "divstats-winstats.h"
#include "divstats-data.h"
#include "divstats-cli.h"

#include <cmath>
#include <iomanip>
#include <algorithm>

using namespace std;

int main(int argc, char *argv[])
{
  //--version is handled before anything else, and before the banner, so that
  //`divstats --version` writes exactly one line to STDOUT and exits 0. The
  //version was previously only reachable in the stderr banner, mixed in with
  //progress output, which conda recipes and pipeline version-capture cannot
  //use. Checked here rather than through param_t because it must not require
  //the rest of a valid command line.
  for (int i = 1; i < argc; i++) {
    if (string(argv[i]) == ARG_VERSION) {
      cout << VERSION << "\n";
      return 0;
    }
  }

  cerr << "divstats v" + VERSION + "\n";
  param_t params;
  params.setPreamble(PREAMBLE);

  params.addFlag(ARG_THREADS, DEFAULT_THREADS, "Other", HELP_THREADS);

  // I/O flags
  params.addFlag(ARG_FILENAME_TPED, DEFAULT_FILENAME_TPED, "Input", HELP_FILENAME_TPED);
  params.addFlag(ARG_OUTFILE, DEFAULT_OUTFILE, "Output", HELP_OUTFILE);
  params.addFlag(ARG_FILENAME_POP1_VCF, DEFAULT_FILENAME_POP1_VCF, "Input", HELP_FILENAME_POP1_VCF);
  params.addFlag(ARG_FILENAME_MAP, DEFAULT_FILENAME_MAP, "Input", HELP_FILENAME_MAP);
  params.addFlag(ARG_HEMI, DEFAULT_HEMI, "Input", HELP_HEMI);
    
  // Window control flags
  params.addFlag(ARG_BP, DEFAULT_BP, "Windows", HELP_BP);
  params.addFlag(ARG_SITES, DEFAULT_SITES, "Windows", HELP_SITES);
  params.addFlag(ARG_WINSIZE, DEFAULT_WINSIZE, "Windows", HELP_WINSIZE);
  params.addFlag(ARG_WINSTEP, DEFAULT_WINSTEP, "Windows", HELP_WINSTEP);
  params.addListFlag(ARG_PARTITION, DEFAULT_PARTITION, "Windows", HELP_PARTITION);

  // Statistics flags
  params.addFlag(ARG_PI, DEFAULT_PI, "Statistics", HELP_PI);
  params.addListFlag(ARG_PIK, DEFAULT_PIK, "Statistics", HELP_PIK);
  params.addFlag(ARG_SEGSITES, DEFAULT_SEGSITES, "Statistics", HELP_SEGSITES);
  params.addListFlag(ARG_EHH, DEFAULT_EHH, "Statistics", HELP_EHH);
  params.addListFlag(ARG_EHHK, DEFAULT_EHHK, "Statistics", HELP_EHHK);
  params.addFlag(ARG_TAJ_D, DEFAULT_TAJ_D, "Statistics", HELP_TAJ_D);
  params.addFlag(ARG_FAY_WU_H, DEFAULT_FAY_WU_H, "Statistics", HELP_FAY_WU_H);

  // Other flags
  params.addFlag(ARG_EHH_PART, DEFAULT_EHH_PART, "Statistics", HELP_EHH_PART);
  params.addFlag(ARG_NO_SFS_SUB, DEFAULT_NO_SFS_SUB, "Sample size and missing data", HELP_NO_SFS_SUB);
  params.addFlag(ARG_CONST_N_SUB, DEFAULT_CONST_N_SUB, "Sample size and missing data", HELP_CONST_N_SUB);
  params.addFlag(ARG_2_SWEEPFINDER, DEFAULT_2_SWEEPFINDER, "Output", HELP_2_SWEEPFINDER);
  params.addFlag(ARG_PMAP, DEFAULT_PMAP, "Statistics", HELP_PMAP);
  params.addFlag(ARG_NA_STRING, DEFAULT_NA_STRING, "Output", HELP_NA_STRING);
  params.addFlag(ARG_VERSION, DEFAULT_VERSION, "Other", HELP_VERSION);
  params.addFlag(ARG_PRECISION, DEFAULT_PRECISION, "Output", HELP_PRECISION);
  params.addFlag(ARG_TARGET_N, DEFAULT_TARGET_N, "Sample size and missing data", HELP_TARGET_N);
  params.addFlag(ARG_WINDOW_N_SUB, DEFAULT_WINDOW_N_SUB, "Sample size and missing data", HELP_WINDOW_N_SUB);
  params.addListFlag(ARG_EHH_CM, DEFAULT_EHH_CM, "Statistics", HELP_EHH_CM);

  //Section order for --help. A flag whose label is not named here still
  //prints, under a trailing "Other" heading, so sectioning a new flag can be
  //forgotten without hiding it.
  vector<string> helpSections;
  helpSections.push_back("Input");
  helpSections.push_back("Windows");
  helpSections.push_back("Statistics");
  helpSections.push_back("Sample size and missing data");
  helpSections.push_back("Output");
  helpSections.push_back("Other");
  params.setSectionOrder(helpSections);
  params.setEpilogue(EPILOGUE);

  //Bare invocation used to reach parseCommandLine and print four validation
  //errors -- no window mode, winsize 0, winstep 0, no data file -- which is
  //an unhelpful first contact with the tool. Print the usage instead.
  //
  //--help is handled here rather than in param_t because param_t signals it
  //with the same `throw 0` it uses for a bad flag, so main could not tell
  //them apart and `divstats --help` exited 1. Asking for help is not an
  //error and now exits 0; a bare invocation is a usage error and exits 1.
  bool wantHelp = false;
  for (int i = 1; i < argc; i++) {
    if (string(argv[i]) == ARG_HELP) wantHelp = true;
  }
  if (wantHelp || argc == 1) {
    params.printHelp();
    return wantHelp ? 0 : 1;
  }

  try {
    params.parseCommandLine(argc, argv);
  }
  catch (...) {
    return 1;
  }

  int numThreads = params.getIntFlag(ARG_THREADS);

  // I/O
  string tpedFilename = params.getStringFlag(ARG_FILENAME_TPED);
  bool TPED = (tpedFilename.compare(DEFAULT_FILENAME_TPED) == 0) ? false : true;
  string vcfFilename = params.getStringFlag(ARG_FILENAME_POP1_VCF);
  bool VCF = (vcfFilename.compare(DEFAULT_FILENAME_POP1_VCF) == 0) ? false : true;
  string mapFilename = params.getStringFlag(ARG_FILENAME_MAP);
  bool MAP = (mapFilename.compare(DEFAULT_FILENAME_MAP) == 0) ? false : true;
  string outfileBase = params.getStringFlag(ARG_OUTFILE);
  bool HEMI = params.getBoolFlag(ARG_HEMI);

  // Window control
  bool USE_BP = params.getBoolFlag(ARG_BP);
  bool USE_SITES = params.getBoolFlag(ARG_SITES);
  int WINSIZE = params.getIntFlag(ARG_WINSIZE);
  int WINSTEP = params.getIntFlag(ARG_WINSTEP);
  vector<int> PARTITIONS = params.getIntListFlag(ARG_PARTITION);
  bool DO_PARTITION = false;

  // Statistics
  bool CALC_PI = params.getBoolFlag(ARG_PI);
  vector<int> PIK_CHOICE = params.getIntListFlag(ARG_PIK);
  bool CALC_PIK = false;
  bool CALC_S = params.getBoolFlag(ARG_SEGSITES);
  vector<int> EHH_WINS = params.getIntListFlag(ARG_EHH);
  bool CALC_EHH = false;
  vector<int> EHHK_CHOICES = params.getIntListFlag(ARG_EHHK);
  bool CALC_EHHK = false;
  bool CALC_TAJ_D = params.getBoolFlag(ARG_TAJ_D);
  bool CALC_FAY_WU_H = params.getBoolFlag(ARG_FAY_WU_H);

  // Other flags
  bool SWEEPFINDER = params.getBoolFlag(ARG_2_SWEEPFINDER);
  bool EHH_PART = params.getBoolFlag(ARG_EHH_PART);
  bool PMAP = params.getBoolFlag(ARG_PMAP);
  bool SFS_SUB = !(params.getBoolFlag(ARG_NO_SFS_SUB));

  // Check for consistency errors within flags
  bool ERROR = false;

  if (!USE_SITES && !USE_BP){
    cerr << "ERROR: Must choose to measure windows in either sites or bps.\n";
    ERROR = true;
  }

  if (USE_SITES && USE_BP){
    cerr << "ERROR: Must choose to measure windows in either sites or bps not both.\n";
    ERROR = true;
  }

  if (WINSIZE < 1) {
    cerr << "ERROR: Window size needs to be greater than 0.\n";
    ERROR = true;
  }

  if (WINSTEP < 1) {
    cerr << "ERROR: Window step size needs to be greater than 0.\n";
    ERROR = true;
  }

  for (int i = 0; i < EHH_WINS.size(); i++) {
    if (EHH_WINS.size() > 1 && (EHH_WINS[i] <= 0 || EHH_WINS[i] > WINSIZE)) {
      cerr << "ERROR: When chosing EHH windows, each must be > 0 and <= " << WINSIZE << ".\n\
      \tFound window " << i + 1 << " equal to " << EHH_WINS[i] << ".\n";
      ERROR = true;
    }
    else if (EHH_WINS.size() == 1 && EHH_WINS[i] > WINSIZE) {
      cerr << "ERROR: When chosing EHH windows, each must be > 0 and <= " << WINSIZE << ".\n\
      \tFound window " << i + 1 << " equal to " << EHH_WINS[i] << ".\n";
      ERROR = true;
    }
  }

  if (EHH_WINS.size() == 1 && EHH_WINS[0] <= 0) {
    CALC_EHH = false;
  }
  else {
    CALC_EHH = true;
  }

  for (int i = 0; i < EHHK_CHOICES.size(); i++) {
    if (EHHK_CHOICES.size() > 1 && EHHK_CHOICES[i] <= 0) {
      cerr << "ERROR: When chosing one or more k for the k most frequent haplotypes,\n\
      \tk must be > 0. Found k number " << i + 1 << " equal to " << EHHK_CHOICES[i] << ".\n";
      ERROR = true;
    }
  }

  if (EHHK_CHOICES.size() == 1 && EHHK_CHOICES[0] <= 0) {
    CALC_EHHK = false;
  }
  else {
    CALC_EHHK = true;
  }

  if (CALC_EHHK && !CALC_EHH) {
    cerr << "ERROR: Must specify " << ARG_EHH << " in order to use " << ARG_EHHK << ".\n";
    ERROR = true;
  }

  //--ehh-part is validated after the --partition block below, where
  //DO_PARTITION is actually assigned. Checking it here tested DO_PARTITION
  //while it still held its initializer, so the flag could never be used.

  vector<double> EHH_CM = params.getDoubleListFlag(ARG_EHH_CM);
  bool CALC_EHH_CM = (EHH_CM[0] != 0);

  //A genetic map is needed only by --ehh-cm, which is the only thing that
  //reads geneticPos. EHH used to demand --map or --pmap and then place its
  //subwindows by physical position regardless, so the map was parsed, stored
  //and ignored -- users had to produce a recombination map to run a
  //calculation that never consulted it.
  bool NEED_GMAP = CALC_EHH_CM;

  if (numThreads <= 0) {
    cerr << "ERROR: Must specify a positive number of threads.\n";
    ERROR = true;
  }

  if (!TPED && !VCF) {
    cerr << "ERROR: Must provide a file with genetic data.\n";
    ERROR = true;
  }

  if (TPED && VCF) {
    cerr << "ERROR: Must provide a TPED or VCF not both.\n";
    ERROR = true;
  }

  if ( CALC_EHH_CM && !MAP ){
    cerr << "ERROR: --ehh-cm measures subwindows in genetic distance and needs --map.\n";
    ERROR = true;
  }

  if ( PMAP && CALC_EHH_CM ){
    cerr << "ERROR: --pmap forces physical placement, which contradicts --ehh-cm.\n";
    ERROR = true;
  }

  for (unsigned int i = 0; i < EHH_CM.size(); i++) {
    if (CALC_EHH_CM && EHH_CM[i] <= 0) {
      cerr << "ERROR: --ehh-cm widths must be > 0. Found " << EHH_CM[i] << ".\n";
      ERROR = true;
    }
  }

  int partitionTotalSize = 0;
  for (int i = 0; i < PARTITIONS.size(); i++) {
    partitionTotalSize += PARTITIONS[i];
    if (PARTITIONS.size() > 1 && PARTITIONS[i] <= 0) {
      cerr << "ERROR: Partitions must be > 0. Found partition " << i + 1 << " equal to " << PARTITIONS[i] << ".\n";
      ERROR = true;
    }
  }

  if (partitionTotalSize <= 0 && PARTITIONS.size() == 1) {
    DO_PARTITION = false;
  }
  else if (partitionTotalSize < WINSIZE || partitionTotalSize > WINSIZE) {
    cerr << "ERROR: Window partitions sum to " << partitionTotalSize << " but must sum to " << WINSIZE << " instead.\n";
    ERROR = true;
  }
  else if (PARTITIONS.size() > MAX_PARTITION) {
    cerr << "ERROR: Request for " << PARTITIONS.size() << " partitions exceeds maximum allowed (" << MAX_PARTITION << ").\n";
    ERROR = true;
  }
  else {
    DO_PARTITION = true;
  }

  //Must follow the block above: DO_PARTITION is assigned there. Each
  //requirement is reported separately so the message names the flag that is
  //actually missing.
  if (EHH_PART && !CALC_EHH) {
    cerr << "ERROR: Must specify " << ARG_EHH << " in order to use " << ARG_EHH_PART << ".\n";
    ERROR = true;
  }
  if (EHH_PART && !DO_PARTITION) {
    cerr << "ERROR: Must specify " << ARG_PARTITION << " in order to use " << ARG_EHH_PART << ".\n";
    ERROR = true;
  }

  for (int i = 0; i < PIK_CHOICE.size(); i++) {
    if (PIK_CHOICE.size() > 1 && PIK_CHOICE[i] <= 0) {
      cerr << "ERROR: When chosing one or more k for the k most frequent haplotypes,\n\
      \tk must be > 0. Found k number " << i + 1 << " equal to " << PIK_CHOICE[i] << ".\n";
      ERROR = true;
    }
  }

  if (PIK_CHOICE.size() == 1 && PIK_CHOICE[0] <= 0) {
    CALC_PIK = false;
  }
  else {
    CALC_PIK = true;
  }

  
  if (ERROR) {
    return 1;
  }

  string outfile = outfileBase + ".divstats.out";
  //ios::binary, on a text file, deliberately. On Windows a stream opened in
  //text mode translates every '\n' into CRLF, so the same input would give
  //byte-different output there than on Linux or macOS -- and every golden in
  //tests/expected, which is LF, would fail. For a tool whose output IS the
  //result, one set of bytes per input matters more than the local newline
  //convention. No effect on POSIX, where the two modes are the same thing.
  //
  //Input streams are left in text mode: that converts CRLF to LF for free on
  //Windows, and the parsers tolerate a stray '\r' anyway, since >> treats it
  //as whitespace and the getline results only feed field counting.
  ofstream fout;
  fout.open(outfile.c_str(), ios::out | ios::binary);
  if (fout.fail()) {
    cerr << "ERROR: Failed to open " << outfile << " for writing.\n";
    return 1;
  }


  HaplotypeData *hapData;
  MapData *mapData;
  FreqData *freqData;
  //The readers signal failure with `throw 0`, and only parseCommandLine was
  //wrapped -- so a malformed input aborted with SIGABRT and "terminating due
  //to uncaught exception" after its own diagnostic. Catch here and exit 1.
  //VCF/BCF is read in one pass, filling genotypes and positions together;
  //TPED still uses the two-function path.
  MapData *vcfMap = NULL;
  try {
    if (TPED){
      hapData = readHaplotypeDataTPED(tpedFilename);
    }
    else if (VCF){
      readVariantDataHTS(vcfFilename, HEMI, numThreads, &hapData, &vcfMap);
    }
    if (NEED_GMAP){
      //an explicit --map overrides the positions carried in the variant file
      if (vcfMap != NULL) releaseMapData(vcfMap);
      mapData = readMapData(mapFilename, hapData->nloci);
    }
    else{//load physical positions
      if(TPED) mapData = readMapDataTPED(tpedFilename, hapData->nloci, hapData->nhaps);
      else if (VCF) mapData = vcfMap;
    }
  }
  catch (...) {
    return 1;
  }
  freqData = initFreqData(hapData);

  //---- resolve the sample size the whole run will project to -------------
  //Before 2.0.0 each window was projected to its own minimum observed sample
  //size, so n varied from window to window with local missingness and pi, S,
  //D and H were not comparable between windows -- with n absent from the
  //output, nothing downstream could even detect it. One value is now chosen
  //for the entire run.
  //
  //The default is the largest n reachable by 99.9% of sites (see below), not
  //the largest n every site can reach, which the single worst-covered site in
  //the file would set. The report below shows both, so the trade is visible.
  //
  //Neither rule can rescue data where more than 0.1% of sites are observed in
  //fewer than two haplotypes: the default then resolves to 0 or 1, and no
  //spectrum statistic is defined at n < 2. That case is refused below rather
  //than run, because TARGET_N == 0 is also how --window-n-sub asks for the
  //per-window minimum, and a default of 0 used to drop silently into that
  //mode, where nearly every window has a site with nothing called. The run
  //then reported pi, D and H as undefined and S as 0 in almost every window.
  int TARGET_N = params.getIntFlag(ARG_TARGET_N);
  bool WINDOW_N = params.getBoolFlag(ARG_WINDOW_N_SUB);
  bool TARGET_N_EXPLICIT = (TARGET_N > 0);
  int globalMaxN = freqData->nhaps - freqData->maxMissing;

  if (WINDOW_N && TARGET_N_EXPLICIT) {
    cerr << "ERROR: --window-n-sub and --target-n choose the sample size differently.\n";
    return 1;
  }
  if (WINDOW_N) {
    TARGET_N = 0;   //per-window minimum
  }
  //Per-site sample sizes, sorted: needed both to pick the default and to
  //report what other choices would cost.
  vector<int> perSite;
  int nExcludeNone = freqData->nhaps;   //largest n reachable by EVERY site
  int nKeep999 = freqData->nhaps;       //largest n reachable by 99.9% of them
  if (freqData->nloci > 0) {
    perSite.resize(freqData->nloci);
    for (int i = 0; i < freqData->nloci; i++)
      perSite[i] = freqData->nhaps - freqData->nmissing[i];
    sort(perSite.begin(), perSite.end());
    nExcludeNone = perSite[0];
    //Sorted ascending, at most idx sites fall below perSite[idx], so keeping
    //from perSite[idx] up retains at least 99.9%. For fewer than 1000 sites
    //idx is 0 and this is exactly nExcludeNone -- nothing is dropped from a
    //small file on the strength of a fraction that cannot be resolved.
    int idx = (int)(0.001 * freqData->nloci);
    if (idx >= freqData->nloci) idx = freqData->nloci - 1;
    nKeep999 = perSite[idx];
  }

  //NOT an unconditional if: --window-n-sub has already set TARGET_N to 0,
  //meaning "each window's own minimum", and must not be overwritten here.
  if (!TARGET_N_EXPLICIT && !WINDOW_N) {
    //The default is the n reachable by 99.9% of sites, not by all of them.
    //The all-sites value is set by the single worst-covered site in the file:
    //on data with a coverage tail it can sit far below the typical site, so
    //the whole run pays for a handful of sites. Dropping up to 0.1% of them
    //buys back that sample. The all-sites value is printed below so it can be
    //restored exactly with --target-n.
    TARGET_N = nKeep999;
  }

  //Only pi, S, D and H use the projected spectrum; EHH, pik and the
  //SweepFinder export do not, so a sparse file is not refused for those.
  bool NEED_SFS = (CALC_PI || CALC_S || CALC_TAJ_D || CALC_FAY_WU_H);
  if (NEED_SFS && SFS_SUB && !WINDOW_N && TARGET_N < 2) {
    if (TARGET_N_EXPLICIT) {
      cerr << "ERROR: --target-n must be at least 2; pi, S, D and H are undefined "
           << "for fewer than 2 haplotypes.\n";
    }
    else {
      long below2 = 0;
      for (int i = 0; i < freqData->nloci; i++) if (perSite[i] < 2) below2++;
      char buf[64];
      snprintf(buf, sizeof(buf), "%.2f%%", 100.0 * below2 / freqData->nloci);
      cerr << "ERROR: The default sample size resolves to n = " << TARGET_N << ".\n"
           << "  " << below2 << " of " << freqData->nloci << " sites (" << buf
           << ") are observed in fewer than 2 haplotypes, more than\n"
           << "  the default may exclude (0.1% of sites, none in a file under 1000 sites).\n"
           << "  Choose n with --target-n. Sites observed in fewer than n haplotypes are\n"
           << "  then excluded, and the window sums pi, S and H are rescaled for them.\n"
           << "  Sites usable at each n:\n";
      //n = 2, 4, 8, ... and the full sample size
      vector<int> show;
      for (int n = 2; n < freqData->nhaps; n *= 2) show.push_back(n);
      show.push_back(freqData->nhaps);
      for (unsigned int k = 0; k < show.size(); k++) {
        //perSite is sorted ascending: everything from the first site reaching n is usable
        long usable = perSite.end() - lower_bound(perSite.begin(), perSite.end(), show[k]);
        snprintf(buf, sizeof(buf), "    n = %-5d %6.2f%%\n", show[k], 100.0 * usable / freqData->nloci);
        cerr << buf;
      }
    }
    return 1;
  }

  //true when some site cannot reach the target and will be dropped
  bool CAN_EXCLUDE = (SFS_SUB && !WINDOW_N && TARGET_N > nExcludeNone);

  if (SFS_SUB && !WINDOW_N) {
    if (TARGET_N > freqData->nhaps) {
      cerr << "ERROR: --target-n " << TARGET_N << " exceeds the " << freqData->nhaps
           << " haplotypes in the data.\n";
      return 1;
    }
    long usable = 0;
    for (int i = 0; i < freqData->nloci; i++) {
      if (freqData->nhaps - freqData->nmissing[i] >= TARGET_N) usable++;
    }
    cerr << "Projecting every window to n = " << TARGET_N << " haplotypes ("
         << usable << " of " << freqData->nloci << " sites usable";
    if (freqData->nloci > 0) {
      char buf[32];
      snprintf(buf, sizeof(buf), ", %.2f%%", 100.0 * usable / freqData->nloci);
      cerr << buf;
    }
    cerr << ").\n";

    if (!TARGET_N_EXPLICIT && nExcludeNone < TARGET_N) {
      cerr << "  n = " << nExcludeNone << " would exclude no site; "
           << "--target-n sets either explicitly.\n";
    }
  }
  else if (WINDOW_N) {
    cerr << "Projecting each window to its own minimum sample size; "
         << "windows are NOT comparable.\n";
  }

  if (SWEEPFINDER) {
    //n is the number of haplotypes ACTUALLY OBSERVED at each site. This used
    //to write freqData->nhaps -- the full sample size -- at every site,
    //regardless of missing genotypes, so a site called in half the cohort was
    //declared to SweepFinder2 as a full-depth observation. The derived count x
    //was correct, so the reported frequency x/n was biased downwards by
    //exactly the local missingness, and the likelihood surface with it.
    //
    //The file also went to stdout, which the banner and progress lines do not,
    //so it could only be captured by redirecting a stream the program also
    //uses for nothing else in this mode. It now goes to <out>.sweepfinder.out
    //alongside the other output.
    string sfFilename = outfileBase + ".sweepfinder.out";
    ofstream sfout(sfFilename.c_str(), ios::out | ios::binary);   //LF on every platform, as above
    if (sfout.fail()) {
      cerr << "ERROR: Failed to open " << sfFilename << " for writing.\n";
      return 1;
    }
    cerr << "Writing SweepFinder2 input to " << sfFilename << "\n";

    //folded is 0, i.e. the spectrum is unfolded and the ALT allele is assumed
    //to be the derived one. divstats has no outgroup information, so this is
    //an assumption about the input, not something it can verify.
    sfout << "position\tx\tn\tfolded\n";
    long nskipped = 0;
    for (int i = 0; i < freqData->nloci; i++) {
      int n = freqData->nhaps - freqData->nmissing[i];
      if (n <= 0) { nskipped++; continue; }   //no observed haplotype here
      sfout << mapData->physicalPos[i] << "\t" << freqData->count[i]
            << "\t" << n << "\t0\n";
    }
    sfout.close();
    if (nskipped > 0) {
      cerr << "Skipped " << nskipped << " site(s) with no called genotype.\n";
    }
    return 0;
  }

  vector< pair_t* > *windows = findAllWindows(mapData, WINSIZE, WINSTEP, USE_BP);

  //Column names and the column count both come from the command line, via one
  //function that mirrors the order calc_stats fills results[][]. numStats used
  //to be computed here by arithmetic replicating calc_stats' branch structure,
  //and the names were accumulated inside a worker thread while it processed
  //window 0 -- so a run with zero windows wrote a header with no statistic
  //columns, and the two copies of the same knowledge could drift apart.
  vector<string> colNames = buildColumnNames(&params, DO_PARTITION);
  int numStats = (int)colNames.size();

  string NA_STRING = params.getStringFlag(ARG_NA_STRING);
  //Statistics were written at the iostream default of 6 significant digits
  //with no way to change it. Default stays 6, so output is unchanged unless
  //asked.
  int PRECISION = params.getIntFlag(ARG_PRECISION);
  if (PRECISION < 1 || PRECISION > 17) {
    cerr << "ERROR: " << ARG_PRECISION << " must be between 1 and 17 (got "
         << PRECISION << "). A double carries at most 17 significant digits.\n";
    return 1;
  }
  fout << setprecision(PRECISION);
  cerr << "Calculating " << numStats << " statistics in " << windows->size() << " windows.\n";

  //per-window sample size actually used, and the number of sites that fed the
  //spectrum -- the two things U6 says the output must carry if windows are to
  //be interpreted at all
  int *nhapsUsed  = new int[windows->size()];
  int *nSitesUsed = new int[windows->size()];
  //One contiguous block, with the row pointers indexing into it. This was
  //a separate `new double[numStats]` per window: for a 100,000-window scan
  //that is 100,000 allocations whose lifetimes are all identical, scattered
  //across the heap so the write loop below walks them out of order. It was
  //also never freed -- there is no matching delete anywhere -- so the whole
  //results table leaked. One block is one allocation and one delete.
  double *resultsBlock = new double[(size_t)windows->size() * numStats];
  double **results = new double*[windows->size()];
  for (unsigned int i = 0; i < windows->size(); i++) results[i] = resultsBlock + (size_t)i * numStats;

  progress_t progress;
  pthread_mutex_init(&progress.lock, NULL);
  progress.done = 0;
  progress.total = (long)windows->size();
  progress.lastTenth = 0;
  progress.start = time(NULL);
  progress.announced = false;

  work_order_t *order;
  pthread_t *peer = new pthread_t[numThreads];
  int prev_index = 0;
  for (int i = 0; i < numThreads; i++)
  {
    order = new work_order_t;
    order->id = i;
    order->numStats = numStats;
    order->TARGET_N = TARGET_N;
    order->nhapsUsed = nhapsUsed;
    order->nSitesUsed = nSitesUsed;
    order->hapData = hapData;
    order->mapData = mapData;
    order->freqData = freqData;
    //order->flog = &flog;
    order->progress = &progress;
    order->params = &params;
    order->results = results;
    order->windows = windows;
    order->DO_PARTITION = DO_PARTITION;
    order->USE_BP = USE_BP;
    order->SFS_SUB = SFS_SUB;
    pthread_create(&(peer[i]),
                   NULL,
                   (void *(*)(void *))calc_stats,
                   (void *)order);
  }

  for (int i = 0; i < numThreads; i++)
  {
    pthread_join(peer[i], NULL);
  }

  if (progress.announced) cerr << "  done.\n";
  pthread_mutex_destroy(&progress.lock);

  delete [] peer;
  //nhapsUsed/nSitesUsed are freed after the write loop below


  //Data rows are tab-separated, but the statistic names used to be joined with
  //spaces and appended after a single tab -- so the header had 6 tab-delimited
  //fields where the rows had 9, and both read.table(header=TRUE) and
  //pandas.read_csv(sep='\t') mis-aligned. There was a trailing space too.
  //nhaps is the sample size the window's statistics refer to. Without it,
  //output from different runs -- or from before 2.0.0, where it varied by
  //window -- cannot be told apart or pooled safely.
  //
  //nSNPsUsed appears whenever the resolved target is above the n every site
  //can reach, i.e. whenever any site is excluded. That includes the DEFAULT,
  //which keeps 99.9% of sites -- keying this on --target-n being typed would
  //let nSNPs silently overstate what fed the statistic on a default run.
  fout << "chr\tstart\tend\tnbps\tnSNPs\tnhaps";
  if (CAN_EXCLUDE) fout << "\tnSNPsUsed";
  for (unsigned int i = 0; i < colNames.size(); i++) fout << "\t" << colNames[i];
  fout << "\n";
  for (int w = 0; w < windows->size(); w++) {
    fout << mapData->chr << "\t" 
      << windows->at(w)->winStart << "\t" 
      << windows->at(w)->winEnd << "\t"
      << windows->at(w)->winEnd - windows->at(w)->winStart + 1 << "\t"
      << windows->at(w)->end - windows->at(w)->start + 1
      << "\t" << nhapsUsed[w];
    if (CAN_EXCLUDE) fout << "\t" << nSitesUsed[w];
    for (int s = 0; s < numStats; s++) {
      //An undefined statistic is NaN internally; what reaches the file is the
      //--na-string token. The default, "nan", is what iostream would print
      //anyway, so the branch matters only when the user asks for something
      //else (NA for R, an empty field, or -999 to restore 1.x output).
      if (std::isnan(results[w][s])) fout << "\t" << NA_STRING;
      else fout << "\t" << results[w][s];
    }
    //"\n" not endl: endl flushes, and flushing once per window turns a
    //buffered write into a syscall per row.
    fout << "\n";
  }

  fout.close();

  //Run metadata, so an output file can still be decoded months later. The
  //partition columns are the reason: they are suffixed _A, _B, _C with
  //nothing anywhere recording what each letter covers, and the answer is not
  //recoverable from the table -- under --sites a partition is a count of
  //SNPs, under --bp a width in base pairs, and in neither case does the
  //output say which. Written as a sidecar rather than as # comment lines in
  //the table, so that a bare read_csv(sep='\t') keeps working.
  string logfile = outfileBase + ".divstats.log";
  ofstream flog;
  flog.open(logfile.c_str(), ios::out | ios::binary);   //LF on every platform, as above
  if (flog.fail()) {
    cerr << "WARNING: could not write " << logfile << "; continuing.\n";
  }
  else {
    time_t now = time(NULL);
    char stamp[64];
    strftime(stamp, sizeof(stamp), "%Y-%m-%d %H:%M:%S", localtime(&now));

    flog << "divstats " << VERSION << "\n";
    flog << "run: " << stamp << "\n";
    flog << "command:";
    for (int i = 0; i < argc; i++) flog << " " << argv[i];
    flog << "\n\n";

    flog << "input: " << (TPED ? tpedFilename : vcfFilename) << "\n";
    flog << "haplotypes: " << hapData->nhaps << "\n";
    flog << "loci: " << hapData->nloci << "\n";
    flog << "windows: " << windows->size() << "\n";
    flog << "window mode: " << (USE_BP ? "--bp (base pairs)" : "--sites (SNP counts)") << "\n";
    flog << "winsize: " << WINSIZE << "\n";
    flog << "winstep: " << params.getIntFlag(ARG_WINSTEP) << "\n";
    flog << "threads: " << numThreads << "\n";
    flog << "na-string: " << NA_STRING << "\n";
    flog << "precision: " << PRECISION << " significant digits\n";

    if (!SFS_SUB) {
      flog << "sfs subsampling: off (--no-sfs-sub); every site uses all called haplotypes\n";
    }
    else if (WINDOW_N) {
      flog << "sfs subsampling: per-window minimum (--window-n-sub); n VARIES between windows\n";
    }
    else {
      flog << "sfs subsampling: every window projected to n = " << TARGET_N << "\n";
      flog << "  largest n reachable by every site: " << nExcludeNone << "\n";
      if (CAN_EXCLUDE) flog << "  sites below n = " << TARGET_N << " are excluded; see the nSNPsUsed column\n";
    }

    if (DO_PARTITION) {
      flog << "\npartitions: --partition";
      for (unsigned int p = 0; p < PARTITIONS.size(); p++) flog << " " << PARTITIONS[p];
      flog << "\n";
      flog << "  Column suffixes _A, _B, ... index the partitions below, in order.\n";
      flog << "  Spans are relative to the start of each window, not to the chromosome.\n";
      long cursor = 0;
      for (unsigned int p = 0; p < PARTITIONS.size(); p++) {
        char letter = (char)('A' + p);
        flog << "  _" << letter << "  ";
        if (USE_BP) {
          flog << "base pairs " << cursor << " to " << (cursor + PARTITIONS[p] - 1)
               << " after the window start";
        }
        else {
          flog << "SNPs " << (cursor + 1) << " to " << (cursor + PARTITIONS[p])
               << " of each window";
        }
        flog << "  (width " << PARTITIONS[p] << ")\n";
        cursor += PARTITIONS[p];
      }
    }

    flog << "\noutput: " << outfile << "\n";
    flog.close();
  }

  delete [] nhapsUsed;
  delete [] nSitesUsed;
  delete [] results;
  delete [] resultsBlock;

  releaseHapData(hapData);
  releaseMapData(mapData);
  releaseFreqData(freqData);

  return 0;
}

