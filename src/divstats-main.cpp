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
#include "divstats-pairwise.h"
#include "divstats-data.h"
#include "divstats-cli.h"

#include <cmath>
#include <iomanip>
#include <algorithm>

#include <set>
#include <sstream>
#include <cstdlib>
#include <cstdio>
#include <climits>
#include <cerrno>
#include <sys/stat.h>

using namespace std;

//Same test as param_t::goodInt, so a --target-n value reads as an integer or
//not exactly as every other integer flag does.
static bool isGoodInt(const string &str, int &value)
{
  if (str.empty()) return false;
  if (str.size() == 1 && str[0] == '-') return false;
  for (size_t i = 0; i < str.size(); i++) {
    if (!isdigit((unsigned char)str[i]) && str[i] != '-') return false;
    if (str[i] == '-' && i != 0) return false;
  }
  errno = 0;
  char *end = NULL;
  long v = strtol(str.c_str(), &end, 10);
  if (errno == ERANGE || *end != '\0' || v > INT_MAX || v < INT_MIN) return false;
  value = (int)v;
  return true;
}

//True when the file can be created (or, if it exists, opened for writing).
//Nothing is left behind: a file that did not exist is removed again, and one
//that did is not truncated.
static bool canWriteFile(const string &path)
{
  //existence is decided by stat(), not by opening for reading: a file that can
  //be written but not read (mode 0200, an ACL) exists all the same
  struct stat st;
  bool existed = (stat(path.c_str(), &st) == 0);
  ofstream f(path.c_str(), ios::out | ios::app | ios::binary);
  if (f.fail()) return false;
  f.close();
  if (!existed) remove(path.c_str());
  return true;
}

//split at every separator, keeping empty pieces ("" gives one empty piece)
static vector<string> splitAt(const string &s, char sep)
{
  vector<string> out;
  string cur;
  for (size_t i = 0; i < s.size(); i++) {
    if (s[i] == sep) { out.push_back(cur); cur.clear(); }
    else cur += s[i];
  }
  out.push_back(cur);
  return out;
}

//Reads the population map: one sample and its population label per line, any
//run of spaces and tabs between them, LF or CRLF line endings, blank lines
//skipped. Lines are checked in file order and the first failing one stops the
//run.
static void readPopMap(const string &path, SampleSelection *sel, vector<string> *popsInOrder)
{
  ifstream fin(path.c_str());
  if (fin.fail()) {
    cerr << "ERROR: Failed to open " << path << " for reading.\n";
    throw 0;
  }
  string line;
  int lineNo = 0;
  map<string,int> firstLine;
  set<string> seenPop;
  while (getline(fin, line)) {
    lineNo++;
    if (!line.empty() && line[line.size() - 1] == '\r') line.erase(line.size() - 1);
    vector<string> f;
    size_t i = 0;
    while (i < line.size()) {
      while (i < line.size() && (line[i] == ' ' || line[i] == '\t')) i++;
      if (i >= line.size()) break;
      size_t j = i;
      while (j < line.size() && line[j] != ' ' && line[j] != '\t') j++;
      f.push_back(line.substr(i, j - i));
      i = j;
    }
    if (f.empty()) continue;
    if (f.size() != 2) {
      cerr << "ERROR: " << path << " line " << lineNo << " has " << f.size()
           << " fields; expected 2 (sample name, population).\n";
      throw 0;
    }
    size_t bad = f[1].find_first_of(",=:");
    if (bad != string::npos) {
      cerr << "ERROR: " << path << " line " << lineNo << ": population label " << f[1]
           << " contains '" << f[1][bad] << "'; labels may not contain ',', '=' or ':'.\n";
      throw 0;
    }
    if (firstLine.count(f[0])) {
      cerr << "ERROR: sample " << f[0] << " is listed more than once in " << path
           << " (lines " << firstLine[f[0]] << " and " << lineNo << ").\n";
      throw 0;
    }
    firstLine[f[0]] = lineNo;
    sel->labelOfSample[f[0]] = f[1];
    sel->mapSampleOrder.push_back(f[0]);
    if (!seenPop.count(f[1])) { seenPop.insert(f[1]); popsInOrder->push_back(f[1]); }
  }
  if (sel->mapSampleOrder.empty()) {
    cerr << "ERROR: " << path << " lists no samples.\n";
    throw 0;
  }
}

//Everything main knows about one population (or about the whole input, when
//there is no map). The statistics code is 2.1.0's, run on this population's
//haplotypes as if they were the whole file.
struct PopRun {
  string label;
  int nSamples;
  HaplotypeData *hap;      //a view: the rows belong to the full matrix
  FreqData *freq;
  int targetN;             //0 = per-window minimum
  bool targetExplicit;
  int nExcludeNone;
  int nKeep999;
  bool canExclude;
  long usable;
  long excluded;
  vector<int> perSite;
  int *nhapsUsed;
  int *nSitesUsed;
  double *resultsBlock;
  double **results;
  PopRun() : nSamples(0), hap(NULL), freq(NULL), targetN(0), targetExplicit(false), nExcludeNone(0),
             nKeep999(0), canExclude(false), usable(0), excluded(0), nhapsUsed(NULL), nSitesUsed(NULL),
             resultsBlock(NULL), results(NULL) {}
};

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
  params.addFlag(ARG_POPMAP, DEFAULT_POPMAP, "Populations", HELP_POPMAP);
  params.addFlag(ARG_POPULATIONS, DEFAULT_POPULATIONS, "Populations", HELP_POPULATIONS);
  //Their defaults only stand for "not given"; the help says so in words.
  params.hideDefault(ARG_POPMAP);
  params.hideDefault(ARG_POPULATIONS);

  // Window control flags
  params.addFlag(ARG_BP, DEFAULT_BP, "Windows", HELP_BP);
  params.addFlag(ARG_SITES, DEFAULT_SITES, "Windows", HELP_SITES);
  params.addFlag(ARG_WINSIZE, DEFAULT_WINSIZE, "Windows", HELP_WINSIZE);
  params.addFlag(ARG_WINSTEP, DEFAULT_WINSTEP, "Windows", HELP_WINSTEP);
  params.addListFlag(ARG_PARTITION, DEFAULT_PARTITION, "Windows", HELP_PARTITION);
  params.addFlag(ARG_LENGTH, DEFAULT_LENGTH, "Windows", HELP_LENGTH);
  params.addFlag(ARG_WIN_ANCHOR, DEFAULT_WIN_ANCHOR, "Windows", HELP_WIN_ANCHOR);
  params.addFlag(ARG_NSITES, DEFAULT_NSITES, "Output", HELP_NSITES);
  params.addFlag(ARG_MISSING, DEFAULT_MISSING, "Output", HELP_MISSING);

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

  // Pairwise statistics (2.3.0)
  params.addFlag(ARG_DXY, DEFAULT_DXY, "Pairwise statistics", HELP_DXY);
  params.addFlag(ARG_FST, DEFAULT_FST, "Pairwise statistics", HELP_FST);
  params.addFlag(ARG_DMIN, DEFAULT_DMIN, "Pairwise statistics", HELP_DMIN);
  params.addFlag(ARG_DMIN_GENO, DEFAULT_DMIN_GENO, "Pairwise statistics", HELP_DMIN_GENO);
  params.addFlag(ARG_DMIN_HAP_GENO, DEFAULT_DMIN_HAP_GENO, "Pairwise statistics", HELP_DMIN_HAP_GENO);
  params.addFlag(ARG_DMIN_GENO_CALLED, DEFAULT_DMIN_GENO_CALLED, "Pairwise statistics", HELP_DMIN_GENO_CALLED);
  params.addFlag(ARG_PAIRS, DEFAULT_PAIRS, "Pairwise statistics", HELP_PAIRS);

  //Section order for --help. A flag whose label is not named here still
  //prints, under a trailing "Other" heading, so sectioning a new flag can be
  //forgotten without hiding it.
  vector<string> helpSections;
  helpSections.push_back("Input");
  helpSections.push_back("Populations");
  helpSections.push_back("Windows");
  helpSections.push_back("Statistics");
  helpSections.push_back("Pairwise statistics");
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
  string popmapFilename = params.getStringFlag(ARG_POPMAP);
  bool POPMAP = params.wasGiven(ARG_POPMAP);
  string populationsArg = params.getStringFlag(ARG_POPULATIONS);
  bool POPULATIONS_GIVEN = params.wasGiven(ARG_POPULATIONS);
  string targetNArg = params.getStringFlag(ARG_TARGET_N);

  // Window control
  int REGION_LENGTH = params.getIntFlag(ARG_LENGTH);
  int WIN_ANCHOR = params.getIntFlag(ARG_WIN_ANCHOR);
  bool NSITES = params.getBoolFlag(ARG_NSITES);
  bool MISSING_OUT = params.getBoolFlag(ARG_MISSING);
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

  //---- options added in 2.2.0 ---------------------------------------------
  if (POPMAP && TPED) {
    cerr << "ERROR: --popmap needs --vcf; a TPED file has no sample names.\n";
    ERROR = true;
  }
  if (POPMAP && SWEEPFINDER) {
    cerr << "ERROR: --sweepfinder cannot be combined with --popmap.\n";
    ERROR = true;
  }
  if (SWEEPFINDER && (REGION_LENGTH != 0 || NSITES || MISSING_OUT || WIN_ANCHOR == 1)) {
    cerr << "ERROR: --sweepfinder writes no windows and cannot be combined with --length, --nsites, --missing or --win-anchor 1.\n";
    ERROR = true;
  }
  if (POPULATIONS_GIVEN && !POPMAP) {
    cerr << "ERROR: --populations needs --popmap.\n";
    ERROR = true;
  }

  //--populations: split at every comma
  vector<string> CHOSEN_ARG;
  if (POPULATIONS_GIVEN) {
    CHOSEN_ARG = splitAt(populationsArg, ',');
    bool empty = false;
    set<string> seen, reported;
    for (size_t i = 0; i < CHOSEN_ARG.size(); i++) {
      if (CHOSEN_ARG[i].empty()) { empty = true; continue; }
      if (seen.count(CHOSEN_ARG[i]) && !reported.count(CHOSEN_ARG[i])) {
        cerr << "ERROR: --populations lists " << CHOSEN_ARG[i] << " more than once.\n";
        reported.insert(CHOSEN_ARG[i]);
        ERROR = true;
      }
      seen.insert(CHOSEN_ARG[i]);
    }
    if (empty) {
      cerr << "ERROR: --populations has an empty population name.\n";
      ERROR = true;
    }
  }

  //--target-n: an integer, or a list POP=N,...
  int TARGET_N_ALL = 0;                   //the integer form
  vector<string> TN_POPS;                 //the list form, in order given
  map<string,int> TN_LIST;
  bool TN_IS_LIST = (targetNArg.find('=') != string::npos);
  if (TN_IS_LIST) {
    if (!POPMAP) {
      cerr << "ERROR: --target-n with population names needs --popmap.\n";
      ERROR = true;
    }
    vector<string> entries = splitAt(targetNArg, ',');
    for (size_t i = 0; i < entries.size(); i++) {
      const string &e = entries[i];
      size_t eq = e.find('=');
      if (eq == string::npos || e.find('=', eq + 1) != string::npos || eq == 0) {
        cerr << "ERROR: --target-n entry \"" << e << "\" is not of the form POP=N.\n";
        ERROR = true;
        continue;
      }
      string label = e.substr(0, eq), value = e.substr(eq + 1);
      int n = 0;
      if (!isGoodInt(value, n)) {
        cerr << "ERROR: " << value << " is not a valid integer.\n";
        ERROR = true;
        continue;
      }
      if (n < 2) {
        cerr << "ERROR: --target-n for population " << label << " must be at least 2.\n";
        ERROR = true;
        continue;
      }
      if (TN_LIST.count(label)) {
        cerr << "ERROR: --target-n lists " << label << " more than once.\n";
        ERROR = true;
        continue;
      }
      TN_LIST[label] = n;
      TN_POPS.push_back(label);
    }
  }
  else if (!isGoodInt(targetNArg, TARGET_N_ALL)) {
    cerr << "ERROR: " << targetNArg << " is not a valid integer.\n";
    ERROR = true;
  }

  if (REGION_LENGTH < 0) {
    cerr << "ERROR: --length must be greater than 0.\n";
    ERROR = true;
  }
  if (REGION_LENGTH > 0 && USE_SITES) {
    cerr << "ERROR: --length needs --bp; with --sites, windows are counted in sites.\n";
    ERROR = true;
  }
  if (WIN_ANCHOR != 0 && WIN_ANCHOR != 1) {
    cerr << "ERROR: --win-anchor must be 0 or 1 (got " << WIN_ANCHOR << ").\n";
    ERROR = true;
  }
  else if (WIN_ANCHOR == 1 && USE_SITES) {
    cerr << "ERROR: --win-anchor 1 needs --bp; with --sites, windows are counted in sites.\n";
    ERROR = true;
  }

  //---- pairwise statistics (2.3.0) -------------------------------------------
  PairwiseSpec PW;
  PW.dxy = params.getBoolFlag(ARG_DXY);
  PW.fst = params.getBoolFlag(ARG_FST);
  PW.dmin = params.getBoolFlag(ARG_DMIN);
  PW.dminG = params.getBoolFlag(ARG_DMIN_GENO);
  PW.dminH = params.getBoolFlag(ARG_DMIN_HAP_GENO);
  PW.dminGc = params.getBoolFlag(ARG_DMIN_GENO_CALLED);
  const bool PAIRWISE = PW.any();
  const bool PAIRS_GIVEN = params.wasGiven(ARG_PAIRS);
  const string pairsArg = params.getStringFlag(ARG_PAIRS);
  const string PW_FLAGS = "(--dxy, --fst, --dmin, --dmin-geno, --dmin-hap-geno, --dmin-geno-called)";
  bool PAIRS_ALL = true;
  vector< pair<string,string> > PAIRS_LISTED;    //POP:POP entries, as given
  if (PAIRWISE && !POPMAP) {
    cerr << "ERROR: pairwise statistics " << PW_FLAGS << " need --popmap.\n";
    ERROR = true;
  }
  if (PAIRS_GIVEN && !PAIRWISE) {
    cerr << "ERROR: --pairs needs a pairwise statistic " << PW_FLAGS << ".\n";
    ERROR = true;
  }
  if (PAIRWISE && PAIRS_GIVEN && pairsArg != "all") {
    PAIRS_ALL = false;
    vector<string> entries = splitAt(pairsArg, ',');
    bool empty = false;
    set<string> seenPair, reportedPair;
    for (size_t i = 0; i < entries.size(); i++) {
      const string &e = entries[i];
      if (e.empty()) {
        if (!empty) cerr << "ERROR: --pairs has an empty entry.\n";
        empty = true;
        ERROR = true;
        continue;
      }
      vector<string> sides = splitAt(e, ':');
      if (sides.size() != 2 || sides[0].empty() || sides[1].empty()) {
        cerr << "ERROR: --pairs entry \"" << e << "\" is not of the form POP:POP or all.\n";
        ERROR = true;
        continue;
      }
      if (sides[0] == sides[1]) {
        cerr << "ERROR: --pairs entry \"" << e << "\" pairs a population with itself.\n";
        ERROR = true;
        continue;
      }
      if (seenPair.count(e)) {
        if (!reportedPair.count(e)) {
          cerr << "ERROR: --pairs lists " << e << " more than once.\n";
          reportedPair.insert(e);
        }
        ERROR = true;
        continue;
      }
      seenPair.insert(e);
      PAIRS_LISTED.push_back(make_pair(sides[0], sides[1]));
    }
  }
  if (PAIRWISE && (PARTITIONS.size() > 1 || (!PARTITIONS.empty() && PARTITIONS.front() != 0))) {
    cerr << "ERROR: --partition cannot be combined with pairwise statistics.\n";
    ERROR = true;
  }

  string outfile = outfileBase + ".divstats.out";
  string sitesFile = outfileBase + ".sites.out";
  string popsFile = outfileBase + ".populations.out";
  string pairwiseFile = outfileBase + ".pairwise.out";
  string sfFilename = outfileBase + ".sweepfinder.out";

  //Every output file of the run must be creatable, which is checked now so
  //that an unwritable --out fails at once and not after the computation. The
  //files themselves are created only once the data have been read and
  //checked, so a refused run leaves no file behind.
  if (!ERROR) {
    vector<string> toWrite;
    if (SWEEPFINDER) toWrite.push_back(sfFilename);
    else {
      toWrite.push_back(outfile);
      if (NSITES) toWrite.push_back(sitesFile);
      if (MISSING_OUT) toWrite.push_back(popsFile);
      if (PAIRWISE) toWrite.push_back(pairwiseFile);
    }
    for (size_t i = 0; i < toWrite.size(); i++) {
      if (!canWriteFile(toWrite[i])) {
        cerr << "ERROR: Failed to open " << toWrite[i] << " for writing.\n";
        ERROR = true;
      }
    }
  }

  if (ERROR) {
    return 1;
  }

  //---- population map -------------------------------------------------------
  SampleSelection sel;
  vector<string> mapPops;                 //every population of the map, in order of first appearance
  vector<string> chosen;                  //the populations computed, in output order
  vector< pair<int,int> > PAIR_IDX;       //pairwise statistics: the pairs, as indices into `chosen`
  try {
    if (POPMAP) {
      sel.useMap = true;
      sel.mapPath = popmapFilename;
      readPopMap(popmapFilename, &sel, &mapPops);
      set<string> inMap(mapPops.begin(), mapPops.end());
      if (POPULATIONS_GIVEN) {
        bool bad = false;
        for (size_t i = 0; i < CHOSEN_ARG.size(); i++) {
          if (!inMap.count(CHOSEN_ARG[i])) {
            cerr << "ERROR: population " << CHOSEN_ARG[i] << " is not in " << popmapFilename << ".\n";
            bad = true;
          }
        }
        if (bad) return 1;
        chosen = CHOSEN_ARG;
      }
      else {
        chosen = mapPops;
      }
      set<string> inChosen(chosen.begin(), chosen.end());
      bool bad = false;
      for (size_t i = 0; i < TN_POPS.size(); i++) {
        if (!inMap.count(TN_POPS[i])) {
          cerr << "ERROR: --target-n names population " << TN_POPS[i] << ", which is not in " << popmapFilename << ".\n";
          bad = true;
        }
        else if (!inChosen.count(TN_POPS[i])) {
          cerr << "ERROR: --target-n names population " << TN_POPS[i] << ", which is not among the chosen populations.\n";
          bad = true;
        }
      }
      if (bad) return 1;
      if (PAIRWISE) {
        for (size_t i = 0; i < PAIRS_LISTED.size(); i++) {
          const string *side[2] = { &PAIRS_LISTED[i].first, &PAIRS_LISTED[i].second };
          for (int k = 0; k < 2; k++) {
            if (!inMap.count(*side[k])) {
              cerr << "ERROR: --pairs names population " << *side[k] << ", which is not in " << popmapFilename << ".\n";
              bad = true;
            }
            else if (!inChosen.count(*side[k])) {
              cerr << "ERROR: --pairs names population " << *side[k] << ", which is not among the chosen populations.\n";
              bad = true;
            }
          }
        }
        if (bad) return 1;
        if (PAIRS_ALL && chosen.size() < 2) {
          cerr << "ERROR: pairwise statistics need at least two populations; only " << chosen[0] << " is chosen.\n";
          return 1;
        }
      }
      sel.popLabels = chosen;
      if (PAIRWISE) {
        //pairs, as indices of the chosen populations
        map<string,int> idx;
        for (size_t i = 0; i < chosen.size(); i++) idx[chosen[i]] = (int)i;
        if (PAIRS_ALL) {
          for (size_t i = 0; i < chosen.size(); i++)
            for (size_t j = i + 1; j < chosen.size(); j++) PAIR_IDX.push_back(make_pair((int)i, (int)j));
        }
        else {
          for (size_t i = 0; i < PAIRS_LISTED.size(); i++)
            PAIR_IDX.push_back(make_pair(idx[PAIRS_LISTED[i].first], idx[PAIRS_LISTED[i].second]));
        }
        //populations whose unphased heterozygotes matter: both of a pair for
        //--dmin, the first for --dmin-hap-geno
        if ((PW.dmin || PW.dminH) && !HEMI) {
          sel.countUnphased.assign(chosen.size(), 0);
          for (size_t i = 0; i < PAIR_IDX.size(); i++) {
            sel.countUnphased[PAIR_IDX[i].first] = 1;
            if (PW.dmin) sel.countUnphased[PAIR_IDX[i].second] = 1;
          }
        }
      }
    }
    else {
      chosen.push_back("all");
      sel.popLabels = chosen;
    }
  }
  catch (...) {
    return 1;
  }

  HaplotypeData *hapData;
  MapData *mapData;
  //The readers signal failure with `throw 0`, and only parseCommandLine was
  //wrapped -- so a malformed input aborted with SIGABRT and "terminating due
  //to uncaught exception" after its own diagnostic. Catch here and exit 1.
  //VCF/BCF is read in one pass, filling genotypes and positions together;
  //TPED still uses the two-function path.
  MapData *vcfMap = NULL;
  try {
    if (TPED){
      hapData = readHaplotypeDataTPED(tpedFilename);
      sel.rowPop.assign(hapData->nhaps, 0);
      sel.nSamples.assign(1, HEMI ? hapData->nhaps : hapData->nhaps / 2);
    }
    else if (VCF){
      readVariantDataHTS(vcfFilename, HEMI, numThreads, &hapData, &vcfMap, &sel);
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

  //--length: records may not lie past the region. Compared in the input's own
  //coordinates, before the anchoring shift below.
  if (REGION_LENGTH > 0) {
    long long lastPos = mapData->physicalPos[mapData->nloci - 1];
    if (lastPos > REGION_LENGTH) {
      cerr << "ERROR: --length " << REGION_LENGTH << " is shorter than the position of the last site ("
           << mapData->chr << ":" << lastPos << ").\n";
      return 1;
    }
  }

  //--win-anchor 1 is defined as anchor 0 on every physical position reduced
  //by 1, with 1 added back to the window start and end when they are written.
  //Subtracting here, once, is all the rest of the program needs. A record at
  //position 0 would become -1 and fall in no window, so it is refused.
  if (WIN_ANCHOR == 1) {
    for (int i = 0; i < mapData->nloci; i++) {
      if (mapData->physicalPos[i] == 0) {
        cerr << "ERROR: the record at " << mapData->chr << ":0 cannot be placed with --win-anchor 1; "
             << "positions start at 1 with that anchor.\n";
        return 1;
      }
    }
    for (int i = 0; i < mapData->nloci; i++) mapData->physicalPos[i] -= 1;
  }

  //---- one run per population ---------------------------------------------
  //Each population is a view on the rows of the full matrix: its own
  //haplotypes, in VCF order, over every record. The statistics code below is
  //exactly what a VCF holding only that population's samples would run.
  const bool MAPMODE = sel.useMap;
  const int nPops = (int)chosen.size();
  vector<PopRun> pops(nPops);
  for (int p = 0; p < nPops; p++) {
    PopRun &pr = pops[p];
    pr.label = chosen[p];
    pr.nSamples = sel.nSamples[p];
    int cnt = 0;
    for (size_t r = 0; r < sel.rowPop.size(); r++) if (sel.rowPop[r] == p) cnt++;
    pr.hap = new HaplotypeData;
    pr.hap->nhaps = cnt;
    pr.hap->nloci = hapData->nloci;
    pr.hap->data = new char*[cnt];
    int k = 0;
    for (size_t r = 0; r < sel.rowPop.size(); r++) if (sel.rowPop[r] == p) pr.hap->data[k++] = hapData->data[r];
  }
  try {
    for (int p = 0; p < nPops; p++) pops[p].freq = initFreqData(pops[p].hap);
  }
  catch (...) {
    return 1;
  }

  //---- resolve the sample size the whole run will project to -------------
  //Before 2.0.0 each window was projected to its own minimum observed sample
  //size, so n varied from window to window with local missingness and pi, S,
  //D and H were not comparable between windows -- with n absent from the
  //output, nothing downstream could even detect it. One value is now chosen
  //for the entire run (for each population, from 2.2.0).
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
  bool WINDOW_N = params.getBoolFlag(ARG_WINDOW_N_SUB);
  bool ANY_EXPLICIT = (TARGET_N_ALL > 0) || !TN_LIST.empty();

  if (WINDOW_N && ANY_EXPLICIT) {
    cerr << "ERROR: --window-n-sub and --target-n choose the sample size differently.\n";
    return 1;
  }

  //Only pi, S, D and H use the projected spectrum; EHH, pik and the
  //SweepFinder export do not, so a sparse file is not refused for those.
  bool NEED_SFS = (CALC_PI || CALC_S || CALC_TAJ_D || CALC_FAY_WU_H);

  bool stop = false;
  bool printedExplicit1 = false;
  for (int p = 0; p < nPops; p++) {
    PopRun &pr = pops[p];
    FreqData *fd = pr.freq;
    int TARGET_N = TARGET_N_ALL;
    if (TN_LIST.count(pr.label)) TARGET_N = TN_LIST[pr.label];
    pr.targetExplicit = (TARGET_N > 0);
    if (WINDOW_N) {
      TARGET_N = 0;   //per-window minimum
    }
    //Per-site sample sizes, sorted: needed both to pick the default and to
    //report what other choices would cost.
    pr.nExcludeNone = fd->nhaps;   //largest n reachable by EVERY site
    pr.nKeep999 = fd->nhaps;       //largest n reachable by 99.9% of them
    if (fd->nloci > 0) {
      pr.perSite.resize(fd->nloci);
      for (int i = 0; i < fd->nloci; i++)
        pr.perSite[i] = fd->nhaps - fd->nmissing[i];
      sort(pr.perSite.begin(), pr.perSite.end());
      pr.nExcludeNone = pr.perSite[0];
      //Sorted ascending, at most idx sites fall below perSite[idx], so keeping
      //from perSite[idx] up retains at least 99.9%. For fewer than 1000 sites
      //idx is 0 and this is exactly nExcludeNone -- nothing is dropped from a
      //small file on the strength of a fraction that cannot be resolved.
      int idx = (int)(0.001 * fd->nloci);
      if (idx >= fd->nloci) idx = fd->nloci - 1;
      pr.nKeep999 = pr.perSite[idx];
    }

    //NOT an unconditional if: --window-n-sub has already set TARGET_N to 0,
    //meaning "each window's own minimum", and must not be overwritten here.
    if (!pr.targetExplicit && !WINDOW_N) {
      //The default is the n reachable by 99.9% of sites, not by all of them.
      //The all-sites value is set by the single worst-covered site in the file:
      //on data with a coverage tail it can sit far below the typical site, so
      //the whole run pays for a handful of sites. Dropping up to 0.1% of them
      //buys back that sample. The all-sites value is printed below so it can be
      //restored exactly with --target-n.
      TARGET_N = pr.nKeep999;
    }
    pr.targetN = TARGET_N;

    if (NEED_SFS && SFS_SUB && !WINDOW_N && TARGET_N < 2) {
      if (pr.targetExplicit) {
        if (!printedExplicit1) {
          cerr << "ERROR: --target-n must be at least 2; pi, S, D and H are undefined "
               << "for fewer than 2 haplotypes.\n";
          printedExplicit1 = true;
        }
      }
      else {
        long below2 = 0;
        for (int i = 0; i < fd->nloci; i++) if (pr.perSite[i] < 2) below2++;
        char buf[64];
        snprintf(buf, sizeof(buf), "%.2f%%", 100.0 * below2 / fd->nloci);
        if (MAPMODE) cerr << "ERROR: The default sample size for population " << pr.label
                          << " resolves to n = " << TARGET_N << ".\n";
        else cerr << "ERROR: The default sample size resolves to n = " << TARGET_N << ".\n";
        cerr << "  " << below2 << " of " << fd->nloci << " sites (" << buf
             << ") are observed in fewer than 2 haplotypes, more than\n"
             << "  the default may exclude (0.1% of sites, none in a file under 1000 sites).\n";
        if (MAPMODE) cerr << "  Choose n with --target-n " << pr.label << "=N. Sites observed in fewer than n haplotypes are\n";
        else cerr << "  Choose n with --target-n. Sites observed in fewer than n haplotypes are\n";
        cerr << "  then excluded, and the window sums pi, S and H are rescaled for them.\n"
             << "  Sites usable at each n:\n";
        //n = 2, 4, 8, ... and the full sample size
        vector<int> show;
        for (int n = 2; n < fd->nhaps; n *= 2) show.push_back(n);
        show.push_back(fd->nhaps);
        for (unsigned int k = 0; k < show.size(); k++) {
          //perSite is sorted ascending: everything from the first site reaching n is usable
          long usable = pr.perSite.end() - lower_bound(pr.perSite.begin(), pr.perSite.end(), show[k]);
          snprintf(buf, sizeof(buf), "    n = %-5d %6.2f%%\n", show[k], 100.0 * usable / fd->nloci);
          cerr << buf;
        }
      }
      stop = true;
      continue;
    }

    //true when some site cannot reach the target and will be dropped
    pr.canExclude = (SFS_SUB && !WINDOW_N && TARGET_N > pr.nExcludeNone);

    if (SFS_SUB && !WINDOW_N) {
      if (TARGET_N > fd->nhaps) {
        if (MAPMODE) cerr << "ERROR: --target-n " << TARGET_N << " exceeds the " << fd->nhaps
                          << " haplotypes of population " << pr.label << ".\n";
        else cerr << "ERROR: --target-n " << TARGET_N << " exceeds the " << fd->nhaps
                  << " haplotypes in the data.\n";
        stop = true;
        continue;
      }
      for (int i = 0; i < fd->nloci; i++) {
        if (fd->nhaps - fd->nmissing[i] >= TARGET_N) pr.usable++;
      }
      pr.excluded = fd->nloci - pr.usable;
    }
  }
  if (stop) return 1;

  //Progress report: 2.1.0's lines without a map, one line per population with one.
  if (MAPMODE) {
    for (int p = 0; p < nPops; p++) {
      PopRun &pr = pops[p];
      FreqData *fd = pr.freq;
      cerr << "Population " << pr.label << ": " << pr.nSamples << " individuals, "
           << fd->nhaps << " haplotypes; ";
      if (SFS_SUB && !WINDOW_N) {
        cerr << "projecting to n = " << pr.targetN << " (" << pr.usable << " of " << fd->nloci << " sites usable";
        if (fd->nloci > 0) {
          char buf[32];
          snprintf(buf, sizeof(buf), ", %.2f%%", 100.0 * pr.usable / fd->nloci);
          cerr << buf;
        }
        cerr << ").\n";
        if (!pr.targetExplicit && pr.nExcludeNone < pr.targetN) {
          cerr << "  n = " << pr.nExcludeNone << " would exclude no site; "
               << "--target-n sets either explicitly.\n";
        }
      }
      else if (WINDOW_N) cerr << "projecting each window to its own minimum.\n";
      else cerr << "no projection.\n";
    }
  }
  else {
    PopRun &pr = pops[0];
    FreqData *fd = pr.freq;
    if (SFS_SUB && !WINDOW_N) {
      cerr << "Projecting every window to n = " << pr.targetN << " haplotypes ("
           << pr.usable << " of " << fd->nloci << " sites usable";
      if (fd->nloci > 0) {
        char buf[32];
        snprintf(buf, sizeof(buf), ", %.2f%%", 100.0 * pr.usable / fd->nloci);
        cerr << buf;
      }
      cerr << ").\n";

      if (!pr.targetExplicit && pr.nExcludeNone < pr.targetN) {
        cerr << "  n = " << pr.nExcludeNone << " would exclude no site; "
             << "--target-n sets either explicitly.\n";
      }
    }
    else if (WINDOW_N) {
      cerr << "Projecting each window to its own minimum sample size; "
           << "windows are NOT comparable.\n";
    }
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
    FreqData *freqData = pops[0].freq;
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

  vector< pair_t* > *windows = findAllWindows(mapData, WINSIZE, WINSTEP, USE_BP, REGION_LENGTH);
  const int nWin = (int)windows->size();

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
  //Unphased heterozygous genotypes that --dmin and --dmin-hap-geno read in the
  //order written (counted in the populations of the chosen pairs, and only
  //with --dmin in the second population of a pair): one warning, after the
  //Population lines
  long unphasedTotal = 0;
  if (PAIRWISE && !sel.countUnphased.empty()) {
    vector<string> names;
    for (size_t p = 0; p < chosen.size(); p++) {
      if (sel.countUnphased[p] && sel.unphasedHet[p] > 0) {
        unphasedTotal += sel.unphasedHet[p];
        names.push_back(chosen[p]);
      }
    }
    if (unphasedTotal > 0) {
      string who;
      for (size_t k = 0; k < names.size(); k++) who += (k ? ", " : "") + names[k];
      cerr << "WARNING: " << unphasedTotal << (unphasedTotal == 1 ? " heterozygous genotype in " : " heterozygous genotypes in ")
           << who << (unphasedTotal == 1 ? " is" : " are") << " unphased ('/'); "
           << (PW.dmin && PW.dminH ? "--dmin and --dmin-hap-geno use" : (PW.dmin ? "--dmin uses" : "--dmin-hap-geno uses"))
           << " their alleles in the order written.\n";
    }
  }
  cerr << "Calculating " << numStats << " statistics in " << nWin << " windows.\n";
  if (PAIRWISE) {
    cerr << "Calculating " << PW.columns().size() << " pairwise statistics for " << PAIR_IDX.size()
         << " pairs in " << nWin << " windows.\n";
  }

  //One run of the per-window statistics for each population, one after the
  //other (each run uses every thread).
  for (int p = 0; p < nPops; p++) {
    PopRun &pr = pops[p];
    //per-window sample size actually used, and the number of sites that fed the
    //spectrum -- the two things the output must carry if windows are to be
    //interpreted at all
    pr.nhapsUsed  = new int[nWin];
    pr.nSitesUsed = new int[nWin];
    //One contiguous block, with the row pointers indexing into it, rather than
    //an allocation per window.
    pr.resultsBlock = new double[(size_t)nWin * numStats + 1];
    pr.results = new double*[nWin + 1];
    for (int i = 0; i < nWin; i++) pr.results[i] = pr.resultsBlock + (size_t)i * numStats;

    progress_t progress;
    pthread_mutex_init(&progress.lock, NULL);
    progress.done = 0;
    progress.total = (long)nWin;
    progress.lastTenth = 0;
    progress.start = time(NULL);
    progress.announced = false;

    work_order_t **orders = new work_order_t*[numThreads];
    pthread_t *peer = new pthread_t[numThreads];
    for (int i = 0; i < numThreads; i++)
    {
      work_order_t *order = new work_order_t;
      orders[i] = order;
      order->id = i;
      order->numStats = numStats;
      order->TARGET_N = pr.targetN;
      order->nhapsUsed = pr.nhapsUsed;
      order->nSitesUsed = pr.nSitesUsed;
      order->hapData = pr.hap;
      order->mapData = mapData;
      order->freqData = pr.freq;
      order->progress = &progress;
      order->params = &params;
      order->results = pr.results;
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
      delete orders[i];
    }
    delete [] orders;

    if (progress.announced) cerr << "  done.\n";
    pthread_mutex_destroy(&progress.lock);

    delete [] peer;
  }

  //Pairwise statistics: every called gene copy, no projection.
  vector<double> pwResults;
  vector<string> pwCols = PW.columns();
  if (PAIRWISE) {
    PairwiseInput pin;
    pin.hap = hapData;
    pin.rows.assign(nPops, vector<int>());
    for (size_t r = 0; r < sel.rowPop.size(); r++) pin.rows[sel.rowPop[r]].push_back((int)r);
    for (int p = 0; p < nPops; p++) pin.freq.push_back(pops[p].freq);
    pin.copies = HEMI ? 1 : 2;
    pin.hemi = HEMI;
    pin.pairs = PAIR_IDX;
    pin.spec = PW;
    pin.windows = windows;
    pin.useBp = USE_BP;
    pin.winsize = WINSIZE;
    pin.threads = numThreads;
    pwResults = computePairwise(pin);
  }

  //nSNPsUsed appears whenever the resolved target is above the n every site
  //can reach, i.e. whenever any site is excluded -- for any chosen population.
  //That includes the DEFAULT, which keeps 99.9% of sites -- keying this on
  //--target-n being typed would let nSNPs silently overstate what fed the
  //statistic on a default run.
  bool CAN_EXCLUDE = false;
  for (int p = 0; p < nPops; p++) if (pops[p].canExclude) CAN_EXCLUDE = true;

  //All output files are opened now, after every check has passed.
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
  //If one cannot be opened after all (the check above passed, so this is a
  //race), the ones already opened are removed again.
  ofstream fout, fsites, fpops, fpair;
  {
    vector<string> opened;
    string failed;
    fout.open(outfile.c_str(), ios::out | ios::binary);
    if (fout.fail()) failed = outfile;
    else opened.push_back(outfile);
    if (failed.empty() && NSITES) {
      fsites.open(sitesFile.c_str(), ios::out | ios::binary);
      if (fsites.fail()) failed = sitesFile;
      else opened.push_back(sitesFile);
    }
    if (failed.empty() && MISSING_OUT) {
      fpops.open(popsFile.c_str(), ios::out | ios::binary);
      if (fpops.fail()) failed = popsFile;
      else opened.push_back(popsFile);
    }
    if (failed.empty() && PAIRWISE) {
      fpair.open(pairwiseFile.c_str(), ios::out | ios::binary);
      if (fpair.fail()) failed = pairwiseFile;
      else opened.push_back(pairwiseFile);
    }
    if (!failed.empty()) {
      cerr << "ERROR: Failed to open " << failed << " for writing.\n";
      fout.close(); fsites.close(); fpops.close(); fpair.close();
      for (size_t i = 0; i < opened.size(); i++) remove(opened[i].c_str());
      return 1;
    }
  }

  fout << setprecision(PRECISION);

  //Data rows are tab-separated, but the statistic names used to be joined with
  //spaces and appended after a single tab -- so the header had 6 tab-delimited
  //fields where the rows had 9, and both read.table(header=TRUE) and
  //pandas.read_csv(sep='\t') mis-aligned. There was a trailing space too.
  //nhaps is the sample size the window's statistics refer to. Without it,
  //output from different runs -- or from before 2.0.0, where it varied by
  //window -- cannot be told apart or pooled safely.
  if (MAPMODE) fout << "population\t";
  fout << "chr\tstart\tend\tnbps\tnSNPs\tnhaps";
  if (CAN_EXCLUDE) fout << "\tnSNPsUsed";
  for (unsigned int i = 0; i < colNames.size(); i++) fout << "\t" << colNames[i];
  fout << "\n";
  if (NSITES) fsites << "chr\tstart\tend\tnsites\n";
  for (int w = 0; w < nWin; w++) {
    //--win-anchor 1 shifted every position down by one; windows are reported
    //in the input's coordinates.
    long long wStart = windows->at(w)->winStart + WIN_ANCHOR;
    long long wEnd = windows->at(w)->winEnd + WIN_ANCHOR;
    long long nbps = windows->at(w)->winEnd - windows->at(w)->winStart + 1;
    int nSnps = windows->at(w)->end - windows->at(w)->start + 1;
    for (int p = 0; p < nPops; p++) {
      PopRun &pr = pops[p];
      if (MAPMODE) fout << pr.label << "\t";
      fout << mapData->chr << "\t"
        << wStart << "\t"
        << wEnd << "\t"
        << nbps << "\t"
        << nSnps
        << "\t" << pr.nhapsUsed[w];
      if (CAN_EXCLUDE) fout << "\t" << pr.nSitesUsed[w];
      for (int s = 0; s < numStats; s++) {
        //An undefined statistic is NaN internally; what reaches the file is the
        //--na-string token. The default, "nan", is what iostream would print
        //anyway, so the branch matters only when the user asks for something
        //else (NA for R, an empty field, or -999 to restore 1.x output).
        if (std::isnan(pr.results[w][s])) fout << "\t" << NA_STRING;
        else fout << "\t" << pr.results[w][s];
      }
      //"\n" not endl: endl flushes, and flushing once per window turns a
      //buffered write into a syscall per row.
      fout << "\n";
    }
    if (NSITES) fsites << mapData->chr << "\t" << wStart << "\t" << wEnd << "\t" << nSnps << "\n";
  }
  fout.close();
  if (NSITES) fsites.close();

  if (MISSING_OUT) {
    fpops << "population\tn_individuals\tmissing_fraction\n";
    fpops << setprecision(PRECISION > 10 ? PRECISION : 10);
    for (int p = 0; p < nPops; p++) {
      PopRun &pr = pops[p];
      long missingCopies = 0;
      for (int i = 0; i < pr.freq->nloci; i++) missingCopies += pr.freq->nmissing[i];
      double frac = (double)missingCopies / ((double)pr.freq->nloci * (double)pr.freq->nhaps);
      fpops << pr.label << "\t" << pr.nSamples << "\t" << frac << "\n";
    }
    fpops.close();
  }

  if (PAIRWISE) {
    //%.*g with at least 10 significant digits, as <out>.populations.out; an
    //exact zero (of either sign) is written 0, an undefined value as --na-string
    const int pwPrec = PRECISION > 10 ? PRECISION : 10;
    fpair << "chr\tstart\tend\tpop1\tpop2";
    for (size_t c = 0; c < pwCols.size(); c++) fpair << "\t" << pwCols[c];
    fpair << "\n";
    const size_t nPairs = PAIR_IDX.size();
    for (int w = 0; w < nWin; w++) {
      long long wStart = windows->at(w)->winStart + WIN_ANCHOR;
      long long wEnd = windows->at(w)->winEnd + WIN_ANCHOR;
      for (size_t k = 0; k < nPairs; k++) {
        fpair << mapData->chr << "\t" << wStart << "\t" << wEnd << "\t"
              << chosen[PAIR_IDX[k].first] << "\t" << chosen[PAIR_IDX[k].second];
        const double *row = &pwResults[((size_t)w * nPairs + k) * pwCols.size()];
        for (size_t c = 0; c < pwCols.size(); c++) {
          double v = row[c];
          if (std::isnan(v)) fpair << "\t" << NA_STRING;
          else if (v == 0) fpair << "\t0";
          else {
            char buf[64];
            snprintf(buf, sizeof(buf), "%.*g", pwPrec, v);
            fpair << "\t" << buf;
          }
        }
        fpair << "\n";
      }
    }
    fpair.close();
  }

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

    long totalHaps = 0;
    for (int p = 0; p < nPops; p++) totalHaps += pops[p].hap->nhaps;

    flog << "divstats " << VERSION << "\n";
    flog << "run: " << stamp << "\n";
    flog << "command:";
    for (int i = 0; i < argc; i++) flog << " " << argv[i];
    flog << "\n\n";

    flog << "input: " << (TPED ? tpedFilename : vcfFilename) << "\n";
    flog << "haplotypes: " << totalHaps << "\n";
    flog << "loci: " << hapData->nloci << "\n";
    flog << "windows: " << nWin << "\n";
    flog << "window mode: " << (USE_BP ? "--bp (base pairs)" : "--sites (SNP counts)") << "\n";
    flog << "winsize: " << WINSIZE << "\n";
    flog << "winstep: " << params.getIntFlag(ARG_WINSTEP) << "\n";
    if (WIN_ANCHOR == 1) flog << "window anchor: 1\n";
    if (REGION_LENGTH > 0) flog << "region length: " << REGION_LENGTH << "\n";
    flog << "threads: " << numThreads << "\n";
    flog << "na-string: " << NA_STRING << "\n";
    flog << "precision: " << PRECISION << " significant digits\n";

    if (!SFS_SUB) {
      flog << "sfs subsampling: off (--no-sfs-sub); every site uses all called haplotypes\n";
    }
    else if (WINDOW_N) {
      flog << "sfs subsampling: per-window minimum (--window-n-sub); n VARIES between windows\n";
    }
    else if (MAPMODE) {
      flog << "sfs subsampling: per population, see below\n";
    }
    else {
      flog << "sfs subsampling: every window projected to n = " << pops[0].targetN << "\n";
      flog << "  largest n reachable by every site: " << pops[0].nExcludeNone << "\n";
      if (pops[0].canExclude) flog << "  sites below n = " << pops[0].targetN << " are excluded; see the nSNPsUsed column\n";
    }

    if (MAPMODE) {
      flog << "\npopulation map: " << popmapFilename << "\n";
      flog << "populations: " << nPops << " of " << mapPops.size() << " in the map\n";
      flog << "samples in the VCF but not in the map: " << sel.nVcfNotInMap << "\n";
      long notInVcf = 0;
      {
        //map samples the VCF does not have: recomputed from the sample counts
        long inMapAndVcf = sel.nVcfSamples - sel.nVcfNotInMap;
        notInVcf = (long)sel.mapSampleOrder.size() - inMapAndVcf;
      }
      flog << "samples in the map but not in the VCF: " << notInVcf << "\n";
      flog << "  population\tindividuals\thaplotypes\ttarget_n\tlargest_n_every_site\tsites_excluded\n";
      for (int p = 0; p < nPops; p++) {
        PopRun &pr = pops[p];
        flog << "  " << pr.label << "\t" << pr.nSamples << "\t" << pr.hap->nhaps << "\t";
        if (!SFS_SUB) flog << "off";
        else if (WINDOW_N) flog << "per-window";
        else flog << pr.targetN;
        flog << "\t" << pr.nExcludeNone << "\t" << ((SFS_SUB && !WINDOW_N) ? pr.excluded : 0L) << "\n";
      }
    }

    if (PAIRWISE) {
      flog << "\npairwise statistics:";
      for (size_t c = 0; c < pwCols.size(); c++) flog << " " << pwCols[c];
      flog << "\n";
      flog << "pairs: " << PAIR_IDX.size() << (PAIRS_ALL ? " (all)" : " (listed)") << "\n";
      flog << "  pop1\tpop2\n";
      for (size_t k = 0; k < PAIR_IDX.size(); k++)
        flog << "  " << chosen[PAIR_IDX[k].first] << "\t" << chosen[PAIR_IDX[k].second] << "\n";
      if (PW.dmin || PW.dminH) {
        flog << "unphased heterozygous genotypes: ";
        if (unphasedTotal == 0) flog << "none\n";
        else {
          flog << unphasedTotal << " (";
          bool first = true;
          for (size_t p = 0; p < chosen.size(); p++) {
            if (sel.countUnphased[p] && sel.unphasedHet[p] > 0) {
              flog << (first ? "" : ", ") << chosen[p] << " " << sel.unphasedHet[p];
              first = false;
            }
          }
          flog << ")\n";
        }
      }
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
    if (NSITES) flog << "output: " << sitesFile << "\n";
    if (MISSING_OUT) flog << "output: " << popsFile << "\n";
    if (PAIRWISE) flog << "output: " << pairwiseFile << "\n";
    flog.close();
  }

  for (int p = 0; p < nPops; p++) {
    PopRun &pr = pops[p];
    delete [] pr.nhapsUsed;
    delete [] pr.nSitesUsed;
    delete [] pr.results;
    delete [] pr.resultsBlock;
    releaseFreqData(pr.freq);
    delete [] pr.hap->data;     //the rows are released with the full matrix
    delete pr.hap;
  }

  releaseHapData(hapData);
  releaseMapData(mapData);

  return 0;
}
