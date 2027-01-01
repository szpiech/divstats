#ifndef __DIVSTATS_PAIRWISE_H__
#define __DIVSTATS_PAIRWISE_H__

//Pairwise statistics between two populations of a population map (2.3.0):
//dxy, Hudson's Fst and the minimum-distance family dmin, dminG, dminH, dminGc.
//They use every called gene copy; nothing here is projected or subsampled.

#include <vector>
#include <utility>
#include "divstats-data.h"

struct PairwiseSpec {
   bool dxy, fst, dmin, dminG, dminH, dminGc;
   PairwiseSpec() : dxy(false), fst(false), dmin(false), dminG(false), dminH(false), dminGc(false) {}
   bool any() const { return dxy || fst || dmin || dminG || dminH || dminGc; }
   //the columns written, in output order: dxy fst dmin dminG dminH dminGc
   std::vector<std::string> columns() const;
};

struct PairwiseInput {
   HaplotypeData *hap;                          //every chosen haplotype, as read
   std::vector< std::vector<int> > rows;        //per chosen population: its rows of hap, in order
   std::vector<const FreqData*> freq;           //per chosen population
   int copies;                                  //gene copies per individual: 2, or 1 with --hemi
   bool hemi;
   std::vector< std::pair<int,int> > pairs;     //population indices, in output order
   PairwiseSpec spec;
   const std::vector<pair_t*> *windows;
   bool useBp;
   int winsize;
   int threads;
};

//Returns nWindows * nPairs * nColumns values, laid out window-major, then
//pair, then column. Undefined values (fst, dminGc) are NaN.
std::vector<double> computePairwise(const PairwiseInput &in);

#endif
