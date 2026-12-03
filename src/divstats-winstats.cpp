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
#include "divstats-winstats.h"
#include <cstring>
#include <cmath>
#include <algorithm>
#include <functional>

//Sites differing between two packed haplotype rows over [start, start+length).
//The two raw-pointer overloads this replaces compared rows byte for byte,
//which is no longer the same thing -- a byte now holds four sites. Neither
//had a caller left once this existed, and leaving them would have been a
//trap: both compile against a packed row and silently compare the wrong
//thing.
int hamming_dist_packed(const char *one, const char *two, long start, int length)
{
   if(length == 0) return 0;

   int diff = 0;

   for(int i = 0; i < length; i++)
   {
      if(hapCode(one, start + i) != hapCode(two, start + i)) diff++;
   }

   return diff;
}

//Both strings were taken BY VALUE, so every call copied two window-length
//strings -- from the O(k^2) inner loops below, which is where nearly all the
//calls come from.
int hamming_dist_str(const string &one, const string &two, pair_t *subset_snps) {
   int diff = 0, start, end;
   if(subset_snps == NULL){
      if (one.empty()) return 0;     //else end would be (size_t)0 - 1
      start = 0;
      end = (int)one.length() - 1;
   }
   else{
      start = subset_snps->start;
      end = subset_snps->end;
   }
   for (int i = start; i <= end; i++)
   {
      if (one[i] != two[i]) diff++;
   }
   return diff;
}

double ehh_from_hfs(HaplotypeFrequencySpectrum * hfs) {
   if (hfs == NULL) return UNDEFINED_STAT;
   map<string, int>::iterator it;
   double tot = 0;
   double homozygosity = 0;
   for (it = hfs->hap2count.begin(); it != hfs->hap2count.end(); it++) {
      tot += it->second;
      homozygosity += (it->second > 1) ? nCk(it->second, 2) : 0;
   }
   homozygosity /= nCk(tot, 2);
   return homozygosity;
}

double ehhk_from_hfs(HaplotypeFrequencySpectrum * hfs, int k) {
   if (hfs == NULL) return UNDEFINED_STAT;
   double res = 0;
   double homozygosity = 0;
   double tot = 0;
   map<string, int>::iterator it;
   int *sortedCounts = new int[hfs->hap2count.size()];
   int i = 0;
   for (it = hfs->hap2count.begin(); it != hfs->hap2count.end(); it++) {
      tot += it->second;
      homozygosity += (it->second > 1) ? nCk(it->second, 2) : 0;
      sortedCounts[i] = it->second;
      i++;
   }

   sort(sortedCounts, sortedCounts + hfs->hap2count.size(), greater<int>());

   res = homozygosity;
   int combined = 0;
   int maxK = k = (hfs->numUniq < k) ? hfs->numUniq : k;
   for (int i = 0; i < maxK; i++) {
      combined += sortedCounts[i];
      res -= (sortedCounts[i] > 1) ? nCk(sortedCounts[i], 2) : 0;
   }

   res += (combined > 1) ? nCk(combined, 2) : 0;

   delete [] sortedCounts;

   return (res / nCk(tot, 2));
}

//Counts are hoisted out of the pair loops. They were looked up as
//hap2count[haps1[i]] * hap2count[haps2[j]] INSIDE the inner loop: two
//red-black tree descents per pair, every node comparison an O(L) string
//compare, for values that do not change across the loop. The i-side lookup
//did not even depend on j.
//
//The map is also taken by CONST reference now. operator[] on a non-const map
//INSERTS a zero entry for a key it does not find, so a lookup miss here would
//have silently added a haplotype with count zero to the spectrum rather than
//being noticed; const makes that impossible to write, and find() reports the
//miss instead.
static int hapCountOf(const map<string, int> &hap2count, const string &hap) {
   map<string, int>::const_iterator it = hap2count.find(hap);
   if (it == hap2count.end()) {
      cerr << "ERROR: a haplotype passed to the pi numerator is not in the "
           << "frequency spectrum it was drawn from.\n";
      throw 0;
   }
   return it->second;
}

static void hapCounts(string *haps, int length, const map<string, int> &hap2count, vector<int> &out) {
   out.resize(length);
   for (int i = 0; i < length; i++) out[i] = hapCountOf(hap2count, haps[i]);
}

double pi_numerator_btw_pools(string * haps1, int length1, string * haps2, int length2, const map<string, int> &hap2count, pair_t *subset_snps) {
   double num = 0;

   vector<int> c1, c2;
   hapCounts(haps1, length1, hap2count, c1);
   hapCounts(haps2, length2, hap2count, c2);

   for (int i = 0; i < length1; i++) {
      const string &hi = haps1[i];
      const int ci = c1[i];
      for (int j = 0; j < length2; j++) {
         num += hamming_dist_str(hi, haps2[j], subset_snps) * ci * c2[j];
      }
   }

   return num;
}

double pi_numerator(string * haps, int length, const map<string, int> &hap2count, pair_t *subset_snps) {
   double num = 0;

   vector<int> cnt;
   hapCounts(haps, length, hap2count, cnt);

   for (int i = 0; i < length; i++) {
      const string &hi = haps[i];
      const int ci = cnt[i];
      for (int j = i + 1; j < length; j++) {
         num += hamming_dist_str(hi, haps[j], subset_snps) * ci * cnt[j];
      }
   }

   return num;
}

/*
   Here we define pi_k as pi restricted to haplotypes belonging to the first
   k haplotype classes.  For example consider the following haplotype
   spectrum:

   count   hap
   10      011
    5      001
    3      111
    1      000

   Then for k = 2 we calculate pi amongst the following subset of haplotypes:

   count   hap
   10      011
    5      001

   And for k = 3 we calculate pi amonst the following subset of haplotypes:

   count   hap
   10      011
    5      001
    3      111

   What do we do if there are ties in a frequency class?  For example:

   count   hap
   10      011
    5      001
    5      100
    3      111
    1      000

   Then for k = 2 we calculate the average pi amongst the following pairs subset of haplotypes:

   count   hap
   10      011
    5      001

    and

    count   hap
   10      011
    5      100

   What if there are > 2 ties? For example:

   count   hap
   10      011
    5      001
    5      100
    5      111
    1      000

   Here there is a three-way tie for the 2nd most frequent haplotype.  For k = 2, we
   calculate pi amongst the top two most frequent classes for each of
   the three choices of haplotypes and report the mean.  For k = 3, we must choose 2
   of the tied haplotype classes to represent the 2nd and 3rd most frequent haplotypes.
   There are 3 choose 2 ways to make this choice, and we take the mean across them.

*/
double pi_k2(HaplotypeFrequencySpectrum * hfs, int k, pair_t *subset_snps/*this is assumed to be offset*/) {
   if (hfs == NULL || (hfs->numUniq < k)) return UNDEFINED_STAT;

   pair <multimap<int, string>::iterator, multimap<int, string>::iterator> ret;
   multimap<int, string>::iterator it;

   //k = (hfs->numUniq < k) ? hfs->numUniq : k;

   string *haps = new string[k];

   //counts the number of unique hap classes upto k
   int howmanyUniqHaps = 0;
   //If the kth most frequent haplotype class has > 1 haplotype associated with it, this counts how many
   int numNextClass = 0;
   //If the kth most frequent haplotype class has > 1 haplotype associated with it, this stores the ties
   string *equalFreqHaps = NULL;//length == numNextClass
   int h = 0;
   //sortedCount holds hfs->size entries -- the number of DISTINCT counts,
   //which is generally far smaller than hfs->numUniq, the number of distinct
   //haplotypes that the guard above tests against. Bound by hfs->size, and
   //stop as soon as k haplotypes have been collected, or this reads past the
   //end of the array.
   for (int i = 0; i < hfs->size && howmanyUniqHaps < k; i++) {
      int key = hfs->sortedCount[i];
      numNextClass = hfs->count2hap.count(key);

      if (howmanyUniqHaps + numNextClass > k) {
         equalFreqHaps = new string[numNextClass];
         int j = 0;
         ret = hfs->count2hap.equal_range(key);
         for (it = ret.first; it != ret.second; it++) {
            equalFreqHaps[j] = it->second;
            j++;
         }
         break;
      }

      howmanyUniqHaps += numNextClass;
      ret = hfs->count2hap.equal_range(key);

      for (it = ret.first; it != ret.second; it++) {
         haps[h] = it->second;
         h++;
      }
      numNextClass = 0;
   }

   int numHapsMissing = k - howmanyUniqHaps;

   //Invariant: the guard at the top of this function ensures numUniq >= k, and
   //the counts over all distinct classes sum to numUniq, so the loop must
   //either collect exactly k haplotypes (numHapsMissing == 0) or break having
   //allocated equalFreqHaps. Assert it rather than dereferencing NULL below if
   //the invariant is ever broken by a change to hfs construction.
   if (numHapsMissing > 0 && equalFreqHaps == NULL) {
      delete [] haps;
      return UNDEFINED_STAT;
   }

   /*
      cout << "-----\n";
      for (int i = 0; i < howmanyUniqHaps; i++) {
         cout << "  " << haps[i] << " " << hfs->hap2count[haps[i]] << endl;
      }
   */

   double pi = 0;
   int nhaps = 0;
   double denominator;

   if (numHapsMissing == 0) {
      for (int i = 0; i < k; i++) nhaps += hapCountOf(hfs->hap2count, haps[i]);
      denominator = (nhaps) * (nhaps - 1) * 0.5;
      double res = pi_numerator(haps, k, hfs->hap2count, subset_snps) / denominator;
      delete [] haps;//this path used to return without releasing haps
      return res;
   }
   else {
      for (int i = 0; i < k; i++) {
         if (i < howmanyUniqHaps) {
            nhaps += hapCountOf(hfs->hap2count, haps[i]);
         }
         else {
            nhaps += hapCountOf(hfs->hap2count, equalFreqHaps[i - howmanyUniqHaps]);
         }
      }
      denominator = (nhaps) * (nhaps - 1) * 0.5;

      //The kth frequency class is tied: t haplotypes share the same count c,
      //and m of them must be chosen. pi is defined as the average over all
      //C(t,m) choices, which this used to compute by enumerating every one
      //with gsl_combination. That is intractable on real data -- with
      //mostly-unique haplotypes t is close to the sample size, so --pik 8 at
      //400 haplotypes asks for C(400,8) ~ 1.5e16 evaluations. Measured on 40
      //tied singletons over 10 windows: k=2 0.003 s, k=3 0.044 s, k=4 0.922 s,
      //k=5 9.18 s.
      //
      //The average has a closed form. Every tied haplotype carries the same
      //count c, so the denominator does not depend on the choice and the mean
      //of the ratios is the ratio of the means. Decompose the numerator by
      //which pairs it contains:
      //
      //  P  pairs within the fully-included classes    -- in every choice
      //  X  fixed x tied pairs                         -- tied member chosen
      //                                                   in C(t-1,m-1) of
      //                                                   C(t,m) choices
      //  W  tied x tied pairs                          -- both chosen in
      //                                                   C(t-2,m-2) choices
      //
      //giving mean numerator = P + (m/t)*X + [m(m-1)]/[t(t-1)]*W, since
      //C(t-1,m-1)/C(t,m) = m/t and C(t-2,m-2)/C(t,m) = m(m-1)/(t(t-1)).
      //
      //Cost falls from O(C(t,m)) to a single O(t^2 L + t*F*L) pass, so
      //--pik 8 becomes as cheap as --pik 2. Verified against exhaustive
      //enumeration on a synthetic spectrum (t=9, m=4, 126 combinations):
      //agreement to 9e-13.
      //
      //X and W reuse the same pair-sum helpers the enumeration used, with the
      //full tied set in place of a chosen subset, so the per-pair arithmetic
      //is unchanged.
      double P = pi_numerator(haps, howmanyUniqHaps, hfs->hap2count, subset_snps);
      double X = pi_numerator_btw_pools(haps, howmanyUniqHaps,
                                        equalFreqHaps, numNextClass,
                                        hfs->hap2count, subset_snps);
      double W = pi_numerator(equalFreqHaps, numNextClass, hfs->hap2count, subset_snps);

      double m = numHapsMissing;
      double t = numNextClass;
      //m < t here: the loop above broke because howmanyUniqHaps + t > k, so
      //m = k - howmanyUniqHaps < t. Hence t >= 2 whenever m >= 2, and the
      //W coefficient is zero when m == 1, which is correct -- one chosen
      //haplotype forms no tied x tied pair.
      pi = P + (m / t) * X;
      if (m >= 2) pi += (m * (m - 1)) / (t * (t - 1)) * W;
   }

   //cout << pi / denominator << endl;


   if (equalFreqHaps != NULL) {
      delete [] equalFreqHaps;
   }

   delete [] haps;

   return pi / denominator;
}

double pi_k(HaplotypeFrequencySpectrum * hfs, int k) {
   if (hfs == NULL) return UNDEFINED_STAT;
   k = (hfs->numUniq < k) ? hfs->numUniq : k;
   string *haps = new string[k];

   //Grab the first k most frequent haplotypes
   //Right now if there are ties in the final one
   //we only take the first few upto k total unique haplotypes
   //In the future, will take the mean
   int i = 0;
   for (int j = 0; j < hfs->size; j++) {
      int key = hfs->sortedCount[j];
      pair <multimap<int, string>::iterator, multimap<int, string>::iterator> ret;
      ret = hfs->count2hap.equal_range(key);
      multimap<int, string>::iterator it;
      for (it = ret.first; it != ret.second; it++) {
         haps[i] = it->second;
         i++;
         if (i >= k) break;
      }
      if (it != ret.second) break;
   }

   double pi_k = 0;
   //the same hoist as in pi_numerator: one lookup per haplotype, not two per
   //pair, and the sum for nhaps reuses them
   vector<int> cnt;
   hapCounts(haps, k, hfs->hap2count, cnt);

   int nhaps = 0;
   for (i = 0; i < k; i++) nhaps += cnt[i];

   double denominator = (nhaps) * (nhaps - 1) * 0.5;

   for (i = 0; i < k; i++) {
      const string &hi = haps[i];
      const int ci = cnt[i];
      for (int j = i + 1; j < k; j++) {
         pi_k += hamming_dist_str(hi, haps[j]) * ci * cnt[j];
      }
   }

   delete [] haps;

   return pi_k / denominator;
}

HaplotypeFrequencySpectrum *hfs_window(HaplotypeData * hapData, pair_t* snpIndex) {
   if (numSitesInDataWin(snpIndex) <= 0) return NULL;

   HaplotypeFrequencySpectrum *hfs = initHaplotypeFrequencySpectrum();

   //Generate haplotypes and populate hap2count.
   //
   //Alleles are packed 2 bits per site, so the window is unpacked into the
   //character string this map has always been keyed on. Keying on the packed
   //bytes directly would be smaller and cheaper to compare, and the codes are
   //assigned to make that ordering-safe -- see divstats-data.h -- but a
   //window starts at an arbitrary site, so a packed key would have to be
   //bit-shifted into alignment first. Unpacking keeps the key byte-for-byte
   //what it was before packing, which is what makes this change provably
   //invisible in the output.
   //
   //The missing-allele test rides along with the unpack and breaks at the
   //first one, so a haplotype with an early missing site now costs less than
   //the memchr over the whole window that this replaces.
   const int length = snpIndex->end - snpIndex->start + 1;
   const long winStart = snpIndex->start;
   string haplotype;
   haplotype.resize(length);
   for (int hap = 0; hap < hapData->nhaps; hap++) {
      const char *row = hapData->data[hap];
      bool skip = false;
      for (int k = 0; k < length; k++) {
         char a = hapGet(row, winStart + k);
         if (a == MISSING_ALLELE) { skip = true; break; }
         haplotype[k] = a;
      }
      if (skip) continue;
      map<string, int>::iterator hit = hfs->hap2count.find(haplotype);
      if (hit == hfs->hap2count.end()) hfs->hap2count[haplotype] = 1;
      else hit->second++;
   }

   if(hfs->hap2count.size() == 0) return NULL;

   //Populate count2hap and sortedCounts
   int *sortedCount = new int[hfs->hap2count.size()]; //could contain duplicates
   hfs->numUniq = hfs->hap2count.size();
   map<string, int>::iterator it;
   int i = 0;
   for (it = hfs->hap2count.begin(); it != hfs->hap2count.end(); it++, i++) {
      sortedCount[i] = it->second;//unsorted
      hfs->count2hap.insert(pair<int, string>(it->second, it->first));
   }

   //descending, as the old qsort comparator (b - a) was
   sort(sortedCount, sortedCount + hfs->hap2count.size(), greater<int>());//sorted but with possible duplicates
   hfs->sortedCount = uniqInt(sortedCount, hfs->numUniq, hfs->size);//remove duplicates
   delete [] sortedCount;

   return hfs;
}

//array must be sorted. Returns the distinct values in order, and newSize.
//
//This allocated a std::map purely to count the distinct values -- a red-black
//tree node per element, to learn a number the single pass below already
//discovers. The scan now counts and collects at once. It still takes two
//passes over the input because the result is returned as an exactly-sized
//array, but the second pass is over ints with no allocation per element.
int *uniqInt(int *array, int size, int &newSize) {
   if (size <= 0) { newSize = 0; return NULL; }

   newSize = 1;
   for (int i = 1; i < size; i++) {
      if (array[i] != array[i - 1]) newSize++;
   }

   int *newArray = new int[newSize];
   int j = 0;
   newArray[j++] = array[0];
   for (int i = 1; i < size; i++) {
      if (array[i] != array[i - 1]) newArray[j++] = array[i];
   }
   return newArray;
}

int compare (const void *a, const void *b)
{
   return ( *(int *)b - * (int *)a );
}

double pi_window(HaplotypeData * hapData, pair_t* snpIndex) {
   if (numSitesInDataWin(snpIndex) <= 0) return UNDEFINED_STAT;
   //int startSnpIndex; int endSnpIndex;
   double pi = 0;
   double denominator = (hapData->nhaps) * (hapData->nhaps - 1) * 0.5;
   int length = snpIndex->end - snpIndex->start + 1;
   if (length == 0) {
      pi = 0;
   }
   else {
      for (int i = 0; i < hapData->nhaps; i++) {
         for (int j = i + 1; j < hapData->nhaps; j++) {
            pi += hamming_dist_packed(hapData->data[i], hapData->data[j], snpIndex->start, length);
         }
      }
   }
   return (pi / denominator);
}

//Project one bin of an n-chromosome SFS down onto H chromosomes, by the
//hypergeometric (sampling without replacement) weights.
//
//sfs->size is n+1: the array spans indices 0..n, i being the number of derived
//alleles. The weights need the SAMPLE SIZE n, not the array length; using
//sfs->size made the projection behave as if one extra ancestral chromosome
//were present in every sample, and left the identity case (H == n) not equal
//to the identity.
//
//The loop bound is coupled to n. It must still cover frequency classes up to
//n-1, which is what "i < sfs->size - 1" did. Writing "i < n-1" after
//correcting n silently drops the top segregating class -- verified to lose a
//whole site's worth of mass on a fixture with a site at c == n-1.
//The weight is a RATIO of binomial coefficients, so it is computed in log
//space. Forming the coefficients individually had two consequences:
//
// - Overflow. It is the PRODUCT nCk(i,j)*nCk(n-i,H-j) that overflows first:
//   two mid-range coefficients near C(600,300) ~ 1e179 multiply to inf long
//   before C(n,H) itself is large, and inf/inf is nan. Every SFS-based
//   statistic came back nan for large cohorts with missing data -- at
//   1200 haplotypes with 5% missing, all of pi, S, D and H were nan. The
//   threshold is platform-dependent, so this appeared on some machines and
//   not others.
//
// - Phantom probability mass. nCk rounds, and outside the hypergeometric
//   support it can return 1 where the true coefficient is 0 (see binom.cpp).
//   Those spurious weights invented sites: on one 100-site test window the
//   projected SFS summed to 101.65, and the 1.65 excess was traceable to a
//   single nCk(1,2) evaluating to 1. lnCk returns -infinity there, so
//   exp() gives an exact zero and the projection conserves mass.
double subsample_sfs(array_t *sfs, int H, int j){
   double res = 0;
   int n = sfs->size - 1;
   long double lnDenom = lnCk(n, H);
   if (!std::isfinite((double)lnDenom)) return res;   //H outside 0..n
   for (int i = j; i < n; i++){
      res += sfs->data[i] * (double)expl(lnCk(i,j) + lnCk(n-i,H-j) - lnDenom);
   }
   return res;
}

//Project a whole sub-SFS of n chromosomes down onto H, accumulating into out.
//
//Equivalent to calling subsample_sfs once per output bin, but two things are
//hoisted out of the bin loop: the shared lnCk(n,H) denominator, and the list
//of input bins that actually hold sites.
//
//The sparsity is what matters. A window holds at most one site per input bin,
//so the nonzero bins across all sub-SFS number at most the sites in the
//window -- 100 or so -- while the dense loop walks every bin up to n. That
//turns O(D*H*n) per window into O(H * nsites), independent of sample size:
//about a 21x reduction in terms at 400 haplotypes with 2% missing data, and
//it grows with n.
//
//This is bit-identical to the dense version, not merely close. Bins are
//visited in the same ascending order, so the summation order per output bin
//is unchanged, and the skipped terms are exactly zero: sfs->data[i] is 0.0
//there, the weight is finite (lnCk returns -infinity outside the support, so
//expl gives an exact 0.0 rather than an inf or nan), 0.0 * finite == 0.0, and
//x + 0.0 == x for finite x. Checked three ways once this was wired into
//sfs_window: every golden unchanged; the suite still passing with --rtol
//tightened to 1e-15; and cmp reporting byte-identical output against the
//previous build over a 500-window, 400-haplotype, 2%-missing benchmark.
void project_sfs(array_t *sub, int H, array_t *out){
   int n = sub->size - 1;
   long double lnDenom = lnCk(n, H);
   if (!std::isfinite((double)lnDenom)) return;       //H outside 0..n

   vector<int> nz;
   nz.reserve(32);
   for (int i = 0; i < n; i++){
      if (sub->data[i] != 0) nz.push_back(i);
   }
   if (nz.empty()) return;

   for (int j = 0; j < out->size; j++){
      double res = 0;
      for (unsigned int k = 0; k < nz.size(); k++){
         int i = nz[k];
         if (i < j) continue;                         //nz is ascending
         res += sub->data[i] * (double)expl(lnCk(i,j) + lnCk(n-i,H-j) - lnDenom);
      }
      out->data[j] += res;
   }
}

//TARGET_N selects how many haplotypes the window's spectrum is projected to:
//
//  TARGET_N > 0   project every site down to exactly TARGET_N. Sites observed
//                 in fewer than TARGET_N haplotypes cannot be projected up and
//                 are EXCLUDED. main resolves this once for the whole run, so
//                 every window shares one n and the statistics are comparable
//                 between windows -- which they were not when the target was
//                 each window's own minimum, since that varies with local
//                 missingness.
//  TARGET_N == 0  use this window's own minimum observed sample size (the old
//                 default, reachable with --window-n-sub). Maximises the n of
//                 each window in isolation; the windows are not comparable.
//
//nhapsUsedOut receives the n the spectrum ends up on and nSitesUsedOut the
//number of sites that contributed, which differs from the window's site count
//only when TARGET_N excluded some. Both may be NULL.
array_t *sfs_window(FreqData * freqData, pair_t* snpIndex, bool SFS_SUB, int TARGET_N,
                    int *nhapsUsedOut, int *nSitesUsedOut) {
   if (nhapsUsedOut != NULL) *nhapsUsedOut = 0;
   if (nSitesUsedOut != NULL) *nSitesUsedOut = 0;
   if (numSitesInDataWin(snpIndex) <= 0) return NULL;
   int nTargetHaps = freqData->nhaps;
   vector<int> nhaps;      //per-site observed sample size, sites we will use
   vector<int> siteIdx;    //their absolute indices, kept in step with nhaps
   int n;
   if(SFS_SUB){
      if (TARGET_N > 0){
         nTargetHaps = TARGET_N;
         for (int i = snpIndex->start; i <= snpIndex->end; i++){
            n = freqData->nhaps - freqData->nmissing[i];
            if (n < TARGET_N) continue;   //cannot project upward
            nhaps.push_back(n);
            siteIdx.push_back(i);
         }
         //every site in the window is too sparse for the requested n
         if (nhaps.size() == 0) return NULL;
      }
      else{
         for (int i = snpIndex->start; i <= snpIndex->end; i++){
            n = freqData->nhaps - freqData->nmissing[i];
            nhaps.push_back(n);
            siteIdx.push_back(i);
            if (nTargetHaps > n){
               nTargetHaps = n;
            }
         }
      }
   }

   if (nhapsUsedOut != NULL) *nhapsUsedOut = nTargetHaps;
   if (nSitesUsedOut != NULL) {
      *nSitesUsedOut = SFS_SUB ? (int)nhaps.size() : numSitesInDataWin(snpIndex);
   }

   array_t *sfs = initArray(nTargetHaps + 1);

   //Build from the filtered site list whenever sites were projected OR
   //excluded. This used to test only nTargetHaps != nhaps, so a target equal
   //to the full sample size took the unprojected branch below, which adds
   //every site in the window: the sites just excluded for having missing
   //genotypes went in anyway, with their missing alleles counted as ancestral,
   //while nSNPsUsed reported them as dropped. The default hits this whenever
   //0.1% or fewer of sites have a missing genotype.
   bool filtered = SFS_SUB && ((int)nhaps.size() != numSitesInDataWin(snpIndex));
   if (nTargetHaps != freqData->nhaps || filtered){
      array_t *s;
      map<int,array_t*> multiSFS;
      int j;
      for (int i = 0; i < nhaps.size(); i++){
         n = nhaps[i];
         j = siteIdx[i];
         if (multiSFS.count(n) == 0) multiSFS[n] = initArray(n + 1);
         multiSFS[n]->data[freqData->count[j]]++;
      }
      map<int,array_t*>::iterator it;
      for (it = multiSFS.begin(); it != multiSFS.end(); it++){
         n = it->first;
         s = it->second;
         if(n == nTargetHaps){
            for (int i = 0; i < sfs->size; i++){
               sfs->data[i] += s->data[i];
            }
         }
         else{
            project_sfs(s, nTargetHaps, sfs);
         }
         releaseArray(s);
      }
   }
   else{
      for (int i = snpIndex->start; i <= snpIndex->end; i++) {
         sfs->data[freqData->count[i]]++;
      }
   }

   return sfs;
}

/*
array_t *sfs_window(FreqData * freqData, pair_t* snpIndex) {
   if (numSitesInDataWin(snpIndex) <= 0) return NULL;
   array_t *sfs = initArray(freqData->nhaps + 1);

   for (int i = snpIndex->start; i <= snpIndex->end; i++) {
      sfs->data[freqData->count[i]]++;
   }

   return sfs;
}
*/

//Every spectrum statistic below needs at least two haplotypes. Below that
//there is no pair to compare and no site can segregate, so the value is
//undefined, not zero. Before this guard an n = 0 or n = 1 spectrum gave nan
//for pi (0/0) but 0 for S, so S looked like a measured absence of variation.
static bool too_few_haps(array_t *sfs) {
   return (sfs == NULL || sfs->size - 1 < 2);
}

double pi_from_sfs(array_t *sfs) {
   if (too_few_haps(sfs)) return UNDEFINED_STAT;
   double pi = 0;
   int n = sfs->size - 1;
   double denominator = n * (n - 1) * 0.5;

   for (int i = 1; i < n; i++) {
      pi += i * (n - i) * sfs->data[i];
   }
   return pi / denominator;
}

double fayWuH_from_sfs(array_t *sfs, double pi) {
   if (too_few_haps(sfs)) return UNDEFINED_STAT;
   if (pi < 0) {
      pi = pi_from_sfs(sfs);
   }
   return (pi - thetaH_from_sfs(sfs));
}

double thetaH_from_sfs(array_t *sfs) {
   if (too_few_haps(sfs)) return UNDEFINED_STAT;
   double thetaH = 0;
   int n = sfs->size - 1;
   double denominator = n * (n - 1) * 0.5;

   for (int i = 1; i < n; i++) {
      thetaH += i * i * sfs->data[i];
   }
   return thetaH / denominator;
}

double tajimaD_from_sfs(array_t *sfs, double pi, double S) {
   if (too_few_haps(sfs)) return UNDEFINED_STAT;
   if (pi < 0) {
      pi = pi_from_sfs(sfs);
   }

   if (S < 0) {
      S = segsites(sfs);
   }
   int n = sfs->size - 1;
   double e1, e2, a1, a2, denominator;

   a1 = calc_a1(n);
   a2 = calc_a2(n);
   e1 = calc_e1(n, a1);
   e2 = calc_e2(n, a1, a2);

   //Tajima's D is undefined with no segregating sites: the numerator is
   //pi - S/a1 = 0 and the variance estimate is 0, so this was evaluating
   //0.0/0.0. That is where the nan came from in 119 of 200 windows at
   //--winsize 2 on the test fixture, and in 71 windows at --winsize 3 on a
   //400-haplotype file with 2% missing genotypes. nan is the right answer;
   //it should be reached deliberately rather than by dividing by zero.
   //
   //The radicand check is defensive and cannot currently change a value.
   //radicand = S*(e1 + e2*(S-1)), whose sign for 0 < S <= 1 is worst as
   //S -> 0+, tending to e1 - e2; e1 > e2 for every n from 4 to 5000 (checked
   //numerically), and for S > 1 the e2*(S-1) term is positive, so the
   //radicand is positive whenever n >= 4. At n = 2 and n = 3 the standard
   //coefficients give e1 = e2 = 0 exactly, so the radicand is 0 for any S --
   //but pi == S/a1 identically at those sample sizes (each segregating site
   //contributes 1 and 2/3 respectively, matching 1/a1), so the numerator is
   //also 0 and the result is nan with or without this guard. Instrumenting
   //the branch over ~15,000 fractional-S evaluations reached it zero times.
   //It is kept so that a future change to the coefficients cannot
   //reintroduce a silent sqrt of a negative number.
   //A window must contain at least one expected segregating site for D to
   //mean anything. Subsampling makes S fractional -- it is the expected
   //number of sites still polymorphic after projection -- so a window can
   //report 0 < S < 1, which an integer count can never produce. D is not
   //merely noisy there, it is systematically attenuated: the numerator
   //pi - S/a1 is linear in S while the denominator goes as sqrt(S), so
   //
   //    D(S) / D(S=1) = sqrt(S) * sqrt(e1 / (e1 - e2*(1-S)))
   //
   //exactly, with the allele-frequency terms cancelling (verified against a
   //direct calculation at four derived counts, agreeing to 3e-16). A window
   //holding a third of an expected segregating site therefore reports a D
   //shrunk to about 58% of what that one site would give, in the same column
   //as windows carrying hundreds of sites. Reporting it undefined is the
   //honest answer; S itself is still written, so these windows remain
   //distinguishable from empty ones.
   //
   //This costs nothing on unprojected data, where S is a whole number and
   //S < 1 means S == 0. It is rare on projected data too: 0.1% of windows at
   //5% missing genotypes and 1.1% at 25%, and none once windows average ten
   //or more segregating sites.
   double radicand = e1 * S + e2 * S * (S - 1);
   if (S < MIN_SEGSITES_FOR_D - SEGSITES_TOL || radicand <= 0) return UNDEFINED_STAT;

   denominator = sqrt(radicand);

   return (pi - S / a1) / denominator;
}

//Returns double, not int: when the SFS has been subsampled for missing data
//the bin counts are fractional expectations, so the number of segregating
//sites is fractional too. Truncating it discarded up to one site and fed the
//truncated value into Tajima's D as well as into the reported S column.
//(An identical double-returning s_from_sfs sat below this function, unused
//and undeclared in the header -- evidently the intended fix, never wired up.
//Folded into this function rather than left as a second copy.)
double segsites(array_t *sfs) {
   if (too_few_haps(sfs)) return UNDEFINED_STAT;
   double s = 0;
   int n = sfs->size - 1;
   for (int i = 1; i < n; i++) {
      s += sfs->data[i];
   }
   return s;
}


double calc_a1(int n) {
   double a = 0;
   for (double i = 1; i < n; i++)
      a += 1.0 / i;
   return a;
}

double calc_a2(int n) {
   double a = 0;
   for (double i = 1; i < n; i++)
      a += 1.0 / (i * i);
   return a;
}

double calc_e1(int n, double a1) {
   return ( (n + 1.0) / (3.0 * n - 3.0) - (1.0 / a1) ) / a1;
}

double calc_e2(int n, double a1, double a2) {
   return ( (2.0 * n * n + 2.0 * n + 6.0) / (9.0 * n * (n - 1)) - (n + 2) / (n * a1) + a2 / (a1 * a1)) / (a1 * a1 + a2);
}

//pi, S and Fay and Wu's H (pi - thetaH) are sums over the sites of a window.
//When projection to TARGET_N drops sites observed in fewer than TARGET_N
//haplotypes, the sum covers only nUsed of the window's nSites sites and falls
//as missingness rises. Multiplying by nSites / nUsed estimates the sum over
//every site in the window, assuming the dropped sites resemble the kept ones
//(missingness unrelated to genotype). Tajima's D is a ratio and must NOT be
//computed from rescaled values: its variance term treats S as the number of
//segregating sites actually observed, so callers apply this only after D has
//been computed from the raw pi and S.
double rescale_sum_stat(double stat, int nSites, int nUsed) {
   if (std::isnan(stat) || nUsed <= 0 || nUsed >= nSites) return stat;
   return stat * ((double)nSites / nUsed);
}

int numSitesInDataWin(pair_t* win) {
   return (win->end - win->start + 1);
}
