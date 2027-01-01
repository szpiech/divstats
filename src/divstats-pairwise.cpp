#include "divstats-pairwise.h"

#include <pthread.h>
#include <stdint.h>
#include <cmath>
#include <limits>

using namespace std;

vector<string> PairwiseSpec::columns() const {
   vector<string> c;
   if (dxy) c.push_back("dxy");
   if (fst) c.push_back("fst");
   if (dmin) c.push_back("dmin");
   if (dminG) c.push_back("dminG");
   if (dminH) c.push_back("dminH");
   if (dminGc) c.push_back("dminGc");
   return c;
}

namespace {

typedef uint64_t word_t;

inline int popcount64(word_t x) { return __builtin_popcountll(x); }

//Bit masks of one population over the records of one window: bit r is record
//start + r. Copy masks say which copies carry allele 0 / allele 1 (neither
//bit: missing). Individual masks say which individuals are called, and
//homozygous 0 or homozygous 1. With --hemi an individual is its single copy,
//homozygous for that allele.
struct PopMasks {
   int nCopies, nInd;
   std::vector<word_t> c0, c1;         //nCopies * words
   std::vector<word_t> gc, g0, g2;     //nInd * words
};

struct Worker {
   const PairwiseInput *in;
   vector<double> *out;
   int id, nThreads;
   int nCols;
   vector<char> needMask;              //population takes part in the dmin family
};

void buildMasks(const PairwiseInput &in, int pop, int start, int nrec, int words, PopMasks &m) {
   const vector<int> &rows = in.rows[pop];
   const int copies = in.copies;
   m.nCopies = (int)rows.size();
   m.nInd = m.nCopies / copies;
   m.c0.assign((size_t)m.nCopies * words, 0);
   m.c1.assign((size_t)m.nCopies * words, 0);
   m.gc.assign((size_t)m.nInd * words, 0);
   m.g0.assign((size_t)m.nInd * words, 0);
   m.g2.assign((size_t)m.nInd * words, 0);
   for (int x = 0; x < m.nCopies; x++) {
      const char *row = in.hap->data[rows[x]];
      word_t *a0 = &m.c0[(size_t)x * words];
      word_t *a1 = &m.c1[(size_t)x * words];
      for (int r = 0; r < nrec; r++) {
         int code = hapCode(row, (long)start + r);     //1 = '0', 2 = '1'
         if (code == 1) a0[r >> 6] |= (word_t)1 << (r & 63);
         else if (code == 2) a1[r >> 6] |= (word_t)1 << (r & 63);
      }
   }
   for (int k = 0; k < m.nInd; k++) {
      word_t *gc = &m.gc[(size_t)k * words];
      word_t *g0 = &m.g0[(size_t)k * words];
      word_t *g2 = &m.g2[(size_t)k * words];
      if (copies == 1) {
         const word_t *a0 = &m.c0[(size_t)k * words];
         const word_t *a1 = &m.c1[(size_t)k * words];
         for (int w = 0; w < words; w++) { g0[w] = a0[w]; g2[w] = a1[w]; gc[w] = a0[w] | a1[w]; }
      }
      else {
         const word_t *a0 = &m.c0[(size_t)(2 * k) * words];
         const word_t *a1 = &m.c1[(size_t)(2 * k) * words];
         const word_t *b0 = &m.c0[(size_t)(2 * k + 1) * words];
         const word_t *b1 = &m.c1[(size_t)(2 * k + 1) * words];
         for (int w = 0; w < words; w++) {
            g0[w] = a0[w] & b0[w];
            g2[w] = a1[w] & b1[w];
            gc[w] = (a0[w] | a1[w]) & (b0[w] | b1[w]);
         }
      }
   }
}

inline double choose2(double x) { return x * (x - 1) / 2; }

void *pairwiseWorker(void *arg) {
   Worker *wk = (Worker *)arg;
   const PairwiseInput &in = *wk->in;
   const PairwiseSpec &sp = in.spec;
   const int nPops = (int)in.rows.size();
   const int nPairs = (int)in.pairs.size();
   const int nWin = (int)in.windows->size();
   const bool needCount = sp.dmin || sp.dminG || sp.dminH || sp.dminGc;
   vector<PopMasks> masks(nPops);

   for (int w = wk->id; w < nWin; w += wk->nThreads) {
      const pair_t *win = in.windows->at(w);
      const int start = win->start;
      const int nrec = (win->end >= win->start) ? (win->end - win->start + 1) : 0;
      const int words = (nrec + 63) / 64;
      const double ell = in.useBp ? (double)in.winsize : (double)(win->winEnd - win->winStart + 1);

      if (needCount && nrec > 0) {
         for (int p = 0; p < nPops; p++)
            if (wk->needMask[p]) buildMasks(in, p, start, nrec, words, masks[p]);
      }

      for (int pr = 0; pr < nPairs; pr++) {
         const int A = in.pairs[pr].first, B = in.pairs[pr].second;
         double *res = &(*wk->out)[((size_t)w * nPairs + pr) * wk->nCols];
         int col = 0;
         const double nan_ = numeric_limits<double>::quiet_NaN();

         double dxyVal = 0, fstVal = nan_;
         if (sp.dxy || sp.fst) {
            const FreqData *fa = in.freq[A], *fb = in.freq[B];
            double sumD = 0, sumNum = 0, sumDen = 0;
            for (int i = start; i < start + nrec; i++) {
               double nA = fa->nhaps - fa->nmissing[i], nB = fb->nhaps - fb->nmissing[i];
               double a1 = fa->count[i], b1 = fb->count[i];
               double a0 = nA - a1, b0 = nB - b1;
               double d = 0;
               bool haveBetween = (nA > 0 && nB > 0);
               if (haveBetween) {
                  double P = nA * nB;
                  double S = a0 * b0 + a1 * b1;
                  d = (P - S) / P;
               }
               sumD += d;
               if (sp.fst && haveBetween) {
                  sumDen += d;
                  if (nA >= 2 && nB >= 2) {
                     double cA = choose2(nA), cB = choose2(nB);
                     double wA = (cA - (choose2(a0) + choose2(a1))) / cA;
                     double wB = (cB - (choose2(b0) + choose2(b1))) / cB;
                     double within = (wA + wB) / 2;
                     sumNum += d - within;
                  }
               }
            }
            dxyVal = sumD / ell;
            if (sumDen != 0) fstVal = sumNum / sumDen;
         }
         if (sp.dxy) res[col++] = dxyVal;
         if (sp.fst) res[col++] = fstVal;

         if (needCount) {
            long dminV = 0, dminGV = 0, dminHV = 0;
            double dminGcV = nan_;
            if (nrec > 0) {
               const PopMasks &ma = masks[A], &mb = masks[B];
               if (sp.dmin) {
                  long best = -1;
                  for (int x = 0; x < ma.nCopies && best != 0; x++) {
                     const word_t *x0 = &ma.c0[(size_t)x * words], *x1 = &ma.c1[(size_t)x * words];
                     for (int y = 0; y < mb.nCopies; y++) {
                        const word_t *y0 = &mb.c0[(size_t)y * words], *y1 = &mb.c1[(size_t)y * words];
                        long d = 0;
                        for (int k = 0; k < words; k++) d += popcount64((x1[k] & y0[k]) | (x0[k] & y1[k]));
                        if (best < 0 || d < best) { best = d; if (best == 0) break; }
                     }
                  }
                  dminV = best < 0 ? 0 : best;
               }
               if (sp.dminH) {
                  long best = -1;
                  for (int x = 0; x < ma.nCopies && best != 0; x++) {
                     const word_t *x0 = &ma.c0[(size_t)x * words], *x1 = &ma.c1[(size_t)x * words];
                     for (int b = 0; b < mb.nInd; b++) {
                        const word_t *b0 = &mb.g0[(size_t)b * words], *b2 = &mb.g2[(size_t)b * words];
                        long h = 0;
                        for (int k = 0; k < words; k++) h += popcount64((x1[k] & b0[k]) | (x0[k] & b2[k]));
                        if (best < 0 || h < best) { best = h; if (best == 0) break; }
                     }
                  }
                  dminHV = best < 0 ? 0 : best;
               }
               if (sp.dminG || sp.dminGc) {
                  long best = -1;
                  bool haveRatio = false;
                  double bestRatio = 0;
                  for (int a = 0; a < ma.nInd; a++) {
                     const word_t *a0 = &ma.g0[(size_t)a * words], *a2 = &ma.g2[(size_t)a * words];
                     const word_t *ac = &ma.gc[(size_t)a * words];
                     for (int b = 0; b < mb.nInd; b++) {
                        const word_t *b0 = &mb.g0[(size_t)b * words], *b2 = &mb.g2[(size_t)b * words];
                        const word_t *bc = &mb.gc[(size_t)b * words];
                        long g = 0, m = 0;
                        for (int k = 0; k < words; k++) {
                           g += popcount64((a2[k] & b0[k]) | (a0[k] & b2[k]));
                           if (sp.dminGc) m += popcount64(ac[k] & bc[k]);
                        }
                        if (best < 0 || g < best) best = g;
                        if (sp.dminGc && m > 0) {
                           double r = (double)g / (double)m;
                           if (!haveRatio || r < bestRatio) { bestRatio = r; haveRatio = true; }
                        }
                     }
                  }
                  dminGV = best < 0 ? 0 : best;
                  if (haveRatio) dminGcV = bestRatio;
               }
            }
            if (sp.dmin) res[col++] = (double)dminV / ell;
            if (sp.dminG) res[col++] = (double)dminGV / ell;
            if (sp.dminH) res[col++] = (double)dminHV / ell;
            if (sp.dminGc) res[col++] = dminGcV;
         }
      }
   }
   return NULL;
}

}  // namespace

vector<double> computePairwise(const PairwiseInput &in) {
   const int nCols = (int)in.spec.columns().size();
   const size_t total = in.windows->size() * in.pairs.size() * (size_t)nCols;
   vector<double> out(total, 0.0);
   if (total == 0) return out;

   vector<char> need(in.rows.size(), 0);
   for (size_t k = 0; k < in.pairs.size(); k++) { need[in.pairs[k].first] = 1; need[in.pairs[k].second] = 1; }

   int nT = in.threads < 1 ? 1 : in.threads;
   if ((size_t)nT > in.windows->size()) nT = (int)in.windows->size();
   vector<Worker> wk(nT);
   for (int t = 0; t < nT; t++) {
      wk[t].in = &in; wk[t].out = &out; wk[t].id = t; wk[t].nThreads = nT;
      wk[t].nCols = nCols; wk[t].needMask = need;
   }
   if (nT == 1) {
      pairwiseWorker(&wk[0]);
   }
   else {
      vector<pthread_t> th(nT);
      vector<char> started(nT, 0);
      vector<int> inlineRun;     //workers whose thread could not be created
      for (int t = 0; t < nT; t++) {
         if (pthread_create(&th[t], NULL, pairwiseWorker, &wk[t]) == 0) started[t] = 1;
         else inlineRun.push_back(t);
      }
      //a worker that got no thread runs here, so its windows are still computed
      for (size_t k = 0; k < inlineRun.size(); k++) pairwiseWorker(&wk[inlineRun[k]]);
      for (int t = 0; t < nT; t++) if (started[t]) pthread_join(th[t], NULL);
    }
   return out;
}
