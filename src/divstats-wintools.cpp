#include "divstats-wintools.h"
#include <cstdio>


vector< pair_t* > *findAllWindows(MapData *mapData, int WINSIZE, int WINSTEP, bool USE_BP, long long LENGTH) {
	vector< pair_t* > *windows = new vector< pair_t* >;
	int numSnps = mapData->nloci;
	if (USE_BP){
		long long firstPos = mapData->physicalPos[0];
		long long lastPos = mapData->physicalPos[numSnps - 1];
		long long W = WINSIZE, T = WINSTEP;
		int snpIndexStart = 0;

		//Where the windows start. Without --length, at the EARLIEST window on
		//the grid that still reaches the first SNP (windows used to start at
		//coordinate 0 whatever the data, so a region at 100 Mb emitted
		//100,000 empty rows first). Windows overlap when WINSTEP < WINSIZE, so
		//that is the first multiple of WINSTEP at or after
		//firstPos - WINSIZE + 1: any earlier window ends before firstPos and
		//is provably empty. The grid stays anchored at 0, so every window that
		//holds data keeps its coordinates. With --length the region starts at
		//coordinate 0 and every window of it is written, empty ones included.
		long long firstStart = 0;
		long long E = lastPos;       //the coordinate the last window must reach
		if (LENGTH > 0) {
			if (LENGTH - 1 > E) E = LENGTH - 1;
		}
		else {
			long long lo = firstPos - W + 1;
			if (lo > 0) firstStart = ((lo + T - 1) / T) * T;
		}

		//Every window that ends before E is written, and then the next one if
		//it starts at or before E. 2.1.0 wrote only the first kind, which
		//dropped the window holding the last site. At most one window is
		//added: with overlapping windows, later windows that also hold the
		//last site are not written.
		for (long long s = firstStart; ; s += T) {
			long long e = s + W - 1;
			if (e >= E && s > E) break;
			pair_t *snps = findInclusiveSNPIndicies(snpIndexStart, s, WINSIZE, mapData);
			windows->push_back(snps);
			snpIndexStart = snps->start;
			if (e >= E) break;
		}
	}
	else{//USE_SITES
		//Full windows first, as in 2.1.0.
		int i = 0;
		int lastEnd = -1;
		for (; i + WINSIZE - 1 < numSnps; i += WINSTEP){
			pair_t* snps = new pair_t;
			snps->start = i;
			snps->end = i+WINSIZE-1;
			snps->winStart = mapData->physicalPos[i];
			snps->winEnd = mapData->physicalPos[i+WINSIZE-1];
			windows->push_back(snps);
			lastEnd = snps->end;
		}
		//Then the next window, holding the records that remain, unless the
		//last one written already reaches the last record or the next window
		//begins after it.
		if (lastEnd < numSnps - 1 && i <= numSnps - 1) {
			pair_t* snps = new pair_t;
			snps->start = i;
			snps->end = numSnps - 1;
			snps->winStart = mapData->physicalPos[i];
			snps->winEnd = mapData->physicalPos[numSnps - 1];
			windows->push_back(snps);
		}
	}
	return windows;
}

void releaseAllWindows(vector< pair_t* > *windows) {
	for (int i = 0; i < windows->size(); i++) delete windows->at(i);
	delete windows;
	return;
}

//The column names are a pure function of the command line, but they used to be
//assembled as a side effect of thread 0 processing window 0
//(`if (i == 0) (*names) += "pi ";`). Two consequences: a run that produced zero
//windows emitted a header with no statistic columns at all, and any change to
//how windows are scheduled would silently desynchronise the header from the
//data. numStats was computed separately in main by arithmetic that mirrored the
//branch structure here by hand, which is a second copy of the same knowledge.
//
//This returns the names in the order calc_stats fills results[][], so main can
//write the header before any thread starts and take numStats from the count.
//It must stay in lockstep with the two blocks below; the runtime check in main
//compares the count against what calc_stats actually wrote.
vector<string> buildColumnNames(param_t *params, bool DO_PARTITION) {
	vector<string> names;
	vector<int> PIK_CHOICE    = params->getIntListFlag(ARG_PIK);
	vector<int> EHH_WINS      = params->getIntListFlag(ARG_EHH);
	vector<int> EHHK_CHOICES  = params->getIntListFlag(ARG_EHHK);
	vector<int> PARTITIONS    = params->getIntListFlag(ARG_PARTITION);
	vector<double> EHH_CM     = params->getDoubleListFlag(ARG_EHH_CM);
	bool EHH_PART = params->getBoolFlag(ARG_EHH_PART);

	//whole-window statistics, in STATS order
	for (int j = 0; j < NOPTS; j++) {
		if (STATS[j].compare(ARG_PI) == 0 && params->getBoolFlag(ARG_PI)) {
			names.push_back("pi");
		}
		else if (STATS[j].compare(ARG_PIK) == 0 && PIK_CHOICE[0] != 0) {
			for (unsigned int k = 0; k < PIK_CHOICE.size(); k++)
				names.push_back("pi" + int2str(PIK_CHOICE[k]));
		}
		else if (STATS[j].compare(ARG_SEGSITES) == 0 && params->getBoolFlag(ARG_SEGSITES)) {
			names.push_back("S");
		}
		else if (STATS[j].compare(ARG_EHH) == 0 && EHH_WINS[0] != 0) {
			for (unsigned int w = 0; w < EHH_WINS.size(); w++)
				names.push_back("ehh_" + int2str(EHH_WINS[w]));
		}
		else if (STATS[j].compare(ARG_EHHK) == 0 && EHHK_CHOICES[0] != 0) {
			for (unsigned int w = 0; w < EHH_WINS.size(); w++)
				for (unsigned int k = 0; k < EHHK_CHOICES.size(); k++)
					names.push_back("ehh" + int2str(EHHK_CHOICES[k]) + "_" + int2str(EHH_WINS[w]));
		}
		else if (STATS[j].compare(ARG_EHH_CM) == 0 && EHH_CM[0] != 0) {
			for (unsigned int w = 0; w < EHH_CM.size(); w++)
				names.push_back("ehhcm_" + dbl2str(EHH_CM[w]));
		}
		else if (STATS[j].compare(ARG_TAJ_D) == 0 && params->getBoolFlag(ARG_TAJ_D)) {
			names.push_back("D");
		}
		else if (STATS[j].compare(ARG_FAY_WU_H) == 0 && params->getBoolFlag(ARG_FAY_WU_H)) {
			names.push_back("H");
		}
	}

	//per-partition statistics, labelled A, B, C ... in partition order
	if (DO_PARTITION) {
		for (unsigned int p = 0; p < PARTITIONS.size(); p++) {
			string partStr(1, (char)('A' + p));
			for (int j = 0; j < NOPTS; j++) {
				if (STATS[j].compare(ARG_PI) == 0 && params->getBoolFlag(ARG_PI)) {
					names.push_back("pi_" + partStr);
				}
				else if (STATS[j].compare(ARG_PIK) == 0 && PIK_CHOICE[0] != 0) {
					for (unsigned int k = 0; k < PIK_CHOICE.size(); k++)
						names.push_back("pi" + int2str(PIK_CHOICE[k]) + "_" + partStr);
				}
				else if (STATS[j].compare(ARG_SEGSITES) == 0 && params->getBoolFlag(ARG_SEGSITES)) {
					names.push_back("S_" + partStr);
				}
				else if (STATS[j].compare(ARG_TAJ_D) == 0 && params->getBoolFlag(ARG_TAJ_D)) {
					names.push_back("D_" + partStr);
				}
				else if (STATS[j].compare(ARG_FAY_WU_H) == 0 && params->getBoolFlag(ARG_FAY_WU_H)) {
					names.push_back("H_" + partStr);
				}
				else if (STATS[j].compare(ARG_EHH) == 0 && EHH_WINS[0] != 0 && EHH_PART) {
					names.push_back("ehh_" + partStr);
				}
				else if (STATS[j].compare(ARG_EHHK) == 0 && EHHK_CHOICES[0] != 0 && EHH_PART) {
					for (unsigned int k = 0; k < EHHK_CHOICES.size(); k++)
						names.push_back("ehh" + int2str(EHHK_CHOICES[k]) + "_" + partStr);
				}
			}
		}
	}

	return names;
}

void calc_stats(void *order) {
	work_order_t *p = (work_order_t *)order;
	HaplotypeData *hapData = p->hapData;
	MapData *mapData = p->mapData;
	FreqData *freqData = p->freqData;
	param_t *params = p->params;
	vector< pair_t* > *windows = p->windows;
	int WINSIZE = params->getIntFlag(ARG_WINSIZE);
	double **results = p->results;
	int id = p->id;
	int numStats = p->numStats;
	vector<int> PIK_CHOICE = params->getIntListFlag(ARG_PIK);
	vector<int> EHH_WINS = params->getIntListFlag(ARG_EHH);
	vector<int> EHHK_CHOICES = params->getIntListFlag(ARG_EHHK);
	vector<int> PARTITIONS = params->getIntListFlag(ARG_PARTITION);
		vector<double> EHH_CM = params->getDoubleListFlag(ARG_EHH_CM);
	bool DO_PARTITION = p->DO_PARTITION;
	bool USE_BP = p->USE_BP;
	bool SFS_SUB = p->SFS_SUB;
	int TARGET_N = p->TARGET_N;
	int *nhapsUsed = p->nhapsUsed;
	int *nSitesUsed = p->nSitesUsed;
	progress_t *progress = p->progress;

	int numThreads = params->getIntFlag(ARG_THREADS);
	//These must be initialized: each is assigned only inside a conditional
	//branch below but released unconditionally at the end of every window
	//iteration, so leaving them indeterminate frees a garbage pointer.
	array_t *sfs = NULL, *partition_sfs = NULL;
	HaplotypeFrequencySpectrum *hfs = NULL, *partition_hfs = NULL, *pik_hfs = NULL;
	pair_t *snps = NULL, *partition_snps = NULL;
	//EHH sub-window spectra, shared between the --ehh and --ehhk branches
	//within one window. Holds at most EHH_WINS.size() entries.
	vector<HaplotypeFrequencySpectrum*> ehh_hfs_cache;


	//Which statistics are switched on. These were read from params INSIDE the
	//per-window loop -- windows x NOPTS lookups into a std::map<string,...>
	//keyed on strings, each an O(log n) walk with string comparisons at every
	//node. Worse, params is shared by every worker thread and getBoolFlag is a
	//non-const member, so the threads were all calling into the same container
	//concurrently for the whole run. Read once here, before any thread reaches
	//the loop, and the map is never touched again.
	bool CALC_PI   = params->getBoolFlag(ARG_PI);
	bool CALC_S    = params->getBoolFlag(ARG_SEGSITES);
	bool CALC_D    = params->getBoolFlag(ARG_TAJ_D);
	bool CALC_H    = params->getBoolFlag(ARG_FAY_WU_H);
	bool EHH_PART  = params->getBoolFlag(ARG_EHH_PART);
	bool DO_PIK    = (PIK_CHOICE[0]    != 0);
	bool DO_EHH    = (EHH_WINS[0]      != 0);
	bool DO_EHHK   = (EHHK_CHOICES[0]  != 0);
	bool DO_EHHCM  = (EHH_CM[0]        != 0);

	bool NEED_SFS = (CALC_PI || CALC_S || CALC_D || CALC_H);

	//Cycle over all windows and calculate stats
	for (int i = id; i < windows->size(); i += numThreads) {
		snps = windows->at(i);

		//Reset per-window: whatever the previous iteration allocated has
		//already been released, so these must not be carried over.
		ehh_hfs_cache.clear();
		sfs = NULL;
		pik_hfs = NULL;
		partition_sfs = NULL;

		if (NEED_SFS) sfs = sfs_window(freqData, snps, SFS_SUB, TARGET_N, &nhapsUsed[i], &nSitesUsed[i]);
		else { nhapsUsed[i] = freqData->nhaps; nSitesUsed[i] = numSitesInDataWin(snps); }

		int s = 0;
		int s_pi = MISSING; //note storage location of pi if it exists
		//useful for calculating Taj's D or F&W's H
		int s_S = MISSING;
		int s_H = MISSING;
		for (int j = 0; j < NOPTS; j++) {
			if (STATS[j].compare(ARG_PI) == 0 && CALC_PI) {
				results[i][s] = pi_from_sfs(sfs);
				s_pi = s;
				s++;
			}
			else if (STATS[j].compare(ARG_PIK) == 0 && DO_PIK) {
				pik_hfs = hfs_window(hapData, snps);
				for (int k = 0; k < PIK_CHOICE.size(); k++) {
					results[i][s] = pi_k2(pik_hfs, PIK_CHOICE[k]);
					s++;
				}
			}
			else if (STATS[j].compare(ARG_SEGSITES) == 0 && CALC_S) {
				results[i][s] = segsites(sfs);
				s_S = s;
				s++;
			}
			//--ehh and --ehhk are separate STATS entries over the SAME
			//sub-windows, and each used to call getEHHWindows and then
			//hfs_window itself -- so asking for both built every sub-window's
			//haplotype spectrum twice and discarded the first copy. The
			//spectra are cached here rather than computing both statistics in
			//one branch, which would mean writing into two different column
			//blocks from one place on the assumption that they are adjacent.
			//This way each branch still fills its own columns in its own
			//order, so the output cannot shift.
			else if (STATS[j].compare(ARG_EHH) == 0 && DO_EHH) {
				vector< pair_t* > *ehh_windows = getEHHWindows(snps->start, snps->winStart, WINSIZE, EHH_WINS, mapData, USE_BP);
				for (unsigned int w = 0; w < ehh_windows->size(); w++) {
					hfs = hfs_window(hapData, ehh_windows->at(w));
					results[i][s] = ehh_from_hfs(hfs);
					s++;
					//hfs may be NULL for an empty sub-window; the cache keeps
					//it either way so indices line up with ehh_windows
					if (DO_EHHK) ehh_hfs_cache.push_back(hfs);
					else releaseHaplotypeFrequencySpectrum(hfs);
				}
				releaseAllWindows(ehh_windows);
			}
			else if (STATS[j].compare(ARG_EHHK) == 0 && DO_EHHK) {
				if (!ehh_hfs_cache.empty()) {
					//--ehh already built these over the same sub-windows
					for (unsigned int w = 0; w < ehh_hfs_cache.size(); w++) {
						for (unsigned int k = 0; k < EHHK_CHOICES.size(); k++) {
							results[i][s] = ehhk_from_hfs(ehh_hfs_cache[w], EHHK_CHOICES[k]);
							s++;
						}
					}
				}
				else {
					vector< pair_t* > *ehh_windows = getEHHWindows(snps->start, snps->winStart, WINSIZE, EHH_WINS, mapData, USE_BP);
					for (unsigned int w = 0; w < ehh_windows->size(); w++) {
						hfs = hfs_window(hapData, ehh_windows->at(w));
						for (unsigned int k = 0; k < EHHK_CHOICES.size(); k++) {
							results[i][s] = ehhk_from_hfs(hfs, EHHK_CHOICES[k]);
							s++;
						}
						releaseHaplotypeFrequencySpectrum(hfs);
					}
					releaseAllWindows(ehh_windows);
				}
			}
			else if (STATS[j].compare(ARG_EHH_CM) == 0 && DO_EHHCM) {
				//subwindows measured in map units, centred on the parent
				//window's genetic midpoint
				vector< pair_t* > *cm_windows = getEHHWindowsGenetic(snps, EHH_CM, mapData);
				for (unsigned int w = 0; w < cm_windows->size(); w++) {
					hfs = hfs_window(hapData, cm_windows->at(w));
					results[i][s] = ehh_from_hfs(hfs);
					s++;
					releaseHaplotypeFrequencySpectrum(hfs);
				}
				releaseAllWindows(cm_windows);
			}
			else if (STATS[j].compare(ARG_TAJ_D) == 0 && CALC_D) {
				if (s_pi >= 0 && s_S >= 0) results[i][s] = tajimaD_from_sfs(sfs, results[i][s_pi], results[i][s_S]);
				else if (s_pi < 0 && s_S >= 0) results[i][s] = tajimaD_from_sfs(sfs, s_pi, results[i][s_S]);
				else if (s_pi >= 0 && s_S < 0) results[i][s] = tajimaD_from_sfs(sfs, results[i][s_pi], s_S);
				else results[i][s] = tajimaD_from_sfs(sfs);
				s++;
			}
			else if (STATS[j].compare(ARG_FAY_WU_H) == 0 && CALC_H) {
				if (s_pi >= 0) results[i][s] = fayWuH_from_sfs(sfs, results[i][s_pi]);
				else results[i][s] = fayWuH_from_sfs(sfs);
				s_H = s;
				s++;
			}
		}

		//Rescale the window sums only now, after D and H have read the raw
		//pi and S above (see rescale_sum_stat).
		if (NEED_SFS) {
			int nSites = numSitesInDataWin(snps);
			if (s_pi >= 0) results[i][s_pi] = rescale_sum_stat(results[i][s_pi], nSites, nSitesUsed[i]);
			if (s_S >= 0)  results[i][s_S]  = rescale_sum_stat(results[i][s_S],  nSites, nSitesUsed[i]);
			if (s_H >= 0)  results[i][s_H]  = rescale_sum_stat(results[i][s_H],  nSites, nSitesUsed[i]);
		}

		releaseArray(sfs);

		if (DO_PARTITION) {
			char part[2];
			part[0] = 'A';
			part[1] = '\0';
			vector< pair_t* > *partition_windows = getPartitionWindows(snps->start, snps->winStart, PARTITIONS, mapData, USE_BP);
			for (int p = 0; p < partition_windows->size(); p++) {
				int s_pi0 = MISSING;
				int s_S0 = MISSING;
				int s_H0 = MISSING;
				int partHapsUsed = 0, partSitesUsed = 0;
				string partStr(part);
				partition_snps = partition_windows->at(p);
				partition_sfs = NULL;
				if (NEED_SFS) partition_sfs = sfs_window(freqData, partition_snps, SFS_SUB, TARGET_N, &partHapsUsed, &partSitesUsed);

				for (int j = 0; j < NOPTS; j++) {
					if (STATS[j].compare(ARG_PI) == 0 && CALC_PI) {
						results[i][s] = pi_from_sfs(partition_sfs);
						s_pi0 = s;
						s++;
					}
					else if (STATS[j].compare(ARG_PIK) == 0 && DO_PIK) {
						pair_t *shifted_snps = new pair_t;
						shifted_snps->start = partition_snps->start - snps->start;
						shifted_snps->end = partition_snps->end - snps->start;
						for (int k = 0; k < PIK_CHOICE.size(); k++) {
							results[i][s] = pi_k2(pik_hfs, PIK_CHOICE[k], shifted_snps);
							s++;
						}
						delete shifted_snps;
					}
					else if (STATS[j].compare(ARG_SEGSITES) == 0 && CALC_S) {
						results[i][s] = segsites(partition_sfs);
						s_S0 = s;
						s++;
					}
					else if (STATS[j].compare(ARG_TAJ_D) == 0 && CALC_D) {
						if (s_pi0 >= 0 && s_S0 >= 0) results[i][s] = tajimaD_from_sfs(partition_sfs, results[i][s_pi0], results[i][s_S0]);
						else if (s_pi0 < 0 && s_S0 >= 0) results[i][s] = tajimaD_from_sfs(partition_sfs, s_pi0, results[i][s_S0]);
						else if (s_pi0 >= 0 && s_S0 < 0) results[i][s] = tajimaD_from_sfs(partition_sfs, results[i][s_pi0], s_S0);
						else results[i][s] = tajimaD_from_sfs(partition_sfs);
						s++;
					}
					else if (STATS[j].compare(ARG_FAY_WU_H) == 0 && CALC_H) {
						if (s_pi0 >= 0) results[i][s] = fayWuH_from_sfs(partition_sfs, results[i][s_pi0]);
						else results[i][s] = fayWuH_from_sfs(partition_sfs);
						s_H0 = s;
						s++;
					}
					else if (STATS[j].compare(ARG_EHH) == 0 && DO_EHH && EHH_PART) {
						hfs = hfs_window(hapData, partition_snps);
						results[i][s] = ehh_from_hfs(hfs);
						s++;
						releaseHaplotypeFrequencySpectrum(hfs);
					}
					else if (STATS[j].compare(ARG_EHHK) == 0 && DO_EHHK && EHH_PART) {

						hfs = hfs_window(hapData, partition_snps);
						for (int k = 0; k < EHHK_CHOICES.size(); k++) {
							results[i][s] = ehhk_from_hfs(hfs, EHHK_CHOICES[k]);
							s++;
						}
						releaseHaplotypeFrequencySpectrum(hfs);

					}
				}
				//as for the whole window: after D and H have used the raw values
				if (NEED_SFS && partition_sfs != NULL) {
					int nSites = numSitesInDataWin(partition_snps);
					if (s_pi0 >= 0) results[i][s_pi0] = rescale_sum_stat(results[i][s_pi0], nSites, partSitesUsed);
					if (s_S0 >= 0)  results[i][s_S0]  = rescale_sum_stat(results[i][s_S0],  nSites, partSitesUsed);
					if (s_H0 >= 0)  results[i][s_H0]  = rescale_sum_stat(results[i][s_H0],  nSites, partSitesUsed);
				}
				part[0]++;
				releaseArray(partition_sfs);
			}
		}
		releaseHaplotypeFrequencySpectrum(pik_hfs);
		for (unsigned int c = 0; c < ehh_hfs_cache.size(); c++)
			releaseHaplotypeFrequencySpectrum(ehh_hfs_cache[c]);
		ehh_hfs_cache.clear();

		//Progress. Only report once the run has been going a couple of
		//seconds, so short runs stay silent and a scan that takes hours
		//still reports every 10%.
		if (progress != NULL) {
			pthread_mutex_lock(&progress->lock);
			progress->done++;
			int tenth = (int)((10 * progress->done) / progress->total);
			if (tenth > progress->lastTenth &&
			    difftime(time(NULL), progress->start) >= 2.0) {
				progress->lastTenth = tenth;
				progress->announced = true;
				cerr << "  " << (10 * tenth) << "% (" << progress->done
				     << " of " << progress->total << " windows)\n";
			}
			pthread_mutex_unlock(&progress->lock);
		}

		//The header is built independently in main, by buildColumnNames, from
		//the same flags. If the two ever disagree the columns silently
		//misalign with their names, so check rather than assume.
		if (s != numStats) {
			cerr << "ERROR: window " << i << " produced " << s
			     << " statistics but the header declares " << numStats
			     << "; buildColumnNames and calc_stats have drifted apart.\n";
			throw 0;
		}
	}
	return;
}

//EHH subwindows placed by GENETIC distance. The parent window's genetic
//midpoint is the mean of its first and last SNP's map positions, and each
//subwindow takes the SNPs within +/- width/2 of that point.
//
//This is the only thing in divstats that reads geneticPos. Before --ehh-cm,
//a genetic map was mandatory for every EHH calculation and then never
//consulted: subwindows were placed by physical position in both --sites and
//--bp mode, so users produced a recombination map for a computation that
//ignored it. Widths in map units are comparable between regions of differing
//recombination rate, which a width in base pairs is not.
vector< pair_t* > *getEHHWindowsGenetic(pair_t *parentWin, vector<double> &EHH_CM, MapData *mapData) {
	vector< pair_t* > *ehh_windows = new vector< pair_t* >;
	int numSnps = mapData->nloci;

	for (unsigned int i = 0; i < EHH_CM.size(); i++) {
		pair_t *snps = new pair_t;

		//An empty parent window has no midpoint to centre on.
		if (parentWin->end < parentWin->start) {
			snps->start = parentWin->start;
			snps->end = parentWin->start - 1;
			snps->winStart = parentWin->winStart;
			snps->winEnd = parentWin->winEnd;
			ehh_windows->push_back(snps);
			continue;
		}

		double mid = 0.5 * (mapData->geneticPos[parentWin->start] +
		                    mapData->geneticPos[parentWin->end]);
		double lo = mid - 0.5 * EHH_CM[i];
		double hi = mid + 0.5 * EHH_CM[i];

		//Clamp to the parent window: a subwindow may not reach outside it,
		//matching the constraint --ehh already documents.
		int a = parentWin->start;
		while (a <= parentWin->end && mapData->geneticPos[a] < lo) a++;
		int b = a;
		while (b <= parentWin->end && b < numSnps && mapData->geneticPos[b] <= hi) b++;
		b--;

		snps->start = a;
		snps->end = b;	//end < start means no SNP falls in the subwindow
		snps->winStart = (b >= a) ? mapData->physicalPos[a] : parentWin->winStart;
		snps->winEnd   = (b >= a) ? mapData->physicalPos[b] : parentWin->winEnd;
		ehh_windows->push_back(snps);
	}
	return ehh_windows;
}

//%g gives the shortest round-trip-ish form, so 0.05 stays "0.05" and 1.0
//becomes "1" -- stable column names without trailing zeros.
string dbl2str(double d) {
	char buf[32];
	snprintf(buf, sizeof(buf), "%g", d);
	return string(buf);
}

string int2str(int i) {
	//buffer[10] with sprintf was one byte short of the type: INT_MIN prints
	//as "-2147483648", 11 characters plus the terminator. Reachable only
	//through a negative flag value today, but the buffer should fit what the
	//type can hold.
	char buffer[16];
	snprintf(buffer, sizeof(buffer), "%d", i);
	return string(buffer);
}

vector< pair_t* > *getPartitionWindows(int snpStart, long long winStart, vector<int> &PARTITIONS, MapData *mapData, bool USE_BP) {
	vector< pair_t* > *partition_windows = new vector< pair_t* >;
	if (USE_BP){
		int partitionSnpIndexStart = snpStart;
		long long partitionCurrWinStart = winStart;
		for (int i = 0; i < PARTITIONS.size(); i++) {
			pair_t *partition_snps = findInclusiveSNPIndicies(partitionSnpIndexStart, partitionCurrWinStart, PARTITIONS[i], mapData);
			partition_windows->push_back(partition_snps);
			//The next partition's records come after this one's. This used to
			//pass partition_snps->end, which for an EMPTY partition is
			//start - 1: -1 when the window holds the first record of the input
			//outside its first partition, so the next search began at
			//physicalPos[-1] and read outside the array (nan or a wrong value
			//in the partition columns, differing from run to run). An empty
			//partition passes its own start on, which is where the next record
			//is.
			partitionSnpIndexStart = (partition_snps->end >= partition_snps->start) ? partition_snps->end + 1 : partition_snps->start;
			partitionCurrWinStart += PARTITIONS[i];
		}
	}
	else{//USE_SITES
		int numSnps = mapData->nloci;
		int currStart = snpStart;
		int currEnd = -1;
		for (int i = 0; i < PARTITIONS.size(); i++){
			pair_t *partition_snps = new pair_t;
			currEnd = currStart + PARTITIONS[i] - 1;
			partition_snps->start = currStart;
			partition_snps->end = (currEnd >= numSnps) ? numSnps -1 : currEnd;
			partition_windows->push_back(partition_snps);
			currStart = currEnd + 1;
		}
	}
	return partition_windows;
}

vector< pair_t* > *getEHHWindows(int snpStart, long long winStart, int WINSIZE, vector<int> &EHH_WINS, MapData *mapData, bool USE_BP) {
	vector< pair_t* > *ehh_windows = new vector< pair_t* >;
	if(USE_BP){
		for (int i = 0; i < EHH_WINS.size(); i++) {
			pair_t *snps = findInclusiveSNPIndicies(snpStart, (long long)( winStart + (WINSIZE * 0.5) - (EHH_WINS[i] * 0.5) ) , EHH_WINS[i], mapData);
			ehh_windows->push_back(snps);
		}
	}
	else{//USE_SITES
		double mid = (WINSIZE - 1) * 0.5 + snpStart;
		for (int i = 0; i < EHH_WINS.size(); i++) {
			pair_t *snps = new pair_t;
			if (EHH_WINS[i] % 2 == 0){
				snps->start = int(mid - (EHH_WINS[i] * 0.5) + 0.5);
				snps->end = int(mid + (EHH_WINS[i] * 0.5));
			}
			else{
				if (WINSIZE % 2 == 0){
					snps->start = int(mid - (EHH_WINS[i] * 0.5) + 1);
					snps->end = int(mid + (EHH_WINS[i] * 0.5) - 1);
				}
				else{
					snps->start = int(mid - (EHH_WINS[i] * 0.5) + 0.5);
					snps->end = int(mid + (EHH_WINS[i] * 0.5));
				}
			}
			//A partly filled last window (--sites) keeps the nominal place of
			//its sub-windows, which may reach past the last record.
			if (snps->end >= mapData->nloci) snps->end = mapData->nloci - 1;
			ehh_windows->push_back(snps);
		}
	}
	return ehh_windows;
}


pair_t* findInclusiveSNPIndicies(int startSnpIndex, long long currWinStart, int WINSIZE, MapData* mapData) {

	long long currWinEnd = currWinStart + WINSIZE - 1;
	int endSnpIndex = startSnpIndex;
	int numSnps = mapData->nloci;

	pair_t* snps = new pair_t;
	snps->winStart = currWinStart;
	snps->winEnd = currWinEnd;
	if (mapData->physicalPos[numSnps - 1] < currWinStart) {
		snps->start = numSnps;
		snps->end = numSnps - 1;
		return snps;
	}

	//The window is [currWinStart, currWinEnd] inclusive at both ends, as the
	//function name says. The previous walk was
	//
	//	while (physicalPos[endSnpIndex] < currWinEnd) { endSnpIndex++; ... }
	//	endSnpIndex--;
	//
	//which dropped a SNP sitting exactly on currWinEnd: the loop stops as soon
	//as the position is not strictly less than the end, so for equality it
	//stops ON the SNP that belongs in the window, and the decrement then
	//excludes it. With --bp and a round --winsize, positions landing exactly on
	//a boundary are common, and such a SNP was counted in neither the window
	//that should have contained it nor the next one.
	//
	//The bound test also broke the last window. It read
	//`if (endSnpIndex >= numSnps - 1) break;` after the increment, so the walk
	//stopped at numSnps - 1 and the unconditional decrement then gave
	//numSnps - 2 -- discarding the final SNP of the data whenever the last
	//window extended past it. The clamp on the next line tested
	//`endSnpIndex >= numSnps`, which that break made unreachable.
	while (startSnpIndex < numSnps && mapData->physicalPos[startSnpIndex] < currWinStart) {
		startSnpIndex++;
	}
	endSnpIndex = startSnpIndex;
	while (endSnpIndex < numSnps && mapData->physicalPos[endSnpIndex] <= currWinEnd) {
		endSnpIndex++;
	}
	endSnpIndex--;	//last SNP at or before currWinEnd; startSnpIndex-1 if none

	snps->start = startSnpIndex;
	snps->end = endSnpIndex;	//end < start means the window holds no SNPs
	return snps;
}