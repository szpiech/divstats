/* divstats -- htslib-backed variant reader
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
#ifndef __DIVSTATS_HTS_H__
#define __DIVSTATS_HTS_H__

#include <vector>
#include <map>
#include <string>
#include "divstats-data.h"

//Reads VCF, bgzipped VCF and BCF in a SINGLE pass, filling the haplotype
//matrix and the map together. htslib detects the format from the file itself,
//so no flag distinguishes .vcf from .vcf.gz from .bcf.
//
//This replaces readHaplotypeDataVCF + readMapDataVCF, which between them read
//the same file four times: each counted lines, closed the file and read it
//again, and the map pass re-read CHROM and POS off lines the first pass had
//already parsed.
//
//Both output pointers are allocated here and owned by the caller; release them
//with releaseHapData and releaseMapData as before. Throws 0 on any error, to
//match the convention in divstats-data.cpp.
//nThreads is handed to htslib's decoder thread pool. It helps only where
//there is a BGZF stream to inflate in parallel (bgzipped VCF, BCF); on a
//plain-gzip or uncompressed VCF there is nothing to divide up.
//
//SampleSelection says which samples are read. Without a population map every
//sample is read and is population 0. With one (useMap), only the samples of the
//chosen populations are read, in VCF order; the genotypes of the others are not
//examined, so they cannot raise an error. The reader fills rowPop (the
//population of each haplotype row) and nSamples, and stops with an error
//when a chosen population has no sample in the VCF.
struct SampleSelection {
   bool useMap;
   string mapPath;
   vector<string> popLabels;              //chosen populations, in output order
   map<string,string> labelOfSample;      //every sample of the map
   vector<string> mapSampleOrder;         //the map's samples, in file order
   //filled by the reader
   vector<int> rowPop;                    //population index of each haplotype row
   vector<int> nSamples;                  //samples found in the VCF, per population
   int nVcfSamples;
   int nVcfNotInMap;
   //Unphased heterozygous genotypes (two called, different alleles, written
   //with '/'), counted over every record for the populations flagged in
   //countUnphased (one entry per chosen population; empty = none counted).
   //Not counted with --hemi. Filled by the reader.
   vector<char> countUnphased;
   vector<long> unphasedHet;
   SampleSelection() : useMap(false), nVcfSamples(0), nVcfNotInMap(0) {}
};

void readVariantDataHTS(string filename, bool HEMI, int nThreads,
                        HaplotypeData **hapDataOut, MapData **mapDataOut,
                        SampleSelection *sel);

#endif
