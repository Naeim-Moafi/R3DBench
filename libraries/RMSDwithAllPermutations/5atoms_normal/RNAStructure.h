#ifndef _RNASTRUCTURE_H_
#define _RNASTRUCTURE_H_

// #include "Nucleotide.h"
#include "Nucleotide_Base3Atoms.h"
#include "structures.h"
#include "random.h"
#include "superimpose.h"


#define		CAPTION			30
//#define		HIST_1D_NUMBER	16
//#define		HIST_2D_NUMBER	1
//#define		HIST_3D_NUMBER	16

#define		DUMMY			-1
#define		ADENINE			0
#define		CYTOSINE		1
#define		GUANINE			2
#define		URACIL			3

#define		MAX_N_CHAINS		52 //from A to Z and from a to z

using namespace std;


class RNAStructure{
	public:
		Atom **atoms;
		Atom **backbone;
		struct Range *chains;
		
		Nucleotide_Base3Atoms *nucleotides;
		
		FILE *trajectoryFile, *pdbAllInOne, *pdbFile, *RMSDsOutput;
		int numberOfNucleotides, numberOfChains;
		char *outputPDB;
		
				
		//functions;
		void allocateMemory();
		void initializeOutput(const char* input, const char* outputPath);
		void initializeOutput(const char* input,const char* outputPath, int currPermutationIndex);
		void calculateEtaThetaMap();
		void createBondsFile(char* name);
		
		double calcRMSD(RNAStructure *rnaStructure, const char *referencePath, const char *targetPath, const char* outputPath);
		
		RNAStructure();
		RNAStructure(const char* path, const char* outputPath, bool if_write);
		~RNAStructure();
			
};

#endif //_RNASTRUCTURE_H_
