#include "read_pdb.h"
#include "Nucleotide_Base3Atoms.h"
#include <iostream>
#include <fstream>



using namespace std;

int main(int argc, char* argv[])
{
	if(argc < 3)
	{
		cout << "usage: ./extractSeqFromPDB PDBFile.pdb seqFile.seq(output)" << endl;
	}
	
	T_read_pdb inputPDB;
	const char* inputPDBName = argv[1];
	const char* seqFileName = argv[2];
	inputPDB.read_file(inputPDBName);
	int numberOfNucleotides = inputPDB.get_n_residues();
	int numberOfNucleotidesInCurrChain;
	int numberOfChains = inputPDB.get_n_chains();
	vector<Range> chains(numberOfChains);
	Nucleotide_Base3Atoms nucleotides[numberOfNucleotides];
	
	ofstream seqFile(seqFileName);
	
	for(int i = 0; i < numberOfChains; i++){
		numberOfNucleotidesInCurrChain = inputPDB.get_n_residues_in_chain(i);
		inputPDB.select_chain_for_reading(i);
		for(int j = 0; j < numberOfNucleotidesInCurrChain; j++){	
			inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].C4, j, "C4'|C4*");					
			//cout << nucleotides[chains[i].start + j].C4.nuclName[2];
			seqFile << nucleotides[chains[i].start + j].C4.nuclName[2];
		}
		//cout << " ";
		seqFile << " ";
	}
	//cout << endl;
	seqFile << endl;
	
	seqFile.close();
	return 0;
}
