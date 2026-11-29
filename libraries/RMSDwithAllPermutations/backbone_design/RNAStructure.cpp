

#include "RNAStructure.h"
#include "read_pdb.h"
#include <sstream>
#include <float.h>

#define __TEST__
//#define __PDB_TEST__	
#define LINE 1000

using namespace std;

//other functions
int factorial(int n){
	if (n > 1){
		return n * factorial(n - 1);
	}
	else{
		return 1;
	}
} 

void swap(int*a, int* b)
{
  int temp = *a;
  *a = *b;
  *b = temp;
}

void permute(int *inpArray, int n, int length, int *pRow, int **per){
		int i;	
		
		if( n == length){
			
			for(int j = 0; j < length; j++){
				//cout<<inpArray[j]<<" ";
				per[*pRow][j] = inpArray[j];
			}
			
			++(*pRow);
			//cout<<endl;
		}
		else{
			for(i = n; i < length; i++){
				swap(inpArray[n], inpArray[i]);
				permute(inpArray, n + 1, length, pRow, per);
				swap(inpArray + n, inpArray + i);
			}
		}
	//return per;
}

//constructor 
RNAStructure::RNAStructure(){
	backbone = NULL;
	atoms = NULL;
	chains = NULL;
	nucleotides = NULL;
	trajectoryFile = NULL;
	pdbAllInOne = NULL;
	pdbFile = NULL;
	RMSDsOutput = NULL;
	
}

RNAStructure::RNAStructure(const char* path, const char* outputPath, bool if_write = false){
	T_read_pdb inputPDB;
	Atom *tmpAtomPointer;
	int numberOfAtoms, numberOfNucleotidesInCurrentChain;
	int iCurrPosition = 0, iCounter = 0;
	int isReadP_ok, isReadC4_ok, isReadN_ok;
	char *currNameWithoutSpaces;
	
	int i, j, nErrors = 0;
	
	fprintf(stderr,"start reading PDB file %s...\n", path);
	
	inputPDB.read_file(path);
	numberOfChains = inputPDB.get_n_chains();
	numberOfNucleotides = inputPDB.get_n_residues();
	numberOfAtoms = inputPDB.get_n_atoms();
	
	fprintf(stderr, "Number of recognized chains: %d\n", numberOfChains);
	fprintf(stderr, "Number of read nucleotides: %d\n", numberOfNucleotides);
	fprintf(stderr, "Number of read atoms: %d\n", numberOfAtoms);
	
	//allocating memory for the range of each chain
	if((chains = new Range [numberOfChains]) == NULL){
		fprintf(stderr,"Error in allocating memory to chains\n");
		exit(EXIT_FAILURE);
	}
	
	// to check if there is any problem for reading the pdb file and allocating the range of each chain;
	fprintf(stderr, "\nchains:\n"); 
	for(i = 0; i < numberOfChains; i++){
		numberOfNucleotidesInCurrentChain = inputPDB.get_n_residues_in_chain(i);
		chains[i].start = iCurrPosition;
		chains[i].term = iCurrPosition + numberOfNucleotidesInCurrentChain - 1;
		
		//moving the cursor to the start point of the next chain
		iCurrPosition += numberOfNucleotidesInCurrentChain; //in this program we do not have the dummy atom so +1 is ommited;
		fprintf(stderr,"\tchain %c contain %d nucleotides\n",inputPDB.get_chain_id(i), numberOfNucleotidesInCurrentChain);
	}
	allocateMemory();
	
	for(i = 0; i < numberOfChains; i++){
		numberOfNucleotidesInCurrentChain = inputPDB.get_n_residues_in_chain(i);
		inputPDB.select_chain_for_reading(i);
		for(j = 0; j < numberOfNucleotidesInCurrentChain; j++){
			if(inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].P, j, "P")
			|| inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].P, j, "O5'")){
				isReadP_ok = 1;
			}
			isReadC4_ok = inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].C4, j, "C4'|C4*");
			if(!isReadP_ok or !isReadC4_ok){
				fprintf(stderr, "skipping initialzation of the current nucleotide due to error\n");
				nErrors++;
				isReadN_ok = 1;
				continue;
			}
			else{
				tmpAtomPointer = &nucleotides[chains[i].start + j].P;
				currNameWithoutSpaces = new char[strlen(tmpAtomPointer->nuclName)];
				del_spaces(currNameWithoutSpaces, tmpAtomPointer->nuclName);
				
				if(strcmp(currNameWithoutSpaces, "C") == 0 or strcmp(currNameWithoutSpaces, "rC") == 0){
					nucleotides[chains[i].start + j].baseType = CYTOSINE;
					isReadN_ok = inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].N, j, "N1");
				}
				
				else if(strcmp(currNameWithoutSpaces, "U") == 0 or strcmp(currNameWithoutSpaces, "rU") == 0){
					nucleotides[chains[i].start + j].baseType = URACIL;
					isReadN_ok = inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].N, j, "N1");
				}
				
				else if(strcmp(currNameWithoutSpaces, "A") == 0 or strcmp(currNameWithoutSpaces, "rA") == 0){
					nucleotides[chains[i].start + j].baseType = ADENINE;
					isReadN_ok = inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].N, j, "N9");
				}
				
				else if(strcmp(currNameWithoutSpaces, "G") == 0 or strcmp(currNameWithoutSpaces, "rG") == 0){
					nucleotides[chains[i].start + j].baseType = ADENINE;
					isReadN_ok = inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].N, j, "N9");
				}
				
				else{
					fprintf(stderr, "Unrecognized type of nucleotides; name: %s\n",currNameWithoutSpaces);
					fprintf(stderr,"Nucleotide is not initiated\n");
					isReadN_ok = 0;
				}
				
				isReadN_ok *= inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start+ j].B1, j, "C2");
				if(nucleotides[chains[i].start + j].baseType == CYTOSINE || nucleotides[chains[i].start + j].baseType == URACIL){
					isReadN_ok *= inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].B2, j, "C4");
				}
				else{
					isReadN_ok *= inputPDB.get_atom_from_selected_chain(&nucleotides[chains[i].start + j].B2, j, "C6");
				}
				
				sprintf(nucleotides[chains[i].start + j].middlePoint.atomName,"MB");
				nucleotides[chains[i].start + j].middlePoint.chainId = nucleotides[chains[i].start + j].C4.chainId;
				nucleotides[chains[i].start + j].middlePoint.atomNumber = nucleotides[chains[i].start + j].C4.nuclNumber;
				
				delete [] currNameWithoutSpaces;
				
				if(!isReadN_ok){
					nErrors++;
				}	
			}			
		}
	}
	
	//initiating next and prev for nucleotides
	for(i = 0; i < numberOfChains; i++){
		//initializing next and prev for the first nucleotide of each chain; 
		j = chains[i].start;
		nucleotides[j].prev = NULL;
		nucleotides[j].next = nucleotides + j + 1;
		for(j = chains[i].start + 1; j < chains[i].term; j++){
			nucleotides[j].prev = nucleotides + j - 1;
			nucleotides[j].next = nucleotides + j + 1;
		}
		//initializing  next and prev for the last nucleotide in each chain
		j = chains[i].term; //for this program there is no dummy atom;
		nucleotides[j].prev = nucleotides + j - 1;
		nucleotides[j].next = NULL;
	}
	
	//initializing atoms and backbone //I am not sure if I use them or not...
	for(i = 0; i < numberOfChains; i++){
		for(j = chains[i].start; j <= chains[i].term; j++){
			nucleotides[j].number = iCounter;
			nucleotides[j].myChain = nucleotides;
			
			//backbone
			backbone[2 * iCounter] = &nucleotides[j].P;
			backbone[2 * iCounter + 1] = &nucleotides[j].C4;
	
			//atoms
			atoms[5 * iCounter] = &nucleotides[j].P;
			atoms[5 * iCounter + 1] = &nucleotides[j].C4;
			atoms[5 * iCounter + 2] = &nucleotides[j].N;
			atoms[5 * iCounter + 3] = &nucleotides[j].B1;
			atoms[5 * iCounter + 4] = &nucleotides[j].B2;
			
			iCounter++;
		}
	}
	
	if(iCounter != numberOfNucleotides){
		fprintf(stderr, "Error in counting nucleotides file %s function: %s line %d\n",__FILE__, __FUNCTION__, __LINE__);
		exit(EXIT_FAILURE);
	}	
	
	//initializing each nucleotide (calculating vectors and etc)
	for(i = 0; i < numberOfChains; i++){
		for(j = chains[i].start; j <= chains[i].term; j++){
			nucleotides[j].initialize();
		}
	}
	if(if_write){
		initializeOutput(path, outputPath);
	}
}

//destructor
RNAStructure::~RNAStructure(){
	if(backbone != NULL){
		delete [] backbone;
	}
	
	if(atoms != NULL){
		delete [] atoms;
	}
	
	if(chains != NULL){
		delete [] chains;
	}
	
	if(nucleotides != NULL){
		delete [] nucleotides;
	}
	
	if(outputPDB != NULL){
		delete [] outputPDB;
	}
	
	if(pdbAllInOne != NULL){
		fclose(pdbAllInOne);
	}
	
	if(trajectoryFile != NULL){
		fclose(trajectoryFile);
	}
	
	if(pdbFile != NULL){
		fclose(pdbFile);
	}
	
	if(RMSDsOutput != NULL)
	{
		fclose(RMSDsOutput);
	}
	
}

// allocateMemory
void RNAStructure::allocateMemory(){
	if(numberOfNucleotides <= 0){
		fprintf(stderr, "Error in file: %s function: %s line: %d\nNumber of nucleotide should be initialized before using this function\n", __FILE__, __FUNCTION__, __LINE__);
		exit(EXIT_FAILURE);
	}
	
	//allocating memory to the defined pointers
	//it is always useful to check the memory allocation 
	
	if((nucleotides = new Nucleotide_Base3Atoms [numberOfNucleotides]) == NULL){
		fprintf(stderr, "Error in allocating memory to nucleotides\n");
		exit(EXIT_FAILURE);
	}
	
	if((backbone = new Atom*[numberOfNucleotides * 2]) == NULL){
		fprintf(stderr, "Error in allocating memory to backbone\n");
		exit(EXIT_FAILURE);
	}
	
	if((atoms = new Atom*[numberOfNucleotides * 5]) == NULL){
		fprintf(stderr, "Error in allocatng memory to atoms\n");
		exit(EXIT_FAILURE);
	}
	
}



//calculateEtaThetaMap
void RNAStructure::calculateEtaThetaMap(){
	FILE *mapOutput;
	int i, j;
	
	if((mapOutput = fopen("etaThetaMap.txt", "a")) == NULL){
		fprintf(stderr, "Error in opening etaThetaMap.txt file\n");
		exit(EXIT_FAILURE);
	}
	
	for(i = 0; i < numberOfChains; i++){
		for(j = chains[i].start; j < chains[i].term; j++){
			fprintf(stderr,"%lf %lf\n", nucleotides[j].calcAngleEta(), nucleotides[j].calcAngleTheta());
			fprintf(mapOutput,"%lf %lf\n",nucleotides[j].calcAngleEta(), nucleotides[j].calcAngleTheta());
		}
	}
}

//initializeOutput
void RNAStructure::initializeOutput(const char *input, const char* outputPath){
	char* outputName = new char [LINE];
	char* tmpString = new char [LINE];
	char* outputPDBAllInOne = new char [LINE];
	char* outputRMSD = new char [LINE];
	char* outputBonds = new char [LINE];
	//char* traflOutputName = new char [LINE]; 
	
	
	
	int i = strlen(input), j = 0;
	
	for( ; ; ){
		if( (i == 0) || (input[i - 1] == '/') ){ //reach the first character of the output or reach the director separator
			break;
		}
		--i;
	}
	
	for( ; ; ){
		if(input[i] == '\0'){
			break;
		}
		
		tmpString[j] = input[i];
		i++;
		j++;
	}
	
	tmpString[j] = '\0';
	i = strlen(tmpString);
	
	//cutting the extention
	for(j = i; j >= 0; j--){
		if(tmpString[j] == '.'){
			tmpString[j] = '\0';
			break;
		}
	}
	
	strcpy(outputName, outputPath);
	strcpy(outputPDBAllInOne, outputPath);
	strcpy(outputRMSD, outputPath);
	strcpy(outputBonds, outputPath);
	
	strcat(outputName, tmpString);
	strcat(outputPDBAllInOne, tmpString);
	strcat(outputRMSD, tmpString);
	strcat(outputBonds, tmpString);
	
	// make NMR-like pdb file
	strcat(outputPDBAllInOne, "_ALL_MODEL.pdb");
	pdbAllInOne = fopen(outputPDBAllInOne, "w");
	if( pdbAllInOne == NULL ){
		fprintf(stderr, "Error in opening %s\n", outputPDBAllInOne);
		exit(EXIT_FAILURE);
	}
	//else{
		//fprintf(stderr, "%s is opened\n", outputPDBAllInOne);
		//getchar();
	//}
	
	
	// make a trafl file
	strcat(outputName, ".trafl");
	trajectoryFile = fopen(outputName, "w");
	if(trajectoryFile == NULL){
		fprintf(stderr, "Error in opening %s", outputName);
		exit(EXIT_FAILURE);
	}
	
	//make a RMSD file 
	strcat(outputRMSD, ".rmsd");
	RMSDsOutput = fopen(outputRMSD, "w");
	if(RMSDsOutput == NULL)
	{
		fprintf(stderr, "Error in opening %s", outputRMSD);
		exit(EXIT_FAILURE);
	}
	
	
	//make name for bonds
	strcat(outputBonds, ".bonds");
	
	this-> createBondsFile(outputBonds);
	
	
	delete tmpString;
	tmpString = nullptr;
	
	delete outputName;
	outputName = nullptr;
	
	delete outputPDBAllInOne;
	outputPDBAllInOne = nullptr;
	
	delete outputRMSD;
	outputRMSD = nullptr;
	
	delete outputBonds;
	outputBonds = nullptr;
}

void RNAStructure::initializeOutput(const char* input, const char* outputPath, int currPermutationIndex){
	char* tempString = new char[LINE];
	char* tempOutputPath = new char [LINE];
	char* tempOutputPDB = new char [LINE];

	strcpy(tempOutputPath, outputPath);
	
	if((outputPDB = new char [LINE]) == NULL){
		fprintf(stderr, "Error in allocating memory to outputPDB\n");
		exit(EXIT_FAILURE);
	}
	
	int j = 0, i = strlen(input);
	
	//check if the lenght of the basename 
	if(i == 0){
		fprintf(stderr, " In file: %s, function: %s, line: %d -- output basename has length zero\n", __FILE__, __FUNCTION__, __LINE__);
		fprintf(stderr, " it means, the basename is an empty string");
		exit(EXIT_FAILURE);
	}
	
	for( ; ; ){
		if(( i == 0 ) || (input[i-1] == '/')){
			break;
		}
		--i;
	}
	
	// now we have the exact basename including sofix.
	for( ; ; ){
		if( (input[i] == '\0') || ( input[i] == '.') ){
			break;
		}
		
		tempString[j] = input[i];
		++i;
		++j;
	}
	
	tempString[j] = '\0';
	
	// check the length of the tempString
	i = strlen(tempString);
	if(i ==	0){
		fprintf(stderr, "the basename after processing in file: %s, function: %s, and line: %d\n", __FILE__, __FUNCTION__, __LINE__);
		exit(EXIT_FAILURE);
	}
	sprintf(tempOutputPDB, "%s_%02d.pdb", tempString, currPermutationIndex + 1);
	strcat(tempOutputPath, tempOutputPDB);
	strcpy(outputPDB, tempOutputPath);
	
	delete tempString;
	tempString = nullptr;
	
	delete tempOutputPath;
	tempOutputPath = nullptr;
	
	delete tempOutputPDB;
	tempOutputPDB = nullptr;
}

void RNAStructure::createBondsFile(char* name){
	FILE *bondsFile;
	
	bondsFile = fopen(name, "w");
	if(bondsFile == NULL){
		fprintf(stderr, "Error in opening file %s\n", name);
		exit(EXIT_FAILURE);
	}
	for(int i = 0; i <  numberOfChains; i++){
		for(int j = chains[i].start; j < chains[j].term; j++){
			nucleotides[j].addBondsForProfl(bondsFile, nucleotides[chains[i].term].number);
		}
	}
}
			

//calcRMSD
double RNAStructure::calcRMSD(RNAStructure *rnaStructure, const char *referencePath, const char *targetPath, const char* outputPath){
	T_read_pdb referencePDB, targetPDB;
	double rmsd=0;
	float **coord1, **coord2, *mc1, *mc2;
	float **v2rot;
	int i, j, k , l;
	int numberOfAtoms;
	//int numberOfNucleotidesInChains;
	
	// check if the number of the chains are equal;
	if(numberOfChains != rnaStructure->numberOfChains){
		fprintf(stderr, "the number of chains in %s and %s are different\n",referencePath, targetPath);
		fprintf(stderr, "comparision is not possible.\n");
		fprintf(stderr, "number of chains in %s is %d and in %s is %d\n", referencePath, numberOfChains, targetPath, rnaStructure->numberOfChains);
		exit(EXIT_FAILURE);
	}
	//if number of chains are equal, check wheter the number of nucleotides are equal;
	if(numberOfNucleotides != rnaStructure->numberOfNucleotides){
		fprintf(stderr, "the number of nucleotides in %s and %s are different\n",referencePath, targetPath);
		fprintf(stderr, "comparision is not possible.\n");
		fprintf(stderr, "number of nucleotides in %s is %d and in %s is %d\n", referencePath, numberOfNucleotides, targetPath, rnaStructure->numberOfNucleotides);
		exit(EXIT_FAILURE);
	}
	//if the number of chains  and nucleotides are equal, check whether the sequence in each chain are same;
	// for(i = 0; i < numberOfChains; i++){
	// 	for(j = chains[i].start; j <= chains[i].term; j++){
	// 		if(nucleotides[j].baseType != rnaStructure->nucleotides[j].baseType){
	// 			fprintf(stderr,"types of the nucleotide %d in chain %d in %s and %s are not the same\n",j+1, i+1, referencePath, targetPath);
	// 			exit(EXIT_FAILURE);
	// 		}
	// 	}
	// }
	
	referencePDB.read_file(referencePath);
	//numberOfNucleotidesInChains = referencePDB.get_n_residues_in_chain(0); //everything should be the same so it does not matter which chain is taken;
		
	//numberOfAtomsInChains = numberOfNucleotidesInChains * 5;  //in simRNA number of atoms is equal to 5 times number of nucleotides;
	numberOfAtoms = numberOfNucleotides * 2;
	
	
	//allocate memory
	coord1 = new float *[numberOfAtoms]; //coord1 and coord2 are numberOfAtomsX3 matrices;
	coord2 = new float *[numberOfAtoms];
	v2rot = new float *[3]; //the rotation matrix is 3X3 matrix;
	mc1 = new float [numberOfAtoms]; //center of mass;
	mc2 = new float [numberOfAtoms];
	
	for(i = 0; i < numberOfAtoms; i++){
		coord1[i] = new float [3]; 
		coord2[i] = new float [3];
	}
	
	for(i = 0;  i < 3; i++){
		v2rot[i] = new float [3];
	}
	
	if(coord1 == NULL){
		fprintf(stderr,"ERROR in allocation memorty to vriable coord1 in function %s and line %d\n",__FUNCTION__,__LINE__);
		exit(EXIT_FAILURE);
	}
	
	if(coord2 == NULL){
		fprintf(stderr,"ERROR in allocation memorty to vriable coord2 in function %s and line %d\n",__FUNCTION__,__LINE__);
		exit(EXIT_FAILURE);
	}
	
	if(v2rot == NULL){
		fprintf(stderr,"ERROR in allocation memory to variable coord2  in function %s and line %d",__FUNCTION__,__LINE__);
		exit(EXIT_FAILURE);
	}
	//set coord1 and coord2 relating to the reference and target structure, respectively;
	//coord1;
	for(i = 0; i < numberOfChains; i++){
		for(j = chains[i].start; j <= chains[i].term ; j++){
			//x 
			coord1[2 * j    ][0] = nucleotides[j].P.coord.x;
			coord1[2 * j + 1][0] = nucleotides[j].C4.coord.x;
			// coord1[5 * j + 2][0] = nucleotides[j].N.coord.x;
			// coord1[5 * j + 3][0] = nucleotides[j].B1.coord.x;
			// coord1[5 * j + 4][0] = nucleotides[j].B2.coord.x;
			
			//coord2[5 * j][0] = rnaStructure->nucleotides[j].P.coord.x;
			//coord2[5 * j + 1][0] = rnaStructure-> nucleotides[j].C4.coord.x;
			//coord2[5 * j + 2][0] = rnaStructure-> nucleotides[j].N.coord.x;
			//coord2[5 * j + 3][0] = rnaStructure-> nucleotides[j].B1.coord.x;
			//coord2[5 * j + 4][0] = rnaStructure-> nucleotides[j].B2.coord.x;
			
			//y
			coord1[2 * j][1] = nucleotides[j].P.coord.y;
			coord1[2 * j + 1][1] = nucleotides[j].C4.coord.y;
			// coord1[5 * j + 2][1] = nucleotides[j].N.coord.y;
			// coord1[5 * j + 3][1] = nucleotides[j].B1.coord.y;
			// coord1[5 * j + 4][1] = nucleotides[j].B2.coord.y;
			
			//coord2[5 * j][1] = rnaStructure->nucleotides[j].P.coord.y;
			//coord2[5 * j + 1][1] = rnaStructure->nucleotides[j].C4.coord.y;
			//coord2[5 * j + 2][1] = rnaStructure->nucleotides[j].N.coord.y;
			//coord2[5 * j + 3][1] = rnaStructure->nucleotides[j].B1.coord.y;
			//coord2[5 * j + 4][1] = rnaStructure->nucleotides[j].B2.coord.y;
			
			//z
			coord1[2 * j][2] = nucleotides[j].P.coord.z;
			coord1[2 * j + 1][2] = nucleotides[j].C4.coord.z;
			// coord1[5 * j + 2][2] = nucleotides[j].N.coord.z;
			// coord1[5 * j + 3][2] = nucleotides[j].B1.coord.z;
			// coord1[5 * j + 4][2] = nucleotides[j].B2.coord.z;
			
		}
	}
	std::cout << "coords has been initilalized -- line:" << __LINE__ << '\n';
	//coord2
	int n;
	int numberOfPossiblePermutations = factorial(numberOfChains);
	int **permutationsList = new int * [numberOfPossiblePermutations];
	int chainsArray[numberOfChains];
	int row = 0;
	RNAStructure *tempRNAStructure;
	//RNAStructure* tempRNAStructure2;
	//FILE *pdbOutput;
	//FILE* RMSDsOutput;
	
	//if((RMSDsOutput = fopen("RMSDs.txt", "w")) == NULL)
	//{
		//cout << "Error in opening RMSDs file\n";
		//exit(EXIT_FAILURE);
	//}
	
	
	tempRNAStructure = new RNAStructure(targetPath,outputPath, true);
	//tempRNAStructure2 = new RNAStructure(targetPath, false);
	
	//writing first frame to the trajectory file
	fprintf(tempRNAStructure->trajectoryFile, "%d %d %lf %lf %lf\n", 1, 1, 100.00, 100.00, 1.00);
	for(int i = 0; i < numberOfChains; i++){
		for(int j = chains[i].start; j <= chains[i].term; j++){
			nucleotides[j].writeToTrajectory(tempRNAStructure-> trajectoryFile);
		}
	}
	fprintf(tempRNAStructure-> trajectoryFile, "\n");
	
	//if((pdbOutput = fopen("All_in_one.pdb", "a")) == NULL){
		//fprintf(stderr, "Error in opening testing.pdb file\n");
		//exit(EXIT_FAILURE);
	//}
	for(i = 0; i < numberOfChains; i++){
		chainsArray[i] = i;
	}
	
	for(i = 0; i < numberOfPossiblePermutations; i++){
		permutationsList[i] = new int [numberOfChains];
	} 
	
	cout<<endl;
	
	
	int currentChain;
	permute(chainsArray, 0, numberOfChains, &row, permutationsList);
	double currRMSD;
	double minRMSD = DBL_MAX;
	
	
	for(k = 0; k < numberOfPossiblePermutations; k++){
		fprintf(tempRNAStructure->trajectoryFile, "%d %d %lf %lf %lf\n", k + 2, k + 2, 100.00, 100.00, 1.00);
		l = 0;
		for(i = 0; i < numberOfChains; i++){
			currentChain = permutationsList[k][i];
			for(j = chains[currentChain].start; j <= chains[currentChain].term; j++){
				//x
				coord2[2 * l][0] = rnaStructure->nucleotides[j].P.coord.x;
				coord2[2 * l + 1][0] = rnaStructure-> nucleotides[j].C4.coord.x;
				// coord2[5 * l + 2][0] = rnaStructure-> nucleotides[j].N.coord.x;
				// coord2[5 * l + 3][0] = rnaStructure-> nucleotides[j].B1.coord.x;
				// coord2[5 * l + 4][0] = rnaStructure-> nucleotides[j].B2.coord.x;
				
				//y
				coord2[2 * l][1] = rnaStructure->nucleotides[j].P.coord.y;
				coord2[2 * l + 1][1] = rnaStructure->nucleotides[j].C4.coord.y;
				// coord2[5 * l + 2][1] = rnaStructure->nucleotides[j].N.coord.y;
				// coord2[5 * l + 3][1] = rnaStructure->nucleotides[j].B1.coord.y;
				// coord2[5 * l + 4][1] = rnaStructure->nucleotides[j].B2.coord.y;
				
				//z
				coord2[2 * l][2] = rnaStructure-> nucleotides[j].P.coord.z;
				coord2[2 * l + 1][2] = rnaStructure-> nucleotides[j].C4.coord.z;
				// coord2[5 * l + 2][2] = rnaStructure-> nucleotides[j].N.coord.z;
				// coord2[5 * l + 3][2] = rnaStructure-> nucleotides[j].B1.coord.z;
				// coord2[5 * l + 4][2] = rnaStructure-> nucleotides[j].B2.coord.z;	
				l++;
			}		
		}
		currRMSD = superimpose(coord1, coord2, numberOfAtoms, v2rot, mc1, mc2);
		if(currRMSD < minRMSD){
			minRMSD = currRMSD;
			n = k;
		}
		fprintf(stderr,"\tcurrent RMSD: %7.4lf  with: ",currRMSD);
		fprintf(tempRNAStructure->RMSDsOutput, "%8.4lf  ", currRMSD);
		for( i = 0; i < numberOfChains; i++ ){
			cout<<permutationsList[k][i]<<" ";
			fprintf(tempRNAStructure->RMSDsOutput, "%d ", permutationsList[k][i]);
		}
		cout<<endl;	
		fprintf(tempRNAStructure->RMSDsOutput, "\n");
		l = 0;
		for(i = 0; i < numberOfChains; i++){
			currentChain = permutationsList[k][i];
			for(j = chains[currentChain].start; j <= chains[currentChain].term; j++){
				//chainID
				tempRNAStructure->nucleotides[j].P.chainId = 'A' + i;
				tempRNAStructure-> nucleotides[j].C4.chainId = 'A' +  i;
				// tempRNAStructure-> nucleotides[j].N.chainId = 'A' +  i;
				// tempRNAStructure-> nucleotides[j].B1.chainId = 'A' +  i;
				// tempRNAStructure-> nucleotides[j].B2.chainId = 'A' +  i;
				
				//x
				tempRNAStructure->nucleotides[j].P.coord.x = coord2[2 * l][0];
				tempRNAStructure-> nucleotides[j].C4.coord.x = coord2[2 * l + 1][0];
				// tempRNAStructure-> nucleotides[j].N.coord.x = coord2[5 * l + 2][0];
				// tempRNAStructure-> nucleotides[j].B1.coord.x = coord2[5 * l + 3][0];
				// tempRNAStructure-> nucleotides[j].B2.coord.x = coord2[5 * l + 4][0];
				
				//y
				tempRNAStructure->nucleotides[j].P.coord.y = coord2[2 * l][1];
				tempRNAStructure-> nucleotides[j].C4.coord.y = coord2[2 * l + 1][1];
				// tempRNAStructure-> nucleotides[j].N.coord.y = coord2[5 * l + 2][1];
				// tempRNAStructure-> nucleotides[j].B1.coord.y = coord2[5 * l + 3][1];
				// tempRNAStructure-> nucleotides[j].B2.coord.y = coord2[5 * l + 4][1];
				
				//z
				tempRNAStructure->nucleotides[j].P.coord.z = coord2[2 * l][2];
				tempRNAStructure-> nucleotides[j].C4.coord.z = coord2[2 * l + 1][2];
				// tempRNAStructure-> nucleotides[j].N.coord.z = coord2[5 * l + 2][2];
				// tempRNAStructure-> nucleotides[j].B1.coord.z = coord2[5 * l + 3][2];
				// tempRNAStructure-> nucleotides[j].B2.coord.z = coord2[5 * l + 4][2];	
				
				//tempRNAStructure2
				//chainID
				//tempRNAStructure2->nucleotides[j].P.chainId = 'A' + i;
				//tempRNAStructure2-> nucleotides[j].C4.chainId = 'A' +  i;
				//tempRNAStructure2-> nucleotides[j].N.chainId = 'A' +  i;
				//tempRNAStructure2-> nucleotides[j].B1.chainId = 'A' +  i;
				//tempRNAStructure2-> nucleotides[j].B2.chainId = 'A' +  i;
				
				////x
				//tempRNAStructure2->nucleotides[j].P.coord.x = coord2[5 * l][0];
				//tempRNAStructure2-> nucleotides[j].C4.coord.x = coord2[5 * l + 1][0];
				//tempRNAStructure2-> nucleotides[j].N.coord.x = coord2[5 * l + 2][0];
				//tempRNAStructure2-> nucleotides[j].B1.coord.x = coord2[5 * l + 3][0];
				//tempRNAStructure2-> nucleotides[j].B2.coord.x = coord2[5 * l + 4][0];
				
				////y
				//tempRNAStructure2->nucleotides[j].P.coord.y = coord2[5 * l][1];
				//tempRNAStructure2-> nucleotides[j].C4.coord.y = coord2[5 * l + 1][1];
				//tempRNAStructure2-> nucleotides[j].N.coord.y = coord2[5 * l + 2][1];
				//tempRNAStructure2-> nucleotides[j].B1.coord.y = coord2[5 * l + 3][1];
				//tempRNAStructure2-> nucleotides[j].B2.coord.y = coord2[5 * l + 4][1];
				
				////z
				//tempRNAStructure2->nucleotides[j].P.coord.z = coord2[5 * l][2];
				//tempRNAStructure2-> nucleotides[j].C4.coord.z = coord2[5 * l + 1][2];
				//tempRNAStructure2-> nucleotides[j].N.coord.z = coord2[5 * l + 2][2];
				//tempRNAStructure2-> nucleotides[j].B1.coord.z = coord2[5 * l + 3][2];
				//tempRNAStructure2-> nucleotides[j].B2.coord.z = coord2[5 * l + 4][2];			
				
				l++;
			}		
		}
		
		tempRNAStructure-> initializeOutput(targetPath, outputPath, k);
		tempRNAStructure-> pdbFile = fopen(tempRNAStructure->outputPDB, "w");
		if(tempRNAStructure->pdbFile == NULL){
			fprintf(stderr, "Error in opening file %s\n", tempRNAStructure->outputPDB);
			exit(EXIT_FAILURE);
		}
		
		//wrinting as pdb file
		for(i = 0; i < numberOfChains; i++){
			currentChain = permutationsList[k][i];
			for(j = chains[currentChain].start; j <= chains[currentChain].term; j++){
				//tempRNAStructure-> nucleotides[j].writeToPDB(pdbOutput);
				tempRNAStructure-> nucleotides[j].writeToPDB(tempRNAStructure-> pdbAllInOne);
				tempRNAStructure-> nucleotides[j].writeToPDB(tempRNAStructure-> pdbFile);
				tempRNAStructure-> nucleotides[j].writeToTrajectory(tempRNAStructure-> trajectoryFile);
			}
			//fprintf(pdbOutput,"TER   \n");
			fprintf(tempRNAStructure-> pdbAllInOne,"TER   \n");
			fprintf(tempRNAStructure-> pdbFile, "TER   \n");
		}
		fprintf(tempRNAStructure->trajectoryFile,"\n");
		for(i = 0; i < numberOfChains; i++){
			for(j = chains[i].start; j <= chains[i].term; j++){
				//tempRNAStructure-> nucleotides[j].addConnectsToPDB(pdbOutput);
				tempRNAStructure-> nucleotides[j].addConnectsToPDB(tempRNAStructure-> pdbAllInOne);
				tempRNAStructure-> nucleotides[j].addConnectsToPDB(tempRNAStructure-> pdbFile);
			}
		}
		//fprintf(pdbOutput, "ENDMDL\n");
		fprintf(tempRNAStructure-> pdbAllInOne, "ENDMDL\n");
		fprintf(tempRNAStructure-> pdbFile, "END   \n");
		fclose(tempRNAStructure->pdbFile);
		//getchar();
	}
	//fprintf(pdbOutput, "END   \n");
	fprintf(tempRNAStructure->pdbAllInOne, "END   \n");
	
	fprintf(stderr,"\nmin RMSD: %8.4lf  with: ",minRMSD);
	fprintf(tempRNAStructure->RMSDsOutput, "\n minRMSD: %lf with: ", minRMSD);
	
	for(k = 0; k < numberOfPossiblePermutations; k++){	
		if(k == n){
			for( i = 0; i < numberOfChains; i++ ){
				cout<<permutationsList[k][i]<<" ";
				fprintf(tempRNAStructure->RMSDsOutput, "%d", permutationsList[k][i]);
			}
			cout<< "in: " << n + 1 << endl;
		}
	}
	
	fprintf(tempRNAStructure->RMSDsOutput, " in %02d", n + 1);
	
	//fclose(pdbOutput);
	//fclose(RMSDsOutput);
	
#ifdef __PDB_TEST__	
	//it is time to check the results visually;
	//translate the second pdb file to its own center of mass coordinates
	
	
	double currentPX, currentC4X, currentNX, currentB1X, currentB2X;
	double currentPY, currentC4Y, currentNY, currentB1Y, currentB2Y;
	double currentPZ, currentC4Z, currentNZ, currentB1Z, currentB2Z;
	
	
	for(k = 0; k < numberOfPossiblePermutations; k++){
		for(i = 0; i < numberOfChains; i++){
			currentChain = permutationsList[k][i];
			for(j = chains[currentChain].start; j <= chains[currentChain].term; j++){
				//x
				rnaStructure->nucleotides[j].P.coord.x += mc2[0];
				rnaStructure-> nucleotides[j].C4.coord.x += mc2[0];
				rnaStructure-> nucleotides[j].N.coord.x += mc2[0];
				rnaStructure-> nucleotides[j].B1.coord.x += mc2[0];
				rnaStructure-> nucleotides[j].B2.coord.x += mc2[0];
				
				//y
				rnaStructure->nucleotides[j].P.coord.y += mc2[1];
				rnaStructure->nucleotides[j].C4.coord.y += mc2[1];
				rnaStructure->nucleotides[j].N.coord.y += mc2[1];
				rnaStructure->nucleotides[j].B1.coord.y += mc2[1];
				rnaStructure->nucleotides[j].B2.coord.y += mc2[1];
				
				//z
				rnaStructure-> nucleotides[j].P.coord.z += mc2[2];
				rnaStructure-> nucleotides[j].C4.coord.z += mc2[2];
				rnaStructure-> nucleotides[j].N.coord.z += mc2[2];
				rnaStructure-> nucleotides[j].B1.coord.z += mc2[2];
				rnaStructure-> nucleotides[j].B2.coord.z += mc2[2];		
			}		
		}			
		//rotate it around its own center of mass
		/*
		 * 			 v2rot
		 * |x'|   |00 01 02||x|
		 * |y'| = |10 11 12||y|
		 * |z'|	  |20 21 22||z|
		 */
		for(i = 0; i < numberOfChains; i++){
			currentChain = permutationsList[k][i];
			for(j = chains[currentChain].start; j <= chains[currentChain].term; j++){
				//saving the currnt coordinates
				currentPX = rnaStructure->nucleotides[j].P.coord.x;
				currentC4X = rnaStructure->nucleotides[j].C4.coord.x;
				currentNX = rnaStructure->nucleotides[j].N.coord.x;
				currentB1X = rnaStructure->nucleotides[j].B1.coord.x;
				currentB2X = rnaStructure->nucleotides[j].B2.coord.x;
				currentPY = rnaStructure->nucleotides[j].P.coord.y;
				currentC4Y = rnaStructure->nucleotides[j].C4.coord.y;
				currentNY = rnaStructure->nucleotides[j].N.coord.y;
				currentB1Y = rnaStructure->nucleotides[j].B1.coord.y;
				currentB2Y = rnaStructure->nucleotides[j].B2.coord.y;
				currentPZ = rnaStructure->nucleotides[j].P.coord.z;
				currentC4Z = rnaStructure->nucleotides[j].C4.coord.z;
				currentNZ = rnaStructure->nucleotides[j].N.coord.z;
				currentB1Z = rnaStructure->nucleotides[j].B1.coord.z;
				currentB2Z = rnaStructure->nucleotides[j].B2.coord.z;
				
				//x
				rnaStructure->nucleotides[j].P.coord.x = v2rot[0][0] * currentPX + v2rot[0][1] * currentPY + v2rot[0][2] * currentPZ;
				rnaStructure-> nucleotides[j].C4.coord.x = v2rot[0][0] * currentC4X + v2rot[0][1] * currentC4Y + v2rot[0][2] * currentC4Z;
				rnaStructure-> nucleotides[j].N.coord.x = v2rot[0][0] * currentNX + v2rot[0][1] * currentNY + v2rot[0][2] * currentNZ;
				rnaStructure-> nucleotides[j].B1.coord.x = v2rot[0][0] * currentB1X + v2rot[0][1] * currentB1Y + v2rot[0][2] * currentB1Z;
				rnaStructure-> nucleotides[j].B2.coord.x = v2rot[0][0] * currentB2X + v2rot[0][1] * currentB2Y + v2rot[0][2] * currentB2Z;
				//y
				rnaStructure->nucleotides[j].P.coord.y = v2rot[1][0] * currentPX + v2rot[1][1] * currentPY + v2rot[1][2] * currentPZ; 
				rnaStructure-> nucleotides[j].C4.coord.y = v2rot[1][0] * currentC4X + v2rot[1][1] * currentC4Y + v2rot[1][2] * currentC4Z;
				rnaStructure-> nucleotides[j].N.coord.y = v2rot[1][0] * currentNX + v2rot[1][1] * currentNY + v2rot[1][2] * currentNZ;
				rnaStructure-> nucleotides[j].B1.coord.y = v2rot[1][0] * currentB1X + v2rot[1][1] * currentB1Y + v2rot[1][2] * currentB1Z;
				rnaStructure-> nucleotides[j].B2.coord.y = v2rot[1][0] * currentB2X + v2rot[1][1] * currentB2Y + v2rot[1][2] * currentB2Z;
				//z
				rnaStructure->nucleotides[j].P.coord.z = v2rot[2][0] * currentPX + v2rot[2][1] * currentPY + v2rot[2][2] * currentPZ;
				rnaStructure-> nucleotides[j].C4.coord.z = v2rot[2][0] * currentC4X + v2rot[2][1] * currentC4Y + v2rot[2][2] * currentC4Z;
				rnaStructure-> nucleotides[j].N.coord.z = v2rot[2][0] * currentNX + v2rot[2][1] * currentNY + v2rot[2][2] * currentNZ;
				rnaStructure-> nucleotides[j].B1.coord.z = v2rot[2][0] * currentB1X + v2rot[2][1] * currentB1Y + v2rot[2][2] * currentB1Z;
				rnaStructure-> nucleotides[j].B2.coord.z = v2rot[2][0] * currentB2X + v2rot[2][1] * currentB2Y + v2rot[2][2] * currentB2Z;
			}
		}
		
		//translate its coordinates to the reference's center of mass;
		for(i = 0; i < numberOfChains; i++){
			currentChain = permutationsList[k][i];
			for(j = chains[currentChain].start; j <= chains[currentChain].term; j++){
				//x
				rnaStructure->nucleotides[j].P.coord.x += mc1[0];
				rnaStructure-> nucleotides[j].C4.coord.x += mc1[0];
				rnaStructure-> nucleotides[j].N.coord.x += mc1[0];
				rnaStructure-> nucleotides[j].B1.coord.x += mc1[0];
				rnaStructure-> nucleotides[j].B2.coord.x += mc1[0];
				
				//y
				rnaStructure->nucleotides[j].P.coord.y += mc1[1];
				rnaStructure->nucleotides[j].C4.coord.y += mc1[1];
				rnaStructure->nucleotides[j].N.coord.y += mc1[1];
				rnaStructure->nucleotides[j].B1.coord.y += mc1[1];
				rnaStructure->nucleotides[j].B2.coord.y += mc1[1];
				
				//z
				rnaStructure-> nucleotides[j].P.coord.z += mc1[2];
				rnaStructure-> nucleotides[j].C4.coord.z += mc1[2];
				rnaStructure-> nucleotides[j].N.coord.z += mc1[2];
				rnaStructure-> nucleotides[j].B1.coord.z += mc1[2];
				rnaStructure-> nucleotides[j].B2.coord.z += mc1[2];	
			}
		}
		//wrinting as pdb file
		for(i = 0; i < numberOfChains; i++){
			currentChain = permutationsList[k][i];
			for(j = chains[currentChain].start; j <= chains[currentChain].term; j++){
				//rnaStructure-> nucleotides[j].writeToPDB(pdbOutput);
			}
			//fprintf(pdbOutput,"TER   \n");
		}
		for(i = 0; i < numberOfChains; i++){
			for(j = chains[i].start; j <= chains[i].term; j++){
				//rnaStructure-> nucleotides[j].addConnectsToPDB(pdbOutput);	
			}
		}
		fprintf(pdbOutput, "ENDMDL\n");	
	}
	fprintf(pdbOutput, "END   \n");	
#endif //__PDB_TEST__
	//fclose(pdbOutput);
	
	delete [] mc1;
	delete [] mc2;
	
	for(i = 0; i < numberOfAtoms; i++){
		delete [] coord1[i];
	}
	delete [] coord1;
	
	for(i = 0; i < numberOfAtoms; i++){
		delete [] coord2[i];
	}
	delete [] coord2;
	
	
	for(i = 0; i < 3; i++){
		delete [] v2rot[i];
	}
	delete [] v2rot;
		
	return rmsd;
}

#ifdef __TEST__

int main(int argc, char* argv[]){
	RNAStructure *rnaStructure1, *rnaStructure2;
	const char *fileName1, *fileName2, *outputPath;
	
	if(argc < 2 or argc > 4){
		fprintf(stderr,"Please enter the file's name\n");
		fprintf(stderr, "Usage for eta map: ./test file1.pdb\n");
		fprintf(stderr, "Usage comparing two pdbs: ./test file1.pdb file2.pdb\n");
		exit(EXIT_FAILURE);
	}
		
	fileName1 = argv[1];
	outputPath = argv[3];
	rnaStructure1 = new RNAStructure(fileName1, outputPath);
	//rnaStructure1->initializeOutput(fileName1);
	cout<<endl<<endl;
	
	if(argc == 3 ){			
		rnaStructure1->calculateEtaThetaMap();
	}
	
	
	if(argc == 4){
		fileName2 = argv[2];
		rnaStructure2 = new RNAStructure(fileName2, outputPath);
		//for(int i = 0; i < 5 ; i++){
			//rnaStructure2-> initializeOutput(fileName2, i);
		//}
		cout<<endl<<endl;
		rnaStructure1->calcRMSD(rnaStructure2, fileName1, fileName2, outputPath);
	}
	
	
	return 0;
}

#endif
