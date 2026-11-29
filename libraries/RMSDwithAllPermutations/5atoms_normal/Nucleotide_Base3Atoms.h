/*
 * Nucleotide_Base3Atoms.h
 *
 *  Created on: 2011-12-30,
 *   recoded to 96 edge-edge grids, abandoning class Nucleotide, moving everything here: 2016.01.24
 *
 *      Author: Michal Boniecki
*/

#include <string.h>
#include "Atom.h"

#define		DUMMY			-1
#define		ADENINE			0
#define     	CYTOSINE		1
#define		GUANINE			2
#define		URACIL			3

#define		N_BASETYPES		4 //this doesn't include DUMMY, it should be like this
#define		N_EDGETYPES		3 // W, S, H edges

#define		EDGE_INDEX_W		0
#define		EDGE_INDEX_S		1
#define		EDGE_INDEX_H		2

#define BIT_1 1
#define BIT_2 2
#define BIT_3 4
#define ALL_3_BITS 7

#ifndef _NUCLEOTIDE_BASE3ATOMS_
#define _NUCLEOTIDE_BASE3ATOMS_


char conv_baseType2baseName(int inp_baseType);
char conv_edgeType2edgeName(int inp_edgeType); // to implement

class Nucleotide_Base3Atoms { // changed //now independent

private:

	double mySqr(double x);
	void append_currPoint3DToFile(const char *filename, Point3D inpPoint); //for diagnostics, for testing
	void append_currPoint3DToFile(int that_baseType, Point3D inpPoint);    //for diagnostics, for testing
	double calc_WW_AberrancePenalty(double dist_C4_C4, double dist_N_N, double dist_B1_B1, double dist_B2_B2);
	int calc_edgeIndex(Point3D inpPoint); //this function gets Point3D (in LC of this !!! base, and returns by which edge this point is seen
public:
	int baseType; // A=0 C=1 G=2 U=3
//	Dye* attachedDye;

	int number;

	Atom C4, P, N, redNitrogen; //redNitrogen, what is it for?
	Atom B1, B2, middlePoint;

	Point3D localN, localN_old;
	Point3D localB1, localB2, localMiddlePoint;
	Point3D localB1_old, localB2_old;

	Nucleotide_Base3Atoms * myChain; //do we need this?
	Nucleotide_Base3Atoms *next, *prev;

	double angleCold, angleCnew, anglePold, anglePnew;
	double distanceCPold, distanceCPnew, distancePCold, distancePCnew;
	double distanceFromInitial_old, distanceFromInitial_new;
	//double torsCold, torsCnew, torsPold, torsPnew;
	Point3D w1old, w2old, w3old, w1_par_old, w2_par_old, w3_par_old;
	Point3D w1new, w2new, w3new, w1_par, w2_par, w3_par;
	Point3D v1old, v2old, v1new, v2new;
	Point3D phos1new, phos2new, phos3new;
	Point3D phos1old, phos2old, phos3old;

	int stiffnessFlag;
	double stiffnessValue;

	unsigned char seq3Nucls_index; //it stores information about sequence ( R or Y ) of three consecutive nuclotides: prev, this, next --- purine R is 0, pyrimidive Y is 1, just 3 bits


	void initialize(); //* checked
	char getVersionId();
	void reCalc(); //independent
	void calcVectors(); //new imported from Nucleotide (imported to cpp)
	void calcMiddlePoint(); //independent
	void calcPairingVectors(); //independent
	void calcPhosVectors(); //new
	void calcGlobalBaseFromLocal(); //missing part imported from Nucleotide
	void calcLocalBaseFromGlobal(); //missing part imported from Nucleotide
	void initBaseCoordsFromName(); //imported from Nucleotide
	void init_seq3Nucls_index(); //imported from Nucleotide
	int isBaseFixed(); //independent
	void confirm(); //missing part imported from Nucleotide
	void turnBack();  //missing part imported from Nucleotide
	void writeToTrajectory(FILE*); //missing part imported from Nucleotide
	void writeToPDB(FILE*); //missing part imported from Nucleotide
	void addConnectsToPDB(FILE*); //to change
	void stderrConnectsToPDB();
	void addBondsForProfl(FILE*, int);
	void saveCoordinates(); //missing part imported from Nucleotide
	Point3D transfPointToLocalUsingParVectors(Point3D inpPoint); //independent
	Point3D transfPointToLocalUsingParVectorsOld(Point3D inpPoint); //independent
	void transfPointToLocalUsingParVectors(Point3D* outPoint, Point3D* inpPoint); //independent
	void transfPointToLocalUsingParVectorsOld(Point3D* outPoint, Point3D* inpPoint); //independent
	Point3D transfPointToLocalUsingPhosVectors(Point3D inpPoint);  //new
	Point3D transfPointToLocalUsingPhosVectorsOld(Point3D inpPoint); //new
	Point3D transfPointToLocalUsingC4Vectors(Point3D inpPoint);  //new
	Point3D transfPointToLocalUsingC4VectorsOld(Point3D inpPoint);  //new

	double calcAngleEta();  //imported from Nucleotide
	double calcAngleTheta();//imported from Nucleotide
	double calc_BaseBaseEnergyBefore(Nucleotide_Base3Atoms *that_nucl); //modyfied --- no symmetryFlag any more
	double calc_BaseBaseEnergyAfter(Nucleotide_Base3Atoms *that_nucl); //modyfied --- no symmetryFlag any more
	double calc_BaseC4_BaseP_EnergyBefore(Nucleotide_Base3Atoms *that_nucl); //independent
	double calc_BaseC4_BaseP_EnergyAfter(Nucleotide_Base3Atoms *that_nucl); //independent
	double calc_WW_AberranceEnergyBefore(Nucleotide_Base3Atoms *that_nucl, int symmetryFlag); //independent
	double calc_WW_AberranceEnergyAfter(Nucleotide_Base3Atoms *that_nucl, int symmetryFlag); //independent
	int isInWWContact(Nucleotide_Base3Atoms *that_nucl, int symmetryFlag); //independent
	Atom* getAtomPtr(const char* atomName); //missing part imported from Nucleotide

	int isCanonicalPair(Nucleotide_Base3Atoms *that_nucl); //independent

	void set_stiffnessValue(double inp_stiffness);
	double get_stiffnessValue();
	int get_stiffnessFlag();

	Nucleotide_Base3Atoms();
	~Nucleotide_Base3Atoms();
};

#endif // _NUCLEOTIDE_BASE3ATOMS_
