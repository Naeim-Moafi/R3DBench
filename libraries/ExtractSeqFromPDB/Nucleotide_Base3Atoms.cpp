/*
 * Nucleotide_Base3Atoms.cpp
 *
 *  Created on: 2011-12-30
 *      Author: Michal Boniecki
*/

#include "Nucleotide_Base3Atoms.h"

//#define		BASE_BASE_SHORT_REDUCTION 1.00
#define		Y_AXIS_LIMIT 6.0
#define		WW_CLASSIF_COSANGLE_THRS -0.5

#define		WW_PAR_C4_C4_MIN_UNRESTR 14.3 //14.5
#define		WW_PAR_C4_C4_MAX_UNRESTR 15.5 //15.3

#define		WW_PAR_N_N_MIN_UNRESTR 8.50 //8.63
#define		WW_PAR_N_N_MAX_UNRESTR 9.50 //9.03

#define		WW_PAR_B1_B1_MIN_UNRESTR 3.8
#define		WW_PAR_B1_B1_MAX_UNRESTR 4.85 //4.2

#define		WW_PAR_B2_B2_MIN_UNRESTR 3.95
#define		WW_PAR_B2_B2_MAX_UNRESTR 4.95 //4.45

//#define		GENERAL_STACKING_MULT 0.75 //done in histogram/RNAStructure, removed from here

//#define		FRACTION_OF_STACKING_TO_BE_ANGLE_WEIGHTED 1.0 //number from 0.0 to 1.0, if you want to switch this off (means 0.0) just comment this line

#define		STACKING_XZ_PLANAR_RADIUS_SQR 36 //which is 6**2
#define		STACKING_Y_RANGE_LOWLIMIT 	 2.15


const char versionId = '4'; // to check

char v_baseType2fastaName[N_BASETYPES+1] = "ACGU";
char v_edgeType2edgeName[N_EDGETYPES+1] = "WSH";

const double v2_BaseBase_histogram_cutoffs[N_BASETYPES][N_BASETYPES] = { {13,  12,  13,  12},  {12,  12,  12,  12},  {13,  12,  13,  12},  {12,  12,  12,  12} }; //cutoffs for Base-Base histrogram General calcuation, what is important is whehter is a purine or pirymidine
//----------------------------------------------------------------------- A>A, A>C, A>G, A>U,   C>A, C>C, C>G, C>U,   G>A, G>C, G>G, G>U,   U>A, U>C, U>G, U>U    //first letter is reference base, second is interacting base
const double v2_BaseBase_histogram_cutoffs_sqr[N_BASETYPES][N_BASETYPES] = { {169, 144, 169, 144},  {144, 144, 144, 144},  {169, 144, 169, 144},  {144, 144, 144, 144} }; //basically RR is 13A and RY, YR, YY are 12A

const double v2_ExVolume_histogram_cutoffs[N_BASETYPES][N_BASETYPES] = { {9.1, 7.9, 9.1, 7.9}, {8.2, 7.0, 8.2, 7.0}, {9.1, 7.9, 9.1, 7.9}, {8.2, 7.0, 8.2, 7.0} }; //cutoffs for Base-Base histrogram EvVolume calcuation, what is important is whehter is a purine or pirymidine
//------------------------------------------------------------------------A>A, A>C, A>G, A>U,   C>A, C>C, C>G, C>U,   G>A, G>C, G>G, G>U,   U>A, U>C, U>G, U>U    //first letter is reference base, second is interacting base
const double v2_ExVolume_histogram_cutoff_sqrs[N_BASETYPES][N_BASETYPES] = { {82.81, 62.41, 82.81, 62.41}, {67.24, 49.0, 67.24, 49.0}, {82.81, 62.41, 82.81, 62.41}, {67.24, 49.0, 67.24, 49.0} };

const double v_BaseBackbone_histogram_cutoff_sqrs[N_BASETYPES] = {81.0, 81.0, 100.0, 81.0};

// ----------------- data for W S H eyes for purines ---------------
const Point3D R_W_edge_eye_direction(0.938, 0.0, 0.346); //purine W eye
const double  R_cosangle_spanning_W_edge = 0.584;

const Point3D R_S_edge_eye_direction(-0.944, 0.0, 0.328); //purine S eye
const double  R_cosangle_spanning_S_edge = 0.0;

const Point3D R_H_edge_eye_direction(0.322, 0.0, -0.947); //purine H eye
const double  R_cosangle_spanning_H_edge = 0.796;

// ----------------- data for W S H eyes for pyrimidines -----------
const Point3D Y_W_edge_eye_direction(0.636, 0.0, 0.772); //pyrimidine W eye
const double  Y_cosangle_spanning_W_edge = 0.636;

const Point3D Y_S_edge_eye_direction(-0.980, 0.0, -0.199); //pyrimidine S eye
const double  Y_cosangle_spanning_S_edge = 0.0;

const Point3D Y_H_edge_eye_direction(0.773, 0.0, -0.634); //pyrimidine H eye
const double  Y_cosangle_spanning_H_edge = 0.773;
//------------------------------------------------------------------

 // Tables below contain "eyes" and "cosangles" in order A,C,G,U (namely for R,Y,R,Y). This allows for calling "eye" and "cosangle" by base type index. We can avoid using "if" in calc_BaseBaseEnergy...() functions.
const Point3D v_W_edge_eye_directions[N_BASETYPES] = {R_W_edge_eye_direction, Y_W_edge_eye_direction, R_W_edge_eye_direction, Y_W_edge_eye_direction}; // Watson "eyes"
const Point3D v_S_edge_eye_directions[N_BASETYPES] = {R_S_edge_eye_direction, Y_S_edge_eye_direction, R_S_edge_eye_direction, Y_S_edge_eye_direction}; // Sugar  "eyes"
const Point3D v_H_edge_eye_directions[N_BASETYPES] = {R_H_edge_eye_direction, Y_H_edge_eye_direction, R_H_edge_eye_direction, Y_H_edge_eye_direction}; // Hoogsteen "eyes"
 // and the same for cosine of angles ...
const double v_cosangles_spanning_W_edges[N_BASETYPES] = {R_cosangle_spanning_W_edge, Y_cosangle_spanning_W_edge, R_cosangle_spanning_W_edge, Y_cosangle_spanning_W_edge}; // Watson edge "eye" cosangles
const double v_cosangles_spanning_S_edges[N_BASETYPES] = {R_cosangle_spanning_S_edge, Y_cosangle_spanning_S_edge, R_cosangle_spanning_S_edge, Y_cosangle_spanning_S_edge}; // Sugar edge "eye" cosangles
const double v_cosangles_spanning_H_edges[N_BASETYPES] = {R_cosangle_spanning_H_edge, Y_cosangle_spanning_H_edge, R_cosangle_spanning_H_edge, Y_cosangle_spanning_H_edge}; // Hoogsteen edge "eye" cosangles


char conv_baseType2baseName(int inp_baseType){

    if(inp_baseType>=0 && inp_baseType<N_BASETYPES)
	return v_baseType2fastaName[inp_baseType];
    else{
	fprintf(stderr,"improper call of function conv_baseType2baseName(int)\n");
	fprintf(stderr,"argument out of range; should be between: %d %d, but is: %d\n", 0, N_BASETYPES-1, inp_baseType);
	exit(EXIT_FAILURE);
    }
}

char Nucleotide_Base3Atoms::getVersionId(){

    return versionId;
}

double Nucleotide_Base3Atoms::mySqr(double x){return x*x;} //just to have it in the same module, to run faster

Nucleotide_Base3Atoms::Nucleotide_Base3Atoms(){ //to check and correct

//    int i;

//    v_BaseBase_histogram_ptrs = new Histogram3D*[N_BASETYPES]; //storing data for aniparallel base-base contacts and stacking  ===== old to remove ...
//    v_BaseBase_PAR_histogram_ptrs = new Histogram3D*[N_BASETYPES]; //storing data for parallel base-base contacts   ================ old to remove ...




    baseType = DUMMY; //initiation
//    attachedDye = NULL;
    stiffnessFlag = 0;
    stiffnessValue = 1.0; //default value

    seq3Nucls_index = ALL_3_BITS; //it stores information about sequence ( R or Y ) of three consecutive nuclotides: prev, this, next --- purine R is 0, pyrimidive Y is 1, just 3 bits, 7 is value for all bits set, so actually YYY
}

Nucleotide_Base3Atoms::~Nucleotide_Base3Atoms() {  //to check and correct
}

void Nucleotide_Base3Atoms::initialize(){
	// initialization of variables describing local geometry of nucleotide

    calcVectors();
    calcLocalBaseFromGlobal();
    calcMiddlePoint();

    calcPairingVectors();
    calcPhosVectors();
    confirm();
}

void Nucleotide_Base3Atoms::initBaseCoordsFromName(){

    calcVectors();
    calcGlobalBaseFromLocal();
    calcPairingVectors();
    confirm();
}

void Nucleotide_Base3Atoms::calcVectors(){

    if(next){

	Point3D norm1, norm2;

	v1new = C4.coord - P.coord;
	v2new = (next->P.coord) - C4.coord;

	norm1 = v1new;
	norm2 = v2new;
	norm1.normalize();
	norm2.normalize();

	w1new = norm1 - norm2;
	w2new = norm1 + norm2;

	w1new.normalize();
	w2new.normalize();

	w3new = w1new.crossProduct(w2new);
    }
    else{
	w1new.x = w1new.y = w1new.z = 0;
	w2new.x = w2new.y = w2new.z = 0;
	w3new.x = w3new.y = w3new.z = 0;
    }
}

void Nucleotide_Base3Atoms::calcPairingVectors(){

    if(next){

	Point3D tmp_WC;

	w1_par = B2.coord - N.coord;
	w1_par.normalize();

	tmp_WC = B1.coord - B2.coord;

	w2_par = tmp_WC.crossProduct(w1_par);
	w2_par.normalize();

	w3_par = w1_par.crossProduct(w2_par);
    }
    else{
	w1_par.x = w1_par.y = w1_par.z = 0;
	w2_par.x = w2_par.y = w2_par.z = 0;
	w3_par.x = w3_par.y = w3_par.z = 0;
    }
//fprintf(stderr,"exiting Nucleotide_Base3Atoms::calcPairingVectors()\n");
}

void Nucleotide_Base3Atoms::calcPhosVectors(){

    if(prev && baseType != DUMMY){

	Point3D norm1, norm2;

	norm1 = P.coord - (prev->C4.coord);
	norm2 = C4.coord - P.coord;

	norm1.normalize();
	norm2.normalize();

	phos1new = norm1 - norm2;
	phos2new = norm1 + norm2;

	phos1new.normalize();
	phos2new.normalize();

	phos3new = phos1new.crossProduct(phos2new);
    }
    else{
	phos1new.x = phos1new.y = phos1new.z = 0;
	phos2new.x = phos2new.y = phos2new.z = 0;
	phos3new.x = phos3new.y = phos3new.z = 0;
    }
}

Point3D Nucleotide_Base3Atoms::transfPointToLocalUsingParVectors(Point3D inpPoint){

    Point3D tmpPoint, tranformedPoint;
    
    tmpPoint = inpPoint - middlePoint.coord;

    tranformedPoint.x =  tmpPoint.dotProduct(w1_par);
    tranformedPoint.y =  tmpPoint.dotProduct(w2_par);
    tranformedPoint.z =  tmpPoint.dotProduct(w3_par);

    return tranformedPoint;
}

Point3D Nucleotide_Base3Atoms::transfPointToLocalUsingParVectorsOld(Point3D inpPoint){

    Point3D tmpPoint, tranformedPoint;
    
    tmpPoint = inpPoint - middlePoint.coordBackup;

    tranformedPoint.x =  tmpPoint.dotProduct(w1_par_old);
    tranformedPoint.y =  tmpPoint.dotProduct(w2_par_old);
    tranformedPoint.z =  tmpPoint.dotProduct(w3_par_old);

    return tranformedPoint;
}

void Nucleotide_Base3Atoms::transfPointToLocalUsingParVectors(Point3D* transformedPoint, Point3D* inpPoint){

    Point3D tmpPoint;
    
    tmpPoint = *inpPoint - middlePoint.coord;

    transformedPoint->x =  tmpPoint.dotProduct(w1_par);
    transformedPoint->y =  tmpPoint.dotProduct(w2_par);
    transformedPoint->z =  tmpPoint.dotProduct(w3_par);
}

void Nucleotide_Base3Atoms::transfPointToLocalUsingParVectorsOld(Point3D* transformedPoint, Point3D* inpPoint){

    Point3D tmpPoint;
    
    tmpPoint = *inpPoint - middlePoint.coordBackup;

    transformedPoint->x =  tmpPoint.dotProduct(w1_par_old);
    transformedPoint->y =  tmpPoint.dotProduct(w2_par_old);
    transformedPoint->z =  tmpPoint.dotProduct(w3_par_old);
}

Point3D Nucleotide_Base3Atoms::transfPointToLocalUsingPhosVectors(Point3D inpPoint){

    Point3D tmpPoint, tranformedPoint;
    
    tmpPoint = inpPoint - P.coord;

    tranformedPoint.x =  tmpPoint.dotProduct(phos1new);
    tranformedPoint.y =  tmpPoint.dotProduct(phos2new);
    tranformedPoint.z =  tmpPoint.dotProduct(phos3new);

    return tranformedPoint;
}

Point3D Nucleotide_Base3Atoms::transfPointToLocalUsingPhosVectorsOld(Point3D inpPoint){

    Point3D tmpPoint, tranformedPoint;
    
    tmpPoint = inpPoint - P.coordBackup;

    tranformedPoint.x =  tmpPoint.dotProduct(phos1old);
    tranformedPoint.y =  tmpPoint.dotProduct(phos2old);
    tranformedPoint.z =  tmpPoint.dotProduct(phos3old);

    return tranformedPoint;
}

Point3D Nucleotide_Base3Atoms::transfPointToLocalUsingC4Vectors(Point3D inpPoint){

    Point3D tmpPoint, tranformedPoint;
    
    tmpPoint = inpPoint - C4.coord;

    tranformedPoint.x =  tmpPoint.dotProduct(w1new);
    tranformedPoint.y =  tmpPoint.dotProduct(w2new);
    tranformedPoint.z =  tmpPoint.dotProduct(w3new);

    return tranformedPoint;
}

Point3D Nucleotide_Base3Atoms::transfPointToLocalUsingC4VectorsOld(Point3D inpPoint){

    Point3D tmpPoint, tranformedPoint;
    
    tmpPoint = inpPoint - C4.coordBackup;

    tranformedPoint.x =  tmpPoint.dotProduct(w1old);
    tranformedPoint.y =  tmpPoint.dotProduct(w2old);
    tranformedPoint.z =  tmpPoint.dotProduct(w3old);

    return tranformedPoint;
}

void Nucleotide_Base3Atoms::calcGlobalBaseFromLocal(){
//redNitrogen is used here as a temporary variable of type Atom
//here (for Base3Atoms) function means calc global positions of atoms of the base, there are 4 atoms to be transfromed: B1,B2,middlePoint, and N (which is done by parent method)

    redNitrogen.coord = ((w1new * (localN.x)) + (w2new * (localN.y))) + (w3new * (localN.z));
    N.coord = redNitrogen.coord + C4.coord;

    redNitrogen.coord = ((w1new * (localB1.x)) + (w2new * (localB1.y))) + (w3new * (localB1.z));
    B1.coord = redNitrogen.coord + C4.coord;

    redNitrogen.coord = ((w1new * (localB2.x)) + (w2new * (localB2.y))) + (w3new * (localB2.z));
    B2.coord = redNitrogen.coord + C4.coord;

//	redNitrogen.coord = ((w1new * (localmiddlePoint.x)) + (w2new * (localmiddlePoint.y))) + (w3new * (localmiddlePoint.z));
//	middlePoint.coord = redNitrogen.coord + C4.coord;

//	Nucleotide::calcGlobalNitrogenFromLocal(); ------------------ to remove because is moved from Nucleotide

//	middlePoint.coord = (N.coord + B2.coord)*0.5;
    calcMiddlePoint();
//fprintf(stderr,"exiting Nucleotide_Base3Atoms::calcGlobalBaseFromLocal()\n");
}

void Nucleotide_Base3Atoms::calcLocalBaseFromGlobal(){
//redNitrogen is used here as a temporary variable of type Atom

    redNitrogen.coord = N.coord - C4.coord;
    localN.x = redNitrogen.coord.dotProduct(w1new);
    localN.y = redNitrogen.coord.dotProduct(w2new);
    localN.z = redNitrogen.coord.dotProduct(w3new);

    redNitrogen.coord = B1.coord - C4.coord;
    localB1.x = redNitrogen.coord.dotProduct(w1new);
    localB1.y = redNitrogen.coord.dotProduct(w2new);
    localB1.z = redNitrogen.coord.dotProduct(w3new);

    redNitrogen.coord = B2.coord - C4.coord;
    localB2.x = redNitrogen.coord.dotProduct(w1new);
    localB2.y = redNitrogen.coord.dotProduct(w2new);
    localB2.z = redNitrogen.coord.dotProduct(w3new);

//	Nucleotide::calcLocalNitrogenFromGlobal(); ==== to remove, it was imported from Nucleotide

    localMiddlePoint = (localN + localB2)*0.5;
//fprintf(stderr,"exiting Nucleotide_Base3Atoms::calcLocalBaseFromGlobal()\n");
}

void Nucleotide_Base3Atoms::calcMiddlePoint(){

    middlePoint.coord = (N.coord + B2.coord)*0.5;
}

void Nucleotide_Base3Atoms::reCalc(){
	// recalculating of variables describing local geometry of nucleotide after move
    calcVectors();
    calcGlobalBaseFromLocal();
    calcPairingVectors();
    calcPhosVectors();
//    if (attachedDye != NULL) this -> recountDyePosition();
//fprintf(stderr,"exiting Nucleotide_Base3Atoms::reCalc()\n");
}

double Nucleotide_Base3Atoms::calcAngleEta(){

    if(next == NULL)
	return 2.9;
    if(prev == NULL)
	return 2.9;

    return prev->C4.coord.torsionalAngle(P.coord, C4.coord, next->P.coord);
}

double Nucleotide_Base3Atoms::calcAngleTheta(){

    if(next == NULL)
	return 3.7;
    if(prev == NULL)
	return 3.7;

    return P.coord.torsionalAngle(C4.coord, next->P.coord, next->C4.coord);
}


void Nucleotide_Base3Atoms::init_seq3Nucls_index(){ // to call this, entire chain has to be initiated, prev and next have to be assigned

    if(prev && next){
	if(next->baseType != DUMMY){

	    seq3Nucls_index = 0; //for Y at the position, the bit will be set (1), for R reset (0)

	    if(prev->baseType == CYTOSINE || prev->baseType == URACIL)
		seq3Nucls_index |= BIT_3; //setting bit_3 /reading number from left to right (as sequence) is assumed, so left value is BIT_3/
	    if(      baseType == CYTOSINE ||       baseType == URACIL)
		seq3Nucls_index |= BIT_2; //setting bit_2 /reading number from left to right (as sequence) is assumed, so middle value is BIT_2/
	    if(next->baseType == CYTOSINE || next->baseType == URACIL)
		seq3Nucls_index |= BIT_1; //setting bit_1 /reading number from left to right (as sequence) is assumed, so right value is BIT_1/
fprintf(stderr, "inside the chain: prev_nucl: %s, this_nucl: %s, next_nucl: %s, seq3Nucls: %d\n", prev->C4.nuclName, C4.nuclName, next->C4.nuclName, seq3Nucls_index);
	}
	else
	    seq3Nucls_index = ALL_3_BITS; //this is the end of the chain, 111 is set so actually YYY (as helical)
    }
    else
	seq3Nucls_index = ALL_3_BITS; //this is the end of the chain, 111 is set so actually YYY (as helical)
}

int Nucleotide_Base3Atoms::isBaseFixed(){

    if(N.fixed == 0 && B1.fixed == 0 && B2.fixed == 0)
	return 0;
    else
	return 1;
}

int Nucleotide_Base3Atoms::calc_edgeIndex(Point3D inpPoint){ //this function gets Point3D (in LC of this !!! base, and returns by which edge this point is seen
//input point should be provided (already transformed) in Local Coordinates of this base, because calculations are carried out using "edge eye" vectors kept in local coordinates

    inpPoint.normalize();

    if(inpPoint.x*v_W_edge_eye_directions[baseType].x + inpPoint.z*v_W_edge_eye_directions[baseType].z > v_cosangles_spanning_W_edges[baseType]) //there is no "y" because is assumed to be 0 (in plane, projection to plane)
	return EDGE_INDEX_W;
    else if(inpPoint.x*v_S_edge_eye_directions[baseType].x + inpPoint.z*v_S_edge_eye_directions[baseType].z > v_cosangles_spanning_S_edges[baseType]) //there is no "y" because is assumed to be 0 (in plane, projection to plane)
	return EDGE_INDEX_S;
    else //assuming H edge without checking
	return EDGE_INDEX_H;
} //gridAddress will be baseType*N_BASETYPES + edgeIndex



void Nucleotide_Base3Atoms::writeToPDB(FILE *fp) {

//    Nucleotide::writeToPDB(fp);

    if (fprintf(fp,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    P.atomNumber, P.atomName, P.nuclName, P.chainId, P.nuclNumber, P.coord.x, P.coord.y, P.coord.z,\
    P.occupancy, P.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");

    if (fprintf(fp,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    C4.atomNumber, C4.atomName, C4.nuclName, C4.chainId, C4.nuclNumber, C4.coord.x, C4.coord.y, C4.coord.z,\
    C4.occupancy, C4.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");
	
    if (fprintf(fp,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    N.atomNumber, N.atomName, N.nuclName, N.chainId, N.nuclNumber, N.coord.x, N.coord.y, N.coord.z,\
    N.occupancy, N.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");

    if (fprintf(fp,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    B1.atomNumber, B1.atomName, B1.nuclName, B1.chainId, B1.nuclNumber, B1.coord.x, B1.coord.y, B1.coord.z,\
    B1.occupancy, B1.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");

    if (fprintf(fp,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    B2.atomNumber, B2.atomName, B2.nuclName, B2.chainId, B2.nuclNumber, B2.coord.x, B2.coord.y, B2.coord.z,\
    B2.occupancy, B2.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");
	
	
	/*if (fprintf(stderr,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    P.atomNumber, P.atomName, P.nuclName, P.chainId, P.nuclNumber, P.coord.x, P.coord.y, P.coord.z,\
    P.occupancy, P.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");

    if (fprintf(stderr,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    C4.atomNumber, C4.atomName, C4.nuclName, C4.chainId, C4.nuclNumber, C4.coord.x, C4.coord.y, C4.coord.z,\
    C4.occupancy, C4.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");
	
    if (fprintf(stderr,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    N.atomNumber, N.atomName, N.nuclName, N.chainId, N.nuclNumber, N.coord.x, N.coord.y, N.coord.z,\
    N.occupancy, N.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");

    if (fprintf(stderr,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    B1.atomNumber, B1.atomName, B1.nuclName, B1.chainId, B1.nuclNumber, B1.coord.x, B1.coord.y, B1.coord.z,\
    B1.occupancy, B1.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");

    if (fprintf(stderr,"ATOM  %5d %4s %3s %c%4d    %8.3lf%8.3lf%8.3lf%6.2lf%6.2lf\n",\
    B2.atomNumber, B2.atomName, B2.nuclName, B2.chainId, B2.nuclNumber, B2.coord.x, B2.coord.y, B2.coord.z,\
    B2.occupancy, B2.bfactor) < 0)
	fprintf(stderr, "Error in writing output to pdb file\n");*/
}

void Nucleotide_Base3Atoms::addConnectsToPDB(FILE* fp){

    if(next != NULL){
		//if (next->baseType != DUMMY) {
		if (fprintf(fp,"CONECT %4d %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber, next->P.atomNumber) < 0)
			fprintf(stderr, "Error in writing output to pdb file\n");
		
		//fprintf(stderr,"CONECT %4d %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber, next->P.atomNumber);
		//}
		//else  {
			//if (fprintf(fp,"CONECT %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber) < 0)
			//fprintf(stderr, "Error in writing output to pdb file\n");
		//}

		if (fprintf(fp,"CONECT %4d %4d %4d\n", B1.atomNumber, N.atomNumber, B2.atomNumber) < 0)
			fprintf(stderr, "Error in writing output to pdb file\n");
		
		//fprintf(stderr,"CONECT %4d %4d %4d\n", B1.atomNumber, N.atomNumber, B2.atomNumber);
		
		if (fprintf(fp,"CONECT %4d %4d %4d\n", B2.atomNumber, B1.atomNumber, N.atomNumber) < 0)
			fprintf(stderr, "Error in writing output to pdb file\n");
		
		//fprintf(stderr,"CONECT %4d %4d %4d\n", B2.atomNumber, B1.atomNumber, N.atomNumber);
		
		
	}
	else{
		if (fprintf(fp,"CONECT %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber) < 0)
			fprintf(stderr, "Error in writing output to pdb file\n");
			
		//fprintf(stderr,"CONECT %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber);
		
		if (fprintf(fp,"CONECT %4d %4d %4d\n", B1.atomNumber, N.atomNumber, B2.atomNumber) < 0)
			fprintf(stderr, "Error in writing output to pdb file\n");
		
		//fprintf(stderr,"CONECT %4d %4d %4d\n", B1.atomNumber, N.atomNumber, B2.atomNumber);
		
		if (fprintf(fp,"CONECT %4d %4d %4d\n", B2.atomNumber, B1.atomNumber, N.atomNumber) < 0)
			fprintf(stderr, "Error in writing output to pdb file\n");
		
		//fprintf(stderr,"CONECT %4d %4d %4d\n", B2.atomNumber, B1.atomNumber, N.atomNumber);
	}
		
}

void Nucleotide_Base3Atoms::writeToTrajectory(FILE *fp) {

    if (fprintf(fp, " %.3lf %.3lf %.3lf %.3lf %.3lf %.3lf %.3lf %.3lf %.3lf",\
    P.coord.x, P.coord.y, P.coord.z,\
    C4.coord.x, C4.coord.y, C4.coord.z,\
    N.coord.x, N.coord.y, N.coord.z) < 0){
	fprintf(stderr, "Error in writing trajectory frame to file\n");
	exit(EXIT_FAILURE);
    }

    if (fprintf(fp, " %.3lf %.3lf %.3lf %.3lf %.3lf %.3lf",\
    B1.coord.x, B1.coord.y, B1.coord.z,\
    B2.coord.x, B2.coord.y, B2.coord.z) < 0){
	fprintf(stderr, "Error in writing trajectory frame to file\n");
	exit(EXIT_FAILURE);
    }
}

void Nucleotide_Base3Atoms::addBondsForProfl(FILE* fp, int end){

    if (fprintf(fp, "%d %d\n", number * 5, number * 5 + 1) < 0) fprintf(stderr, "Error in writing to profl bonds file\n");
    if (fprintf(fp, "%d %d\n", number * 5 + 1, number * 5 + 2) < 0) fprintf(stderr, "Error in writing to profl bonds file\n");
    if (fprintf(fp, "%d %d\n", number * 5 + 2, number * 5 + 3) < 0) fprintf(stderr, "Error in writing to profl bonds file\n");
    if (fprintf(fp, "%d %d\n", number * 5 + 3, number * 5 + 4) < 0) fprintf(stderr, "Error in writing to profl bonds file\n");
    if (fprintf(fp, "%d %d\n", number * 5 + 4, number * 5 + 2) < 0) fprintf(stderr, "Error in writing to profl bonds file\n");
    if(number < end){
		//if(baseType !=  DUMMY){
		if (fprintf(fp, "%d %d\n", number * 5 + 1, number * 5 + 5) < 0) fprintf(stderr, "Error in writing to profl bonds file\n");
				//fprintf(stderr, "connecting: %d %d\n", number * 5 + 1, number * 5 + 5);
		//}
	}

    //fprintf(stderr, "Nucleotide_Base3Atoms::addBondsForProfl(FILE* fp, int end): number %2d, baseType: %2d\n", number, baseType);
}

void Nucleotide_Base3Atoms::stderrConnectsToPDB(){

      if(next != NULL){
		//if (next->baseType != DUMMY) {
		fprintf(stderr,"CONECT %4d %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber, next->P.atomNumber);
		//}
		//else  {
			//if (fprintf(fp,"CONECT %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber) < 0)
			//fprintf(stderr, "Error in writing output to pdb file\n");
		//}
		fprintf(stderr,"CONECT %4d %4d %4d\n", B1.atomNumber, N.atomNumber, B2.atomNumber);
		fprintf(stderr,"CONECT %4d %4d %4d\n", B2.atomNumber, B1.atomNumber, N.atomNumber);
	}
	else{
		fprintf(stderr,"CONECT %4d %4d %4d\n", C4.atomNumber, P.atomNumber, N.atomNumber);
		fprintf(stderr,"CONECT %4d %4d %4d\n", B1.atomNumber, N.atomNumber, B2.atomNumber);
		fprintf(stderr,"CONECT %4d %4d %4d\n", B2.atomNumber, B1.atomNumber, N.atomNumber);
	}
}

void Nucleotide_Base3Atoms::saveCoordinates(){
// save coordinates of nucleotide within chain of minimal energy

//    Nucleotide::saveCoordinates();

    P.coordOfMinE  = P.coord;
    C4.coordOfMinE = C4.coord;
    N.coordOfMinE = N.coord;

    B1.coordOfMinE = B1.coord;
    B2.coordOfMinE = B2.coord;
    middlePoint.coordOfMinE = middlePoint.coord;
}

void Nucleotide_Base3Atoms::confirm() {
// save variables describing geometry of the nucleotide

//    Nucleotide::confirm();

    C4.coordBackup = C4.coord;
    P.coordBackup = P.coord;
    N.coordBackup = N.coord;
    redNitrogen.coordBackup = redNitrogen.coord;
    v1old = v1new;
    v2old = v2new;
    w1old = w1new;
    w2old = w2new;
    w3old = w3new;
    distanceCPold = distanceCPnew;
    distancePCold = distancePCnew;
    angleCold = angleCnew;
    anglePold = anglePnew;
    localN_old = localN;

    w1_par_old = w1_par;
    w2_par_old = w2_par;
    w3_par_old = w3_par;
//torsCold = torsCnew;
//torsPold = torsCnew;

    phos1old = phos1new;
    phos2old = phos2new;
    phos3old = phos3new;

    B1.coordBackup = B1.coord;
    B2.coordBackup = B2.coord;
    middlePoint.coordBackup = middlePoint.coord;
    localB1_old = localB1;
    localB2_old = localB2;
}

void Nucleotide_Base3Atoms::turnBack() {
//  return to previous variables describing geometry of the nucleotide

//    Nucleotide::turnBack();

    C4.coord = C4.coordBackup;
    P.coord = P.coordBackup;
    N.coord = N.coordBackup;
    redNitrogen.coord = redNitrogen.coordBackup;
    v1new = v1old;
    v2new = v2old;
    w1new = w1old;
    w2new = w2old;
    w3new = w3old;
    distanceCPnew = distanceCPold;
    distancePCnew = distancePCold;
    angleCnew = angleCold;
    anglePnew = anglePold;
    localN = localN_old;

    w1_par = w1_par_old;
    w2_par = w2_par_old;
    w3_par = w3_par_old;
//torsCnew = torsCold;
//torsCnew = torsPold;

    phos1new = phos1old;
    phos2new = phos2old;
    phos3new = phos3old;

    B1.coord = B1.coordBackup;
    B2.coord = B2.coordBackup;
    middlePoint.coord = middlePoint.coordBackup;
    localB1 = localB1_old;
    localB2 = localB2_old;
}

Atom* Nucleotide_Base3Atoms::getAtomPtr(const char* atomName){

//    Atom *tmp_atom_ptr;
    
//    tmp_atom_ptr = Nucleotide::getAtomPtr(atomName);

    if( strcmp(atomName,"P") == 0)
	return &P;
    else
    if( strcmp(atomName,"C4'") == 0 || strcmp(atomName,"C4*") == 0 )
	return &C4;
    else
    if( strcmp(atomName,"N") == 0 || strcmp(atomName,"N1") == 0 || strcmp(atomName,"N9") == 0 )
	return &N;
    else
    if(strcmp(atomName,"C2") == 0)
	return &B1;
    else
    if(strcmp(atomName,"C4") == 0 ||  strcmp(atomName,"C6") == 0)
	return &B2;
    else
    if(strcmp(atomName,"MB") == 0)
	return &middlePoint;
    else
	return NULL;
}

void Nucleotide_Base3Atoms::append_currPoint3DToFile(const char *filename, Point3D inpPoint){

    FILE *outfile;

    if( (outfile=fopen(filename,"a")) == NULL ){
	fprintf(stderr,"error opening file %s for appending\n",filename);
	exit(EXIT_FAILURE);
    }
    fprintf(outfile,"%6.3lf %6.3lf %6.3lf\n", inpPoint.x, inpPoint.y, inpPoint.z);
    fclose(outfile);
}

void Nucleotide_Base3Atoms::append_currPoint3DToFile(int that_baseType, Point3D inpPoint){

    char filename[3];
    
    filename[0] = conv_baseType2baseName(baseType);
    filename[1] = conv_baseType2baseName(that_baseType);
    filename[2] = 0;

    append_currPoint3DToFile(filename, inpPoint);

}

int Nucleotide_Base3Atoms::isCanonicalPair(Nucleotide_Base3Atoms *that_nucl){ //for the time being I coded this simple, don't blame me for this ;-)

    if(baseType == GUANINE && that_nucl->baseType == CYTOSINE)
	return 1;
    if(baseType == CYTOSINE && that_nucl->baseType == GUANINE)
	return 1;
    if(baseType == ADENINE && that_nucl->baseType == URACIL)
	return 1;
    if(baseType == URACIL && that_nucl->baseType == ADENINE)
	return 1;

    if(baseType == URACIL && that_nucl->baseType == GUANINE)
	return 1;
    if(baseType == GUANINE && that_nucl->baseType == URACIL)
	return 1;

    return 0;
}

double Nucleotide_Base3Atoms::get_stiffnessValue(){

    return stiffnessValue;
}

int Nucleotide_Base3Atoms::get_stiffnessFlag(){

    return stiffnessFlag;
}

void Nucleotide_Base3Atoms::set_stiffnessValue(double inp_stiffness){

    stiffnessFlag = 1;
    stiffnessValue = inp_stiffness;
}
