/*
 * functions.cpp
 *
 *  Created on: 2009-11-03
 *
 *      Author: Michał Boniecki
 *              Konrad Tomala
 */

#include <string.h>

#include "functions.h"

char *del_spaces(char *out_str, const char *inp_str)
{
    unsigned int i,j;
  
    for(i=0,j=0;i<strlen(inp_str);i++)
	if(inp_str[i]!=' ')
	    {out_str[j]=inp_str[i]; j++;}
    out_str[j]=0;

    return out_str;
}

int split_string(char *string2parse, const char *delim_string, char **output_list, int max_n_items)
{
    char *curr_token,*saveptr;
    int n_items=0;
  
    curr_token=strtok_r(string2parse,delim_string,&saveptr);
    while(curr_token!=NULL)
    {
	output_list[n_items]=curr_token;
	n_items++;
	curr_token=strtok_r(NULL,delim_string,&saveptr);
	if(n_items>=max_n_items)
	{
	    fprintf(stderr,"too many items in output list from parsing in function split_string(char*,const char*,char**,int)\n");
	    fprintf(stderr,"use function with increased parameter max_n_items, allocate more items\n");
	}
    }
    return n_items;
}

double convert_string2double(const char *inp_string, const char *inp_filename, int curr_file_line_nr){
    
    double result;

    if(sscanf(inp_string,"%lf",&result) != 1){
	if(inp_filename)
	    fprintf(stderr,"error conversion string into double, string %s, in line %d, file %s\n",inp_string, curr_file_line_nr, inp_filename);
	else
	    fprintf(stderr,"error conversion string into double, string %s\n",inp_string);
    }
    return result;
}

double arccosValues[ARCCOS_SIZE];

void initArccos(){
	FILE* fp;

	double val;

	if ((fp = fopen("./data/arccos", "r")) == NULL) {
			fprintf(stderr, " Error in opening file ./data/arccos\n");
			exit(EXIT_FAILURE);
	}

	for (int i = 0; i < ARCCOS_SIZE; ++i) {

		if (fscanf(fp, "%lf\n", &val) == EOF) {
				fprintf(stderr, " Error in reading file %s\n", "./data/arccos");
				exit(EXIT_FAILURE);
		}
		arccosValues[i] = val;
	}
};


void initRemoteFunctions(){
//mb	srand(7/*(unsigned)time(NULL)*/);
//mb	srand48(7/*(unsigned)time(NULL)*/); ---------> moved to void SimulatedAnnealing::setSimulationParam(struct)
	initArccos();
}


double sqr(double x){
    return x*x;
}

double arccos(double val) {
	int ind;
	ind = ((val+1.0)*1000.0)/ARCCOS_RATIO;
	return arccosValues[ind];
}

double radians(double degrees) {
	return (degrees / 360.0) * 2.0 * M_PI;
}

double degrees(double radians) {
	return (radians / (2.0 * M_PI)) * 360.0;
}


/*int myRand[100000];
int randIndx = 0;
double	myDrand48[100000];
int drandIndx = 0;

int rand() {
	int val =  myRand[randIndx];
	++randIndx;
	return val;
}

double drand48(){
	double val = myDrand48[drandIndx];
	++drandIndx;
	return val;
}

void initRandom(){
	FILE* fp;
	int val1;
	double val2;

	if ((fp = fopen("./data/rand", "r")) == NULL) {
			fprintf(stderr, " Error in opening file ./data/rand\n");
			exit(EXIT_FAILURE);
	}

	for (int i = 0; i < 100000; ++i) {

		if (fscanf(fp, "%d\n", &val1) == EOF) {
				fprintf(stderr, " Error in reading file %s\n", "./data/rand");
				exit(EXIT_FAILURE);
		}
		myRand[i] = val1;
	}

	fclose(fp);

	if ((fp = fopen("./data/drand48", "r")) == NULL) {
				fprintf(stderr, " Error in opening file ./data/drand48\n");
				exit(EXIT_FAILURE);
		}

		for (int i = 0; i < 100000; ++i) {

			if (fscanf(fp, "%lf\n", &val2) == EOF) {
					fprintf(stderr, " Error in reading file %s\n", "./data/drand48");
					exit(EXIT_FAILURE);
			}
			myDrand[i] = val2;
		}

	fclose(fp);

}
*/
