/*
 * random.cpp
 *
 *  Created on: 2014-03-19
 *      Author: Michal Boniecki
 *
*/

#include <stdio.h>
#include <stdlib.h>
#include "random.h"

//the code below is for testing only, not part of SimRNA

//#define TESTING

#ifdef TESTING

int main(){

    Rand48 localRand;

    int i, n=100;                  // stala do ustawienia
    int curr_seed, n_seeds=1000;   // staka di ustawienia

    for(curr_seed=0; curr_seed<n_seeds; curr_seed++){
    
	srand48(curr_seed);
	localRand.srand48(curr_seed);

	printf("curr_seed: %d\n\n", curr_seed);
	for(i=0;i<n;i++){
	
	    double local_drand48    = localRand.drand48();
	    double std_drand48      =           drand48();

	    fprintf(stderr,"%lf %lf\n", local_drand48, std_drand48);

	    if(local_drand48 != std_drand48){
		fprintf(stderr,"inconsistency detected for curr_seed: %d, i: %d\nlocal_drand48: %lf != std_drand48: %lf\n", curr_seed, i, local_drand48, std_drand48);
		exit(EXIT_FAILURE);
	    }
	}
	printf("\n");
    }

    return EXIT_SUCCESS;
}
#endif
